"""Bounded RNA-only GRNBoost2, cisTarget, and AUCell pilot."""

from __future__ import annotations

import gc
import hashlib
import json
from importlib.metadata import version
from pathlib import Path
from time import perf_counter

import numpy as np
import pandas as pd
from scipy import sparse


MIN_DETECTION = 0.05
AUCELL_CHUNK_CELLS = 64
ADJACENCY_FILE = "grn_adjacencies.tsv"
MOTIF_FILE = "grn_motif_enrichment.tsv"
REGULON_FILE = "grn_regulon_targets.tsv"
ACTIVITY_FILE = "grn_aucell.tsv"
METRICS_FILE = "grn_metrics.json"


def _file_record(path: Path) -> dict:
    with path.open("rb") as source:
        digest = hashlib.file_digest(source, "sha256").hexdigest()
    return {"name": path.name, "bytes": path.stat().st_size, "sha256": digest}


def _write_table(table: pd.DataFrame, out_dir: Path, file: str, **kwargs) -> None:
    pending = out_dir / (file + ".partial")
    table.to_csv(pending, sep="\t", **kwargs)
    pending.replace(out_dir / file)


def _rank_expressed_genes(adata, matrix, database_genes: set[str]) -> pd.DataFrame:
    names = pd.Index(adata.var_names, name="gene")
    if sparse.issparse(matrix):
        detected = np.asarray((matrix > 0).sum(axis=0)).ravel()
        mean = np.asarray(matrix.mean(axis=0, dtype=np.float64)).ravel()
        mean_square = np.asarray(matrix.power(2).mean(axis=0, dtype=np.float64)).ravel()
    else:
        detected = np.count_nonzero(matrix > 0, axis=0)
        mean = matrix.mean(axis=0, dtype=np.float64)
        mean_square = np.square(matrix).mean(axis=0, dtype=np.float64)
    features = pd.DataFrame(
        {
            "detection_fraction": detected / adata.n_obs,
            "variance": np.maximum(mean_square - mean**2, 0),
        },
        index=names,
    )
    return features.loc[
        (features["detection_fraction"] >= MIN_DETECTION)
        & (features["variance"] > 0)
        & names.isin(database_genes)
    ].reset_index().sort_values(["variance", "gene"], ascending=[False, True])


def _load_pilot_annotations(path: Path, tf_names: list[str], temporary_path: Path):
    from pyscenic.utils import load_motif_annotations

    columns = [
        "#motif_id", "gene_name", "motif_similarity_qvalue", "orthologous_identity",
        "description",
    ]
    with temporary_path.open("w", encoding="utf-8", newline="") as selected_file:
        pd.DataFrame(columns=columns).to_csv(selected_file, sep="\t", index=False)
        for chunk in pd.read_csv(path, sep="\t", usecols=columns, chunksize=50_000):
            chunk.loc[chunk["gene_name"].isin(tf_names), columns].to_csv(
                selected_file, sep="\t", header=False, index=False,
            )
    try:
        return load_motif_annotations(str(temporary_path))
    finally:
        temporary_path.unlink(missing_ok=True)


def _prune_modules(database, genes: list[str], modules, motif_annotations):
    from ctxcore.genesig import GeneSignature
    from pyscenic.transform import DF_META_DATA, module2df

    if not modules or motif_annotations.empty:
        return DF_META_DATA.copy()

    class ScopedRankings:
        """Cache selected columns while retaining the full ranking background."""

        def __init__(self) -> None:
            self.name = database.name
            self.total_genes = database.total_genes
            self.rankings = database.load(
                GeneSignature(name="pilot", gene2weight=dict.fromkeys(genes, 1.0))
            )

        def load(self, signature):
            return self.rankings.loc[:, self.rankings.columns.isin(signature.genes)]

    scoped = ScopedRankings()
    results = []
    for module in modules:
        enriched = module2df(scoped, module, motif_annotations)
        if not enriched.empty:
            results.append(enriched)
    return pd.concat(results) if results else DF_META_DATA.copy()


def run_grn(
    adata,
    out_dir: Path,
    *,
    tf_list: Path,
    ranking_db: Path,
    motif_annotations: Path,
    workers: int = 1,
    seed: int = 0,
    max_genes: int = 200,
    max_tfs: int = 32,
) -> dict:
    """Infer an exploratory GRN from measured log-normalized RNA in ``adata.X``."""
    from arboreto.core import SGBM_KWARGS, infer_partial_network
    from ctxcore.rnkdb import opendb
    from pyscenic.aucell import aucell
    from pyscenic.transform import df2regulons
    from pyscenic.utils import modules_from_adjacencies

    if workers != 1:
        raise ValueError("The low-memory pilot supports one GRN worker.")
    if max_genes < 20 or max_tfs < 2:
        raise ValueError("The pilot requires a target cap of at least 20 and a TF cap of at least 2.")
    if adata.n_obs < 20 or not adata.var_names.is_unique or not adata.obs_names.is_unique:
        raise ValueError("The GRN requires at least 20 cells and unique cell and gene names.")

    started = perf_counter()
    out_dir = Path(out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    tf_list, ranking_db, motif_annotations = map(Path, (tf_list, ranking_db, motif_annotations))
    inputs = {path.name: _file_record(path) for path in (tf_list, ranking_db, motif_annotations)}
    database = opendb(str(ranking_db), ranking_db.stem)
    matrix = adata.X
    tf_reference = set(tf_list.read_text(encoding="utf-8-sig").split())
    genes = _rank_expressed_genes(adata, matrix, database.geneset)
    target_names = genes["gene"].head(max_genes).tolist()
    tf_names = genes.loc[genes["gene"].isin(tf_reference), "gene"].head(max_tfs).tolist()
    if len(target_names) < 20 or len(tf_names) < 2:
        raise ValueError("Too few expressed genes or TFs matched the ranking database and TF list. Check gene identifiers and the reference profile.")

    inference_names = list(dict.fromkeys(target_names + tf_names))
    inference_idx = adata.var_names.get_indexer(inference_names)
    selected = matrix[:, inference_idx]
    # Only the bounded inference matrix is dense. The full matrix stays sparse,
    # and the arboreto target vector is one-dimensional on current SciPy.
    if sparse.issparse(selected):
        selected = selected.toarray()
    expression = pd.DataFrame(selected, index=adata.obs_names, columns=inference_names)
    predictors = np.ascontiguousarray(expression.loc[:, tf_names].to_numpy(dtype=np.float32))
    print(f"GRNBoost2: {adata.n_obs} cells, {len(target_names)} targets, {len(tf_names)} candidate TFs.", flush=True)
    modeled = []
    for number, target in enumerate(target_names, start=1):
        modeled.append(
            infer_partial_network(
                regressor_type="GBM", regressor_kwargs=SGBM_KWARGS,
                tf_matrix=predictors, tf_matrix_gene_names=tf_names,
                target_gene_name=target, target_gene_expression=expression[target].to_numpy(),
                seed=seed,
            )
        )
        if number % 50 == 0 or number == len(target_names):
            print(f"GRNBoost2: processed {number}/{len(target_names)} targets.", flush=True)
    adjacencies = pd.concat(modeled, ignore_index=True).sort_values(
        ["importance", "TF", "target"], ascending=[False, True, True]
    )
    _write_table(adjacencies, out_dir, ADJACENCY_FILE, index=False)
    targets_with_edges = int(adjacencies["target"].nunique())
    modules = modules_from_adjacencies(adjacencies, expression) if targets_with_edges else []
    del expression, selected, predictors, modeled
    gc.collect()

    print(f"cisTarget: checking motif support for {len(modules)} co-expression modules.", flush=True)
    annotations = _load_pilot_annotations(motif_annotations, tf_names, out_dir / ".pilot_motifs.tsv.partial")
    enrichment = _prune_modules(database, inference_names, modules, annotations)
    regulons = df2regulons(enrichment) if not enrichment.empty else []
    print(f"cisTarget: {len(enrichment)} enriched motif rows, {len(regulons)} supported regulons.", flush=True)
    flattened = enrichment.copy()
    flattened.columns = flattened.columns.droplevel(0)
    if "Context" in flattened.columns:
        flattened["Context"] = flattened["Context"].map(lambda value: "|".join(sorted(value)))
    _write_table(flattened, out_dir, MOTIF_FILE)

    regulon_targets = pd.DataFrame.from_records(
        [
            (regulon.name, regulon.transcription_factor, gene, weight)
            for regulon in regulons
            for gene, weight in regulon.gene2weight.items()
        ],
        columns=["regulon", "tf", "target", "importance"],
    ).sort_values(["regulon", "importance", "target"], ascending=[True, False, True])
    _write_table(regulon_targets, out_dir, REGULON_FILE, index=False)

    activity_chunks = []
    if regulons:
        print(f"AUCell: scoring {len(regulons)} regulons in {adata.n_obs} cells using {adata.n_vars} RNA genes.", flush=True)
        for offset in range(0, adata.n_obs, AUCELL_CHUNK_CELLS):
            stop = min(offset + AUCELL_CHUNK_CELLS, adata.n_obs)
            cells = matrix[offset:stop, :]
            if sparse.issparse(cells):
                cells = cells.toarray()
            block = pd.DataFrame(cells, index=adata.obs_names[offset:stop], columns=adata.var_names)
            scores = aucell(block, regulons, seed=seed, num_workers=1)
            activity_chunks.append(scores)
    activity = (
        pd.concat(activity_chunks).reindex(adata.obs_names)
        if activity_chunks else pd.DataFrame(index=adata.obs_names)
    )
    if regulons and not np.isfinite(activity.to_numpy()).all():
        raise RuntimeError("AUCell generated missing or non-finite activity values.")
    _write_table(activity, out_dir, ACTIVITY_FILE, index_label="cell_id")

    warnings = []
    if not regulons:
        warnings.append("本次设定下没有通过 motif 筛选的候选 regulon。")
        print(f"GRN warning: {warnings[-1]}", flush=True)
    if targets_with_edges < len(target_names):
        warnings.append(f"有 {len(target_names) - targets_with_edges} 个靶基因未推断出候选关联。")
    metrics = {
        "status": "WARN" if warnings else "PASS",
        "detail": " ".join(warnings) if warnings else (
            f"从 {len(tf_names)} 个候选 TF 和 {len(target_names)} 个靶基因中得到 "
            f"{len(regulons)} 个有 motif 支持的候选 regulon，完成 {adata.n_obs} 个细胞的 AUCell 评分。"
        ),
        "method": "Arboreto GRNBoost2 → pySCENIC cisTarget → pySCENIC AUCell",
        "scope": "Exploratory RNA-only pilot. Candidate transcriptional relationships.",
        "cells": int(adata.n_obs),
        "rna_genes_for_aucell": int(adata.n_vars),
        "db_covered_variable_genes": int(len(genes)),
        "candidate_tfs": int(len(tf_names)),
        "grn_targets": int(len(target_names)),
        "targets_with_edges": targets_with_edges,
        "adjacencies": int(len(adjacencies)),
        "modules": int(len(modules)),
        "enriched_motif_rows": int(len(enrichment)),
        "regulons": int(len(regulons)),
        "regulon_target_rows": int(len(regulon_targets)),
        "parameters": {
            "seed": seed, "workers": workers, "min_detection_fraction": MIN_DETECTION,
            "max_genes": max_genes, "max_tfs": max_tfs, "ranking_nes_min": 3.0,
            "ranking_rank_threshold": 1500, "auc_threshold": 0.05,
            "selection": "highest log-normalized variance among ranking-database-covered genes",
        },
        "inputs": inputs,
        "software": {
            name: version(name)
            for name in ("arboreto", "ctxcore", "pyscenic", "numpy", "pandas", "scikit-learn")
        },
        "warnings": warnings,
        "seconds": round(perf_counter() - started, 2),
    }
    pending = out_dir / (METRICS_FILE + ".partial")
    pending.write_text(json.dumps(metrics, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")
    pending.replace(out_dir / METRICS_FILE)
    return metrics
