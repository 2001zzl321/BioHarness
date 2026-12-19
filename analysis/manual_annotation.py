"""Export archived cluster evidence and apply explicitly reviewed labels locally."""

from __future__ import annotations

import argparse
from collections import defaultdict
from contextlib import contextmanager, redirect_stdout
import csv
from datetime import datetime, timezone
import hashlib
from html import escape
import json
import math
from pathlib import Path
import re
import shutil
import sys
from tempfile import TemporaryDirectory

from parent_lineage import conflict_markers, parent_lineage_from_archive, validate_parent_label


_VERSION = 1
_UNKNOWN = {"unknown", "unassigned", "unresolved", "未定", "未定型"}
_SAMPLE = ("sample_id", "sample", "orig.ident", "library_id", "library")
_DONOR = ("donor_id", "patient_id", "donor", "patient", "individual_id", "subject_id")
_BINDING = ("source_sha256", "clustering_sha256", "evidence_sha256")
_TEMPLATE = (*_BINDING, "cluster", "n_cells", "current_cell_type", "current_cell_subtype",
             "suggested_evidence_ids", "cell_type", "cell_subtype", "evidence_ids", "review_note", "reviewed")
_REVIEW_FIELDS = {"cluster", "cell_type", "cell_subtype", "evidence_ids", "review_note", "reviewed"}
_CONTROL = re.compile(r"[\x00-\x1f\x7f]")


def _json_text(data):
    return json.dumps(data, ensure_ascii=False, sort_keys=True, separators=(",", ":"), allow_nan=False)


def _unique_keys(pairs):
    result = {}
    for key, value in pairs:
        if key in result:
            raise ValueError("JSON 中含重复字段。")
        result[key] = value
    return result


def _read_json(path):
    payload = json.loads(Path(path).read_text(encoding="utf-8-sig"), object_pairs_hook=_unique_keys)
    if not isinstance(payload, dict):
        raise ValueError("预期 JSON 对象。")
    return payload


def _write_json(path, data):
    path.write_text(json.dumps(data, ensure_ascii=False, indent=2, allow_nan=False) + "\n", encoding="utf-8")


def _hash_file(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def _hash_document(data):
    return hashlib.sha256(_json_text(data).encode("utf-8")).hexdigest()


def _short_string(value, field, maximum, *, empty=False):
    if not isinstance(value, str) or (not empty and not value.strip()) or len(value.strip()) > maximum or _CONTROL.search(value):
        raise ValueError(f"{field} 需要有效的单行文本。")
    return value.strip()


def _panel(marker_panel):
    if marker_panel is None:
        return {"panel_name": "", "references": [], "cell_types": {}}
    panel = _read_json(marker_panel) if isinstance(marker_panel, (str, Path)) else marker_panel
    if not isinstance(panel, dict):
        raise ValueError("marker 面板需要包含候选细胞类型的 JSON 对象。")
    if "cell_types" not in panel:
        panel = {"cell_types": panel}
    groups = panel["cell_types"]
    if not isinstance(groups, dict) or len(groups) > 100:
        raise ValueError("marker 面板最多支持 100 种候选类型。")
    reference_rows = panel.get("references", [])
    if not isinstance(reference_rows, list):
        raise ValueError("marker 面板的参考来源需要是列表。")
    references = {}
    for item in reference_rows:
        if not isinstance(item, dict):
            raise ValueError("每个参考来源需要提供 ID 及 URL 或书目信息。")
        reference_id = _short_string(item.get("id"), "参考 ID", 80)
        if reference_id in references:
            raise ValueError("marker 面板包含重复的参考 ID。")
        references[reference_id] = {"id": reference_id, **{
            key: _short_string(item[key], "参考信息", 500)
            for key in ("title", "url", "sha256", "version", "citation", "accessed") if key in item
        }}
    parsed = {}
    for name, spec in sorted(groups.items()):
        name = _short_string(name, "候选类型", 100)
        if not isinstance(spec, dict) or name in parsed:
            raise ValueError("每个候选细胞类型需要唯一名称和 marker 定义。")
        exclusion_keys = set(spec) & {"exclusion", "exclude", "negative"}
        if len(exclusion_keys) > 1:
            raise ValueError("每组只能使用一个排除 marker 字段。")
        genes = {}
        for polarity, source_name in (("positive", "positive"), ("exclusion", next(iter(exclusion_keys), "exclusion"))):
            values = spec.get(source_name, [])
            if not isinstance(values, list) or len(values) > 100:
                raise ValueError("每组支持或排除 marker 需要为不超过 100 项的列表。")
            genes[polarity] = list(dict.fromkeys(_short_string(gene, "marker 基因", 100) for gene in values))
        if set(genes["positive"]) & set(genes["exclusion"]):
            raise ValueError("同一候选类型内的 marker 不能同时是支持和排除证据。")
        citation_ids = spec.get("references", [])
        if not isinstance(citation_ids, list) or any(not isinstance(key, str) or key not in references for key in citation_ids):
            raise ValueError("候选类型引用了面板中未声明的参考 ID。")
        parsed[name] = {**genes, "references": list(dict.fromkeys(citation_ids))}
    return {"panel_name": _short_string(panel.get("panel_name", ""), "面板名称", 160, empty=True),
            "references": list(references.values()), "cell_types": parsed}


def _load_source(result):
    import anndata
    import pandas as pd

    root = Path(result).expanduser().resolve()
    matrix, audit_file = root / "annotated.h5ad", root / "audit.json"
    if not matrix.is_file() or not audit_file.is_file():
        raise ValueError("请选择包含 annotated.h5ad 和 audit.json 的 RNA 结果目录。")
    audit = _read_json(audit_file)
    if audit.get("status") not in {"PASS", "WARN"}:
        raise ValueError("RNA 档案尚未通过计算和归档核查。")
    hashes = {name: _hash_file(root / name) for name in ("annotated.h5ad", "audit.json", "ranked_markers.tsv")
              if (root / name).is_file()}
    adata = anndata.read_h5ad(matrix)
    if ("cluster" not in adata.obs or "cell_type" not in adata.obs or not adata.obs_names.is_unique
            or not adata.var_names.is_unique or not {"counts"} <= adata.layers.keys()):
        raise ValueError("H5AD 需要唯一细胞和特征标识、cluster、cell_type 和原始 counts 层。")
    if (adata.n_obs, adata.n_vars) != (audit.get("n_cells_kept"), audit.get("n_genes_kept")):
        raise ValueError("H5AD 维度与 RNA 审查记录不一致。")
    labels = adata.obs["cluster"].astype("string")
    if not len(labels) or labels.isna().any() or (labels.str.strip() != labels).any() or labels.eq("").any():
        raise ValueError("cluster 含空值或前后空白。请先修正源归档。")
    if any(not value or value.strip() != value for value in adata.obs_names.astype(str)):
        raise ValueError("H5AD 含无效细胞标识。")
    cluster_names = sorted(set(labels), key=lambda value: (not value.isdecimal(), int(value) if value.isdecimal() else value))
    partition = pd.Categorical(labels, categories=cluster_names).codes
    clustering = hashlib.sha256()
    for cell_id, cluster_id in zip(adata.obs_names, labels):
        clustering.update((_json_text((str(cell_id), cluster_id)) + "\n").encode("utf-8"))
    return root, audit, adata, cluster_names, partition, hashes, clustering.hexdigest()


def _number(text):
    try:
        value = float(text)
    except (TypeError, ValueError):
        return None
    return value if math.isfinite(value) else None


def _ranked(root, adata, clusters, limit):
    output = {cluster: [] for cluster in clusters}
    path = root / "ranked_markers.tsv"
    if path.is_file():
        with path.open(encoding="utf-8-sig", newline="") as stream:
            for row in csv.DictReader(stream, delimiter="\t"):
                group, gene = row.get("group"), row.get("names")
                if group in output and gene and len(output[group]) < limit:
                    output[group].append({"feature": gene, "score": _number(row.get("scores")),
                                          "logfoldchange": _number(row.get("logfoldchanges")), "pval_adj": _number(row.get("pvals_adj"))})
        return output
    ranks = adata.uns.get("rank_genes_groups", {})
    names = ranks.get("names") if isinstance(ranks, dict) else None
    fields = getattr(getattr(names, "dtype", None), "names", None) or ()
    for cluster in clusters:
        if cluster in fields:
            for index, feature in enumerate(names[cluster][:limit]):
                row = {"feature": str(feature)}
                for source, output_key in (("scores", "score"), ("logfoldchanges", "logfoldchange"), ("pvals_adj", "pval_adj")):
                    column = ranks.get(source)
                    row[output_key] = _number(column[cluster][index]) if column is not None else None
                output[cluster].append(row)
    return output


def _metadata(adata, fields):
    field = next((name for name in fields if name in adata.obs and adata.obs[name].notna().any()), None)
    return (field, adata.obs[field].astype("string").fillna("").replace("", "未记录")) if field else (None, None)


def _detected_features(adata, partition, n_clusters, features, groups):
    import numpy as np
    import pandas as pd
    from scipy import sparse

    names = {str(feature): index for index, feature in enumerate(adata.var_names)}
    symbols = (adata.var["gene_symbol"].astype("string").fillna("").tolist()
               if "gene_symbol" in adata.var else list(names))
    variants = defaultdict(list)
    for index, symbol in enumerate(symbols):
        variants[symbol].append(index)
    columns = {}
    for key, by_symbol in features:
        exact = [names[key]] if key in names else []
        columns[key, by_symbol] = variants.get(key, exact) if by_symbol else exact
    selected = sorted({idx for value in columns.values() for idx in value})
    col_index = {value: position for position, value in enumerate(selected)}
    counts = adata.layers["counts"][:, selected]
    counts = sparse.csc_matrix(counts) if sparse.issparse(counts) else counts
    result = {}
    donor_names = []
    joint_sizes = None
    if groups is not None:
        donor_codes, donor_names = pd.factorize(groups, sort=True)
        joint = partition.astype(np.int64) * len(donor_names) + donor_codes
        joint_sizes = np.bincount(joint, minlength=n_clusters * len(donor_names)).reshape(n_clusters, -1)
    for (key, by_symbol), original in columns.items():
        if not original:
            continue
        block = counts[:, [col_index[index] for index in original]]
        hits = np.asarray((block > 0).sum(axis=1)).ravel() > 0
        totals = np.bincount(partition[hits], minlength=n_clusters)
        donor_hits = (np.bincount(joint[hits], minlength=joint_sizes.size).reshape(n_clusters, -1)
                      if joint_sizes is not None else None)
        result[key, by_symbol] = (totals, donor_hits)
    return result, symbols, names, joint_sizes, donor_names


def _fractions(detected, n_cells, n_detected_out, n_cells_out):
    fraction_in = round(detected / n_cells, 6) if n_cells else None
    fraction_out = round(n_detected_out / n_cells_out, 6) if n_cells_out else None
    delta = round(fraction_in - fraction_out, 6) if fraction_in is not None and fraction_out is not None else None
    return {"fraction_in": fraction_in, "fraction_out": fraction_out, "delta": delta}


def _assemble(source, panel, limit):
    import numpy as np

    root, audit, data, clusters, partition, hashes, clustering = source
    guard = parent_lineage_from_archive(audit, data.obs.get("parent_cell_type"))
    ranked = _ranked(root, data, clusters, limit)
    named_markers = [(name, polarity, gene, spec["references"]) for name, spec in panel["cell_types"].items()
                     for polarity in ("positive", "exclusion") for gene in spec[polarity]]
    if guard:
        named_markers.extend((name, "lineage_conflict", gene, []) for name, genes in conflict_markers(guard).items() for gene in genes)
    sample = _metadata(data, _SAMPLE)
    donor = _metadata(data, _DONOR)
    detection_field, groups = donor if donor[0] else sample
    features = {(row["feature"], False) for rows in ranked.values() for row in rows}
    features.update((gene, True) for _, _, gene, _ in named_markers)
    detection, symbols, names, joint_sizes, donors = _detected_features(data, partition, len(clusters), features, groups)
    sizes = np.bincount(partition, minlength=len(clusters))
    rows = []

    def measure(index, marker_id, feature, by_symbol):
        if (feature, by_symbol) not in detection:
            return {"gene_available": False, "fraction_in": None, "fraction_out": None, "delta": None, "donor_detection": []}
        totals, joint_hits = detection[feature, by_symbol]
        n_in, n_out = int(sizes[index]), data.n_obs - int(sizes[index])
        fractions = _fractions(int(totals[index]), n_in, int(totals.sum() - totals[index]), n_out)
        by_donor = []
        if joint_hits is not None:
            for j, group in enumerate(donors):
                donor_in = int(joint_sizes[index, j])
                if not donor_in:
                    continue
                donor_out = int(joint_sizes[:, j].sum()) - donor_in
                inside = int(joint_hits[index, j])
                outside = int(joint_hits[:, j].sum()) - inside
                by_donor.append({"id": f"{marker_id}.d{j + 1}", "field": detection_field, "value": str(group),
                                 "n_in": donor_in, "n_out": donor_out, "detected_in": inside, "detected_out": outside,
                                 **_fractions(inside, donor_in, outside, donor_out)})
        return {"gene_available": True, **fractions, "donor_detection": by_donor}

    for i, cluster in enumerate(clusters):
        tag = f"C{i + 1:03d}"
        selected = partition == i
        composition = []
        for field, labels in (sample, donor):
            if field:
                for group, count in labels[selected].value_counts(sort=False).sort_index().items():
                    composition.append({"id": f"{tag}.composition.{len(composition) + 1}", "field": field,
                                        "value": str(group), "n_cells": int(count), "fraction": round(int(count) / int(sizes[i]), 6)})
        markers = []
        for k, stats in enumerate(ranked[cluster], 1):
            feature, marker_id = stats["feature"], f"{tag}.marker.{k}"
            gene = symbols[names[feature]] if feature in names and symbols[names[feature]] else feature
            markers.append({"id": marker_id, "gene": gene, **stats, **measure(i, marker_id, feature, False)})
        contrasts = []
        for k, (name, polarity, gene, refs) in enumerate(named_markers, 1):
            marker_id = f"{tag}.contrast.{k}"
            contrasts.append({"id": marker_id, "cell_type": name, "polarity": polarity, "gene": gene,
                              "references": refs, **measure(i, marker_id, gene, True)})
        current = ", ".join(sorted(set(data.obs.loc[selected, "cell_type"].astype("string").fillna("Unknown"))))
        subtypes = data.obs.loc[selected, "cell_subtype"].astype("string").dropna() if "cell_subtype" in data.obs else []
        rows.append({"cluster": cluster, "n_cells": int(sizes[i]), "current_cell_type": current,
                     "current_cell_subtype": ", ".join(sorted(set(subtypes) - {""})), "summary_id": f"{tag}.summary",
                     "markers": markers, "contrasts": contrasts, "composition": composition})
        if guard:
            rows[-1]["parent_lineage"] = guard
    evidence = {
        "schema_version": _VERSION, "source_sha256": hashes["annotated.h5ad"], "clustering_sha256": clustering,
        "source_files": hashes, "n_cells": data.n_obs, "n_clusters": len(clusters), "top_markers": limit,
        "marker_panel": panel, "clusters": rows, "donor_detection_field": detection_field,
        "detection_definition": "Fraction of cells with positive raw RNA counts, within cluster and in all other clusters. Donor rows compare cells within the same archived donor or sample.",
    }
    if guard:
        evidence["parent_lineage"] = guard
    evidence["evidence_sha256"] = _hash_document(evidence)
    return evidence


def _evidence(result_dir, marker_panel, top_markers):
    if type(top_markers) is not int or not 1 <= top_markers <= 50:
        raise ValueError("每簇展示的排序 marker 数须为 1 至 50。")
    source = _load_source(result_dir)
    return source, _assemble(source, _panel(marker_panel), top_markers)


def list_evidence(result_dir, marker_panel=None, top_markers=12):
    """Return evidence without changing labels or writing source files."""
    _, evidence = _evidence(result_dir, marker_panel, top_markers)
    return {"status": "PASS", "detail": "已读取各簇的本地审阅证据。", **evidence}


@contextmanager
def _new_archive(source, destination):
    output = Path(destination).expanduser().resolve()
    if output.exists() or output == source or output.is_relative_to(source):
        raise ValueError("请选取源结果之外的全新输出目录。")
    output.parent.mkdir(parents=True, exist_ok=True)
    with TemporaryDirectory(prefix=".manual-", dir=output.parent) as tmp:
        stage = Path(tmp) / "result"
        stage.mkdir()
        yield output, stage
        if output.exists():
            raise ValueError("输出目录已存在。请保留旧结果并选择新目录。")
        stage.rename(output)


def _write_tsv(path, fields, rows):
    with path.open("w", encoding="utf-8-sig", newline="") as stream:
        writer = csv.DictWriter(stream, fields, delimiter="\t", extrasaction="ignore")
        writer.writeheader()
        writer.writerows(rows)


def _evidence_files(folder, evidence, template=False):
    _write_json(folder / "annotation_evidence.json", evidence)
    for group, filename, fields in (
        ("markers", "annotation_ranked_markers.tsv", ("gene", "feature", "score", "logfoldchange", "pval_adj", "gene_available", "fraction_in", "fraction_out", "delta")),
        ("contrasts", "annotation_marker_contrasts.tsv", ("cell_type", "polarity", "gene", "references", "gene_available", "fraction_in", "fraction_out", "delta")),
        ("composition", "annotation_composition.tsv", ("field", "value", "n_cells", "fraction")),
    ):
        rows = ({"cluster": item["cluster"], **row} for item in evidence["clusters"] for row in item[group])
        _write_tsv(folder / filename, ("cluster", "id", *fields), rows)
    donor_rows = ({"cluster": item["cluster"], "marker_id": row["id"], "gene": row["gene"], **donor}
                  for item in evidence["clusters"] for row in (*item["markers"], *item["contrasts"])
                  for donor in row["donor_detection"])
    _write_tsv(folder / "annotation_donor_detection.tsv", ("cluster", "marker_id", "gene", "id", "field", "value", "n_in", "n_out",
               "detected_in", "detected_out", "fraction_in", "fraction_out", "delta"), donor_rows)
    if template:
        initial = ({**{key: evidence[key] for key in _BINDING}, **item,
                    "cell_type": item.get("parent_lineage", {}).get("parent_type", ""),
                    "suggested_evidence_ids": item["summary_id"], "reviewed": "no"} for item in evidence["clusters"])
        _write_tsv(folder / "annotation_template.tsv", _TEMPLATE, initial)


def export_evidence(result_dir, output_dir, marker_panel=None, top_markers=12):
    source, evidence = _evidence(result_dir, marker_panel, top_markers)
    with _new_archive(source[0], output_dir) as (out, stage):
        _evidence_files(stage, evidence, template=True)
    return {"status": "PASS", "detail": "已导出 marker 对比、组成和人工注释 TSV。", "output_dir": str(out),
            "template_path": str(out / "annotation_template.tsv"), "evidence_path": str(out / "annotation_evidence.json"),
            **{key: evidence[key] for key in (*_BINDING, "n_cells", "n_clusters")}}


def _per_cluster_ids(cluster):
    ids = {cluster["summary_id"]}
    for key in ("markers", "contrasts", "composition"):
        for row in cluster[key]:
            ids.add(row["id"])
            ids.update(item["id"] for item in row.get("donor_detection", []))
    return ids


def _mapped_rows(mapping, evidence):
    if not isinstance(mapping, dict) or any(mapping.get(key) != evidence[key] for key in _BINDING):
        raise ValueError("人工注释未绑定本次归档 H5AD、聚类和证据版本。请重新导出证据。")
    rows = mapping.get("rows")
    if not isinstance(rows, list):
        raise ValueError("人工注释缺少映射行。")
    supported = {cluster["cluster"]: _per_cluster_ids(cluster) for cluster in evidence["clusters"]}
    seen, subtype_parents = {}, {}
    for row in rows:
        if not isinstance(row, dict) or set(row) - _REVIEW_FIELDS:
            raise ValueError("人工注释含不支持的字段。")
        cluster = row.get("cluster")
        if not isinstance(cluster, str) or cluster not in supported or cluster in seen:
            raise ValueError("人工注释含不存在或重复的簇。")
        if row.get("reviewed") is not True:
            raise ValueError("每个簇均需显式确认复核。未定型簇请标为 Unknown。")
        cell_type = _short_string(row.get("cell_type"), "主要细胞类型", 100)
        cell_subtype = _short_string(row.get("cell_subtype", ""), "细胞亚型", 120, empty=True)
        if cell_type.casefold() in _UNKNOWN:
            cell_type = "Unknown"
        if cell_subtype.casefold() in _UNKNOWN:
            cell_subtype = ""
        try:
            cell_type, cell_subtype = validate_parent_label(evidence.get("parent_lineage"), cell_type, cell_subtype)
        except ValueError as exc:
            raise ValueError(f"簇 {cluster} · {exc}") from None
        if cell_type == "Unknown" and cell_subtype:
            raise ValueError("Unknown 主要类型不能指定亚型。")
        if cell_subtype and subtype_parents.setdefault(cell_subtype.casefold(), cell_type.casefold()) != cell_type.casefold():
            raise ValueError("同一亚型名称不能同时属于多个主要类型。")
        ids = row.get("evidence_ids")
        if (not isinstance(ids, list) or not ids or any(not isinstance(key, str) or key not in supported[cluster] for key in ids)
                or len(set(ids)) != len(ids)):
            raise ValueError("每个簇需要引用至少一个本簇证据 ID。证据 ID 不可重复或跨簇。")
        seen[cluster] = {"cluster": cluster, "cell_type": cell_type, "cell_subtype": cell_subtype, "evidence_ids": ids,
                         "review_note": _short_string(row.get("review_note", ""), "复核说明", 1_000, empty=True), "reviewed": True}
    if seen.keys() != supported.keys():
        raise ValueError("人工注释必须覆盖全部已归档簇。未定型簇请明确标为 Unknown。")
    return seen


def _write_reviewed_plot(folder, data):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    import numpy as np

    if "X_umap" not in data.obsm or data.obsm["X_umap"].shape != (data.n_obs, 2):
        raise ValueError("RNA 源归档缺少可复用的 UMAP 坐标。")
    xy = data.obsm["X_umap"]
    if not np.isfinite(xy).all():
        raise ValueError("UMAP 坐标含非有限值。")
    fields = [("cluster", "Archived Leiden clusters")]
    if "parent_cell_type" in data.obs:
        fields.append(("cell_subtype", "Reviewed cell subtypes"))
    else:
        fields.append(("cell_type", "Reviewed cell types"))
    if "parent_cell_type" not in data.obs and data.obs["cell_subtype"].ne("").any():
        fields.append(("cell_subtype", "Reviewed cell subtypes"))
    fig, axes = plt.subplots(1, len(fields), figsize=(5 * len(fields), 5), layout="constrained")
    for ax, (field, title) in zip(axes, fields):
        labels = data.obs[field].astype(str).replace("", "Unassigned")
        for index, group in enumerate(sorted(set(labels))):
            keep = labels.eq(group).to_numpy()
            color = "#8a8b8c" if group in {"Unknown", "Unassigned"} else plt.get_cmap("tab20")(index % 20)
            ax.scatter(xy[keep, 0], xy[keep, 1], label=group, color=color, s=8, linewidths=0)
        ax.set_title(title)
        ax.set_xticks([])
        ax.set_yticks([])
        ax.spines[:].set_visible(False)
        ax.legend(frameon=False, loc="upper left", bbox_to_anchor=(1, 1), fontsize=6, markerscale=1.5)
    fig.savefig(folder / "umap.png", dpi=155, facecolor="white")
    plt.close(fig)


def _write_report(folder, audit, rows):
    header = "<thead><tr><th>Leiden 簇</th><th>细胞数</th><th>主要细胞类型</th><th>亚型</th><th>证据 ID</th><th>复核说明</th></tr></thead>"
    body = "".join("<tr>" + "".join(f"<td>{escape(str(value))}</td>" for value in (
        row["cluster"], row["n_cells"], row["cell_type"], row["cell_subtype"], ", ".join(row["evidence_ids"]), row["review_note"]
    )) + "</tr>" for row in rows)
    links = "".join(f'<li><a href="{filename}">{title}</a></li>' for filename, title in (
        ("manual_annotations.tsv", "人工标签及引用"), ("annotation_evidence.json", "对应的簇级证据"),
        ("annotation_ranked_markers.tsv", "排序 marker"), ("annotation_marker_contrasts.tsv", "支持和排除 marker"),
        ("annotation_composition.tsv", "供者和样本组成"), ("annotation_donor_detection.tsv", "按供者或样本的检出明细"),
        ("audit.json", "审查记录"),
    ))
    links += ''.join(f'<li><a href="reference_drafts/{name}">{name}</a></li>' for name in audit.get('reference_receipts', []))
    if guard := audit.get('parent_lineage'):
        coverage = (f'父类型 {escape(guard["parent_type"])}，共 {audit["n_cells_kept"]:,} 个细胞，'
                    f'{audit["n_unresolved_subtype"]:,} 个细胞的亚型待定。')
    else:
        coverage = f'共 {audit["n_cells_kept"]:,} 个细胞，{audit["n_unknown"]:,} 个为 Unknown。'
    html = (
        '<!doctype html>\n<html lang="zh-CN"><head><meta charset="utf-8"><meta name="viewport" content="width=device-width, initial-scale=1">'
        '<title>人工细胞注释</title><style>body{font:15px "Microsoft YaHei",sans-serif;max-width:1120px;margin:40px auto;padding:0 20px;color:#232938} '
        'table{border-collapse:collapse;min-width:800px;width:100%}th,td{padding:9px;border-bottom:1px solid #ded9d3;'
        'text-align:left;vertical-align:top}th{white-space:nowrap}td:last-child{overflow-wrap:anywhere}.table{overflow:auto}'
        'img{max-width:100%}a{color:#884526}</style>'
        '</head><body><h1>人工细胞注释</h1><p>基于归档的 Leiden 簇、原始计数检出和人工填写的证据。'
        '聚类和 UMAP 坐标沿用源归档。标签需要独立生物学复核。</p>'
        f'<p>{coverage}</p>'
        '<figure><img src="umap.png" alt="Leiden 簇与人工复核标签"></figure>'
        f'<div class="table"><table>{header}<tbody>{body}</tbody></table></div><h2>复核文件</h2><ul>{links}</ul></body></html>\n'
    )
    (folder / "report.html").write_text(html, encoding="utf-8")


def _archive_reference_receipts(root, stage, evidence, rows):
    files = set()
    index = root / 'reference_drafts'
    if not index.is_dir() or index.is_symlink() or index.resolve() != index:
        return []
    for row in rows:
        for name in re.findall(r'annotation-reference-[a-f0-9]{12}\.json', row.get('review_note', '')):
            path = index / name
            try:
                if path.resolve() != path or path.stat().st_size > 2_000_000:
                    continue
                receipt = _read_json(path)
                observed = receipt.get('cluster_evidence') or {}
                if (receipt.get('clustering_sha256') != evidence['clustering_sha256'] or
                        str(observed.get('cluster')) != row['cluster']):
                    continue
                out = stage / 'reference_drafts'
                out.mkdir(exist_ok=True)
                shutil.copyfile(path, out / name)
                files.add(name)
            except (OSError, ValueError):
                continue
    return sorted(files)


def _apply(source, evidence, mapping, output_dir):
    import pandas as pd

    root, audit, data, _, _, hashes, _ = source
    labels = _mapped_rows(mapping, evidence)
    with _new_archive(root, output_dir) as (out, stage):
        if "cell_type_before_manual" not in data.obs:
            data.obs["cell_type_before_manual"] = data.obs["cell_type"].copy()
        if "cell_subtype" in data.obs and "cell_subtype_before_manual" not in data.obs:
            data.obs["cell_subtype_before_manual"] = data.obs["cell_subtype"].copy()
        data.obs["cell_type"] = pd.Categorical([labels[str(group)]["cell_type"] for group in data.obs["cluster"]])
        data.obs["cell_subtype"] = pd.Categorical([labels[str(group)]["cell_subtype"] for group in data.obs["cluster"]])
        data.uns.pop("cell_type_colors", None)
        data.uns.pop("cell_subtype_colors", None)
        provenance = {"schema_version": _VERSION, **{key: evidence[key] for key in _BINDING},
                      "mapping_sha256": _hash_document(labels), "source_run_id": str(audit.get("run_id", "")),
                      "reviewed_in_application": True, "archive_utc": datetime.now(timezone.utc).isoformat()}
        data.uns["manual_annotation"] = provenance
        for name in ("qc_cells.tsv", "samples.csv", "ranked_markers.tsv", "marker_evidence.tsv"):
            if (root / name).is_file():
                shutil.copyfile(root / name, stage / name)
        if not (stage / "qc_cells.tsv").is_file():
            raise ValueError("RNA 源归档缺少 qc_cells.tsv。")
        if not (stage / "marker_evidence.tsv").is_file():
            _write_tsv(stage / "marker_evidence.tsv", ("cluster", "candidate", "gene", "supports"), [])
        rows = [{**labels[item["cluster"]], "n_cells": item["n_cells"], "markers": ", ".join(row["gene"] for row in item["markers"][:6])}
                for item in evidence["clusters"]]
        _write_tsv(stage / "manual_annotations.tsv", ("cluster", "n_cells", "cell_type", "cell_subtype", "evidence_ids", "review_note", "reviewed"),
                   ({**row, "evidence_ids": ",".join(row["evidence_ids"])} for row in rows))
        _write_tsv(stage / "clusters.tsv", ("cluster", "cell_type", "cell_subtype", "n_cells", "markers", "review_note"), rows)
        cells = data.obs.copy()
        cells[["umap_1", "umap_2"]] = data.obsm["X_umap"]
        cells.to_csv(stage / "cells.tsv", sep="\t", index_label="cell_id")
        _evidence_files(stage, evidence)
        archive_receipts = _archive_reference_receipts(root, stage, evidence, rows)
        n_unknown = int(data.obs["cell_type"].eq("Unknown").sum())
        guard = evidence.get("parent_lineage")
        unresolved = int(data.obs["cell_subtype"].eq("").sum()) if guard else None
        checks = list(audit.get("checks") or [])
        detail = (f"继承父类型 {guard['parent_type']}，{unresolved:,} 个细胞的亚型保留为未定。" if guard else
                  f"按人工确认的完整簇级映射归档，{n_unknown:,} 个细胞保留为 Unknown。")
        checks.append({"stage": "人工注释复核", "status": "WARN" if n_unknown or unresolved else "PASS", "detail": detail})
        audit.update(annotation_mode="manual_review", manual_annotation=provenance, checks=checks,
                     n_unknown=n_unknown, cluster_labels=rows, run_id=out.name,
                     network={"status": "SKIP", "detail": "可用当前归档标签另行运行候选网络。"})
        if guard:
            audit["parent_lineage"] = guard
            audit["n_unresolved_subtype"] = unresolved
        if archive_receipts:
            audit['reference_receipts'] = archive_receipts
        if n_unknown or unresolved:
            audit["status"] = "WARN"
        data.write_h5ad(stage / "annotated.h5ad", compression="gzip")
        _write_reviewed_plot(stage, data)
        _write_report(stage, audit, rows)
        _write_json(stage / "audit.json", audit)
        for name, digest in hashes.items():
            if _hash_file(root / name) != digest:
                raise ValueError("源归档在复核过程中发生变化。请重新核对证据。")
    return {"status": audit["status"], "detail": "已将经人工确认的标签归档到新目录。", "output_dir": str(out),
            "audit_path": str(out / "audit.json"), "n_cells": data.n_obs, "n_clusters": len(rows), "n_unknown": n_unknown}


def apply_records(result_dir, mapping, output_dir, marker_panel=None, top_markers=12):
    """Apply an explicitly reviewed structured mapping to a fresh archive."""
    source, evidence = _evidence(result_dir, marker_panel, top_markers)
    return _apply(source, evidence, mapping, output_dir)


def apply_annotations(result_dir, label_file, output_dir, *, evidence_dir=None):
    """Apply an edited TSV with the matching exported evidence manifest."""
    label_path = Path(label_file).expanduser().resolve()
    exported_path = Path(evidence_dir).expanduser().resolve() if evidence_dir else label_path.parent
    exported = _read_json(exported_path / "annotation_evidence.json")
    source, evidence = _evidence(result_dir, exported.get("marker_panel"), exported.get("top_markers"))
    if exported != evidence:
        raise ValueError("导出证据与当前 RNA 源归档不一致。请重新导出。")
    mapping = {key: evidence[key] for key in _BINDING}
    mapping["rows"] = []
    with label_path.open(encoding="utf-8-sig", newline="") as stream:
        reader = csv.DictReader(stream, delimiter="\t")
        fields = reader.fieldnames or []
        if len(fields) != len(set(fields)) or not set(_TEMPLATE) <= set(fields):
            raise ValueError("人工注释 TSV 缺少定义字段或含重复列。请使用导出的模板。")
        for row in reader:
            if None in row or any(row.get(key) != mapping[key] for key in _BINDING):
                raise ValueError("TSV 中的标签没有绑定本次源归档和聚类证据。")
            mapping["rows"].append({**{name: row[name] for name in _REVIEW_FIELDS - {"reviewed", "evidence_ids"}},
                                    "evidence_ids": [key.strip() for key in (row.get("evidence_ids") or "").split(",") if key.strip()],
                                    "reviewed": (row.get("reviewed") or "").strip().lower() in {"yes", "true", "1", "已复核"}})
    return _apply(source, evidence, mapping, output_dir)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--result", type=Path, required=True)
    parser.add_argument("--out", type=Path)
    parser.add_argument("--marker-panel", type=Path)
    parser.add_argument("--top-markers", type=int, default=12)
    parser.add_argument("--evidence-dir", type=Path)
    action = parser.add_mutually_exclusive_group(required=True)
    action.add_argument("--list", action="store_true")
    action.add_argument("--export", action="store_true")
    action.add_argument("--mapping-json")
    action.add_argument("--mapping-tsv", type=Path)
    args = parser.parse_args()
    try:
        if not args.list and args.out is None:
            raise ValueError("请指定新的输出目录。")
        with redirect_stdout(sys.stderr):
            if args.list:
                payload = list_evidence(args.result, args.marker_panel, args.top_markers)
            elif args.export:
                payload = export_evidence(args.result, args.out, args.marker_panel, args.top_markers)
            elif args.mapping_tsv is not None:
                payload = apply_annotations(args.result, args.mapping_tsv, args.out, evidence_dir=args.evidence_dir)
            else:
                argument = args.mapping_json.strip()
                mapping = json.loads(argument, object_pairs_hook=_unique_keys) if argument.startswith("{") else _read_json(argument)
                payload = apply_records(args.result, mapping, args.out, args.marker_panel, args.top_markers)
    except (ValueError, OSError, TypeError, KeyError) as exc:
        print(_json_text({"status": "BLOCK", "detail": f"人工注释无法继续。{exc}"}))
        return 2
    print(_json_text(payload))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
