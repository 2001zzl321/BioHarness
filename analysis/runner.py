"""Connect the Windows desktop application to the existing RNA analysis workflow."""

from __future__ import annotations

import argparse
import csv
import importlib.util
import json
import math
import os
from pathlib import Path
import runpy
import shutil
import sys
from tempfile import TemporaryDirectory

from parent_lineage import parent_lineage_from_archive


_APP = Path(__file__).resolve().parent
_DEMO_NAME = "pbmc3k_hg38.h5"
_DEMO_SOURCE = "https://zenodo.org/records/14884845"
_RANKINGS = "hg38_10kbp_up_10kbp_down_full_tx_v10_clust.genes_vs_motifs.rankings.feather"
_MOTIFS = "motifs-v10nr_clust-nr.hgnc-m0.001-o0.0.tbl"
_HDF5_SIGNATURE = b"\x89HDF\r\n\x1a\n"
_PNG_SIGNATURE = b"\x89PNG\r\n\x1a\n"

_ARTIFACTS = {
    "report": "report.html",
    "audit": "audit.json",
    "umap": "umap.png",
    "qc_cells": "qc_cells.tsv",
    "cells": "cells.tsv",
    "clusters": "clusters.tsv",
    "marker_evidence": "marker_evidence.tsv",
    "ranked_markers": "ranked_markers.tsv",
    "annotated": "annotated.h5ad",
    "sample_sheet": "samples.csv",
    "effective_config": "effective_config.json",
    "trial_comparison": "qc_trial_comparison.html",
    "grn_adjacencies": "grn/grn_adjacencies.tsv",
    "grn_motif_enrichment": "grn/grn_motif_enrichment.tsv",
    "grn_regulon_targets": "grn/grn_regulon_targets.tsv",
    "grn_aucell": "grn/grn_aucell.tsv",
    "grn_metrics": "grn/grn_metrics.json",
}

_METRICS = (
    "run_id", "sample_id", "n_cells_input", "n_cells_kept", "n_genes_kept",
    "n_clusters", "n_unknown", "n_unresolved_subtype", "elapsed_seconds", "peak_rss_mb", "counts_sha256",
    "input_format", "n_features_total_input", "n_genes_input", "input_files",
    "n_samples", "sample_qc", "feature_alignment", "integration",
)
_QC_FIELDS = {"min_genes", "max_genes", "max_mt_pct", "resolution"}
_ANNOTATION_PROFILES = ("pbmc", "exploratory")


def default_data_root() -> Path:
    """Return the writable location used for saved runs and application state."""
    override = os.environ.get("CELL_WORKBENCH_DATA")
    if override:
        return Path(override).expanduser().resolve()
    base = Path(os.environ.get("LOCALAPPDATA") or (Path.home() / ".local" / "share"))
    return base / "CellWorkbench"


def _pipeline_root() -> Path:
    installed = _APP / "scrna_mvp"
    if not installed.is_dir():
        installed = _APP.parent / "scrna_mvp"
    return installed


def demo_input() -> Path:
    """Return the preserved public PBMC3k demo matrix."""
    installed = _APP.parent / "data" / _DEMO_NAME
    if installed.is_file():
        return installed
    return _pipeline_root() / "data" / _DEMO_NAME


def demo_mex_input() -> Path:
    """Return the bundled MEX conversion of the public PBMC3k demo."""
    installed = _APP.parent / "data" / "pbmc3k_mex"
    development = _APP.parent / "desktop_mex_demo" / "mex"
    return installed if installed.is_dir() or not development.is_dir() else development


def is_demo(path: Path) -> bool:
    """Recognize either bundled representation of the public example."""
    selected = Path(path).expanduser().resolve()
    if selected.name in {"matrix.mtx", "matrix.mtx.gz"} and selected.is_file():
        selected = selected.parent
    return selected in {demo_input().resolve(), demo_mex_input().resolve()}


def _has_hdf5_signature(path: Path) -> bool:
    size = path.stat().st_size
    with path.open("rb") as handle:
        offset = 0
        while offset + len(_HDF5_SIGNATURE) <= size:
            handle.seek(offset)
            if handle.read(len(_HDF5_SIGNATURE)) == _HDF5_SIGNATURE:
                return True
            offset = 2 * offset if offset else 512
    return False


def is_manifest(path: Path | None) -> bool:
    return path is not None and Path(path).suffix.lower() in {".csv", ".tsv"} and not Path(path).is_dir()


def manifest_rows(path: Path) -> list[dict]:
    reader = runpy.run_path(str(_pipeline_root() / "multisample.py"))["read_manifest"]
    return reader(path)


def validate_input(path: Path) -> Path:
    """Normalize a MEX folder or perform a quick HDF5 header check."""
    path = Path(path).expanduser().resolve()
    if path.name in {"matrix.mtx", "matrix.mtx.gz"} and path.is_file():
        return path.parent
    if path.is_dir():
        return path
    if is_manifest(path):
        if not path.is_file():
            raise ValueError(f"找不到样本清单 {path.name}。")
        manifest_rows(path)
        return path
    if path.suffix.lower() not in {".h5", ".h5ad"}:
        raise ValueError("请选择 10x MEX 目录、10x H5 或带原始计数的 H5AD 文件。")
    if not path.is_file():
        raise ValueError(f"找不到计数文件 {path.name}。")
    try:
        readable = _has_hdf5_signature(path)
    except OSError as exc:
        raise ValueError(f"无法读取计数文件 {path.name}。") from exc
    if not readable:
        raise ValueError(f"{path.name} 的文件头不是 HDF5。请重新导出或下载计数文件。")
    return path


def inspect_command(path: Path) -> list[str]:
    """Run content screening in its own child process."""
    return _runner_argv() + ["--inspect", "--input", str(Path(path).expanduser().resolve())]


def inspect_input(path: Path) -> dict:
    source = Path(path).expanduser().resolve()
    result = {"status": "BLOCK", "path": str(source), "format": "", "warnings": []}
    pipeline = _pipeline_root()
    try:
        source = validate_input(source)
        result["path"] = str(source)
        if is_manifest(source):
            return _inspect_manifest(source, result)
        result["format"] = "10x MEX" if source.is_dir() else ("10x H5" if source.suffix.lower() == ".h5" else "H5AD")
        sys.path.insert(0, str(pipeline))
        try:
            backend = runpy.run_path(str(pipeline / "run.py"), run_name="rna_input_inspection")
            adata, info = backend["load_counts"](source)
            input_files = backend["input_file_records"](info["parts"])
        finally:
            sys.path.pop(0)
    except Exception as exc:
        result["detail"] = f"{type(exc).__name__}: {exc}"
        return result
    warnings = result["warnings"]
    if adata.n_obs < 20:
        warnings.append("当前细胞数低于分析所需的最低 20 个细胞。")
    has_mito_features = bool(adata.var["gene_symbol"].str.upper().str.startswith("MT-").any())
    if not has_mito_features:
        warnings.append("未发现 MT- 开头的线粒体基因，线粒体比例无法用于常规质控。")
    if info["duplicate_gene_symbols"]:
        warnings.append(f'{info["duplicate_gene_symbols"]} 个重名符号以唯一基因 ID 区分。')
    feature_columns = info.get("feature_columns")
    encodings = info.get("input_encodings", {})
    plain_with_gzip_suffix = [role for role, part in info["parts"].items()
                             if part.suffix.lower() == ".gz" and encodings.get(role) == "plain"]
    if feature_columns == 1:
        warnings.append("单列 MEX 特征表未声明特征类型，按 RNA 计数读取并保留原标识符。")
    if plain_with_gzip_suffix:
        role_labels = {"matrix": "矩阵", "barcodes": "条形码", "features": "特征表"}
        files = "、".join(role_labels[role] for role in plain_with_gzip_suffix)
        warnings.append(f"{files}扩展名为 .gz，实际为明文。已按文件内容读取。")
    result.update(
        status="WARN" if warnings else "PASS",
        format=info["input_format"],
        n_cells=int(adata.n_obs),
        n_genes=int(adata.n_vars),
        n_gene_expression=int(adata.n_vars),
        n_features_total=info["n_features_total"],
        n_nonzero=int(adata.X.nnz),
        has_mito_features=has_mito_features,
        duplicate_gene_symbols=info["duplicate_gene_symbols"],
        input_files=input_files,
        feature_columns=feature_columns,
        input_encodings=encodings,
        plain_with_gzip_suffix=plain_with_gzip_suffix,
        detail="输入结构和原始计数已核对。" + (f' 保留 {adata.n_vars} 项 RNA 特征。' if source.is_dir() else ""),
    )
    return result


def _inspect_manifest(source: Path, result: dict) -> dict:
    samples = []
    for row in manifest_rows(source):
        path = Path(row["counts_path"])
        if is_manifest(path):
            raise ValueError("样本清单中的输入不能指向另一个清单。")
        inspected = inspect_input(path)
        samples.append({
            "sample_id": row["sample_id"], "dataset_id": row.get("dataset_id"), "status": inspected["status"],
            "format": inspected.get("format"), "n_cells": inspected.get("n_cells"),
            "n_genes": inspected.get("n_gene_expression"),
            "feature_columns": inspected.get("feature_columns"), "input_encodings": inspected.get("input_encodings"),
            "plain_with_gzip_suffix": inspected.get("plain_with_gzip_suffix", []),
            "detail": inspected.get("detail"), "warnings": inspected.get("warnings", []),
        })
    statuses = {item["status"] for item in samples}
    status = "BLOCK" if "BLOCK" in statuses else ("WARN" if "WARN" in statuses else "PASS")
    result.update(
        status=status, format="多样本清单", n_samples=len(samples), samples=samples,
        n_cells=sum(item.get("n_cells") or 0 for item in samples) if status != "BLOCK" else None,
        detail="已完成各样本的独立输入检查。共同基因范围和样本质控结果将在联合分析中确定。",
    )
    return result


def _grn_references(reference_dir: Path | None) -> tuple[Path, Path, Path]:
    root = (
        Path(reference_dir).expanduser().resolve()
        if reference_dir is not None else _APP.parent / "data" / "references"
    )
    if reference_dir is None and not root.is_dir():
        root = _pipeline_root() / "references"
    tf_list = root / "tf_list.txt"
    if not tf_list.is_file():
        tf_list = root / "allTFs_hg38.txt"
    paths = (tf_list, root / _RANKINGS, root / _MOTIFS)
    missing = [path.name for path in paths if not path.is_file() or path.stat().st_size == 0]
    if missing:
        raise ValueError("缺少 pySCENIC 参考文件 " + "、".join(missing))
    return paths


def _check_grn(reference_dir: Path | None) -> tuple[Path, Path, Path]:
    references = _grn_references(reference_dir)
    modules = ("arboreto", "ctxcore", "pyscenic", "pyarrow", "attr")
    missing = [module for module in modules if importlib.util.find_spec(module) is None]
    if missing or not (_pipeline_root() / "grn_backend.py").is_file():
        details = "、".join(missing) if missing else "grn_backend.py"
        raise ValueError(f"当前环境缺少可选的 pySCENIC 组件 {details}。")
    return references


def grn_available(reference_dir: Path | None = None) -> bool:
    """Check whether all bounded-demo reference files and packages are installed."""
    try:
        _check_grn(reference_dir)
    except (ValueError, OSError):
        return False
    return True


def _job_options(
    input_path: Path,
    output_dir: Path,
    display_name: str,
    with_grn: bool,
    reference_dir: Path | None,
    allow_custom_grn: bool,
) -> tuple[Path, Path, str, tuple[Path, ...]]:
    source = validate_input(input_path)
    target = Path(output_dir).expanduser().resolve()
    if target.exists():
        raise ValueError("该结果目录已存在。请使用新的运行目录。")
    name = display_name.strip()
    if not name or any(symbol in name for symbol in "\x00\r\n"):
        raise ValueError("请输入一行有效的样本名称。")
    if not (_pipeline_root() / "run.py").is_file():
        raise ValueError("安装目录缺少 RNA 分析程序。")
    references: tuple[Path, ...] = ()
    if with_grn:
        if is_manifest(source):
            raise ValueError("多样本清单先生成 RNA 归档。可在结果页另选细胞群并构网。")
        if not is_demo(source) and not allow_custom_grn:
            raise ValueError("自定义数据启用 pySCENIC 前，请确认输入为人类 GRCh38。")
        references = _check_grn(reference_dir)
    return source, target, name, references


def _runner_argv() -> list[str]:
    return [sys.executable, "-B", "-u", "-X", "utf8", str(Path(__file__).resolve())]


def _validate_qc(qc: dict | None) -> dict:
    if qc is None:
        return {}
    if not isinstance(qc, dict) or set(qc) - _QC_FIELDS:
        raise ValueError("请填写有效的质控与聚类参数。")
    config = _read_json(_pipeline_root() / "config_pbmc.json")
    config.update(qc)
    low, high = config["min_genes"], config["max_genes"]
    if type(low) is not int or type(high) is not int or not 0 < low < high:
        raise ValueError("最低基因数和最高基因数必须是正整数，且最低值小于最高值。")
    mt = config["max_mt_pct"]
    resolution = config["resolution"]
    if type(mt) not in {float, int} or not math.isfinite(mt) or not 0 < mt <= 100:
        raise ValueError("最高线粒体比例必须大于 0 且不超过 100%。")
    if type(resolution) not in {float, int} or not math.isfinite(resolution) or resolution <= 0:
        raise ValueError("聚类分辨率必须为正数。")
    return qc


def _validate_annotation_profile(profile: str) -> str:
    if profile not in _ANNOTATION_PROFILES:
        raise ValueError("注释模式必须为 pbmc 或 exploratory。")
    return profile


def command(
    input_path: Path,
    output_dir: Path,
    display_name: str,
    with_grn: bool,
    reference_dir: Path | None = None,
    *,
    qc: dict | None = None,
    allow_custom_grn: bool = False,
    trial_receipt: Path | None = None,
    annotation_profile: str = "pbmc",
) -> list[str]:
    """Construct the direct child process and its argument list for QProcess."""
    source, target, name, _ = _job_options(
        input_path, output_dir, display_name, with_grn, reference_dir, allow_custom_grn,
    )
    overrides = _validate_qc(qc)
    profile = _validate_annotation_profile(annotation_profile)
    argv = _runner_argv() + ["--input", str(source), "--out", str(target), f"--name={name}",
                             "--annotation-profile", profile]
    if overrides:
        argv.append("--qc=" + json.dumps(overrides, allow_nan=False, separators=(",", ":")))
    if allow_custom_grn:
        argv.append("--human-grch38")
    if with_grn:
        argv.append("--grn")
        if reference_dir is not None:
            argv.extend(("--references", str(Path(reference_dir).expanduser().resolve())))
    if trial_receipt is not None:
        argv.extend(("--trial-receipt", str(Path(trial_receipt).resolve())))
    return argv


def _read_json(path: Path) -> dict:
    content = json.loads(path.read_text(encoding="utf-8-sig"))
    if not isinstance(content, dict):
        raise ValueError("预期 JSON 对象。")
    return content


def _tsv_has_columns(path: Path, columns: set[str], need_row: bool = True) -> bool:
    with path.open("r", encoding="utf-8-sig") as source:
        header = set(source.readline(32768).rstrip("\r\n").split("\t"))
        return columns <= header and (not need_row or bool(source.readline(32768).strip()))


def _png_complete(path: Path) -> bool:
    if path.stat().st_size <= 32:
        return False
    with path.open("rb") as handle:
        if handle.read(len(_PNG_SIGNATURE)) != _PNG_SIGNATURE:
            return False
        handle.seek(-12, os.SEEK_END)
        return handle.read(12)[4:8] == b"IEND"


def _html_complete(path: Path) -> bool:
    if path.stat().st_size < 64:
        return False
    with path.open("rb") as handle:
        if b"<!doctype html>" not in handle.read(64).lower():
            return False
        handle.seek(-64, os.SEEK_END)
        return handle.read(64).rstrip().lower().endswith(b"</html>")


def _check_artifacts(out: Path, checks: dict) -> list[str]:
    problems = []
    for key, check in checks.items():
        rel_path = _ARTIFACTS[key]
        path = out / rel_path
        try:
            if not path.is_file() or not check(path):
                problems.append(rel_path)
        except (OSError, UnicodeError):
            problems.append(rel_path)
    return problems


def _inherited_labels_valid(out, audit):
    try:
        parent = parent_lineage_from_archive(audit)
        if not parent or audit.get("parent_lineage") != parent:
            return False
        with (out / _ARTIFACTS["cells"]).open(encoding="utf-8-sig", newline="") as handle:
            rows = csv.DictReader(handle, delimiter="\t")
            count = 0
            for row in rows:
                if row.get("cell_type") != parent["parent_type"] or row.get("parent_cell_type") != parent["parent_type"] or row.get("cell_subtype") != "":
                    return False
                count += 1
        return audit.get("n_unknown") == 0 and audit.get("n_cells_kept") == audit.get("n_unresolved_subtype") == count
    except (OSError, ValueError):
        return False


def verify(output_dir: Path, with_grn: bool) -> dict:
    """Verify audit/manifests and artifact headers without loading large matrices."""
    out = Path(output_dir).expanduser().resolve()
    artifacts = {
        key: str(out / path) for key, path in _ARTIFACTS.items() if (out / path).is_file()
    }
    if (out.parent / "console.log").is_file():
        artifacts["console"] = str(out.parent / "console.log")
    audit = {}
    errors: list[str] = []
    warnings: list[str] = []
    try:
        audit = _read_json(out / _ARTIFACTS["audit"])
    except (OSError, ValueError) as exc:
        errors.append(f"未能读取 audit.json（{type(exc).__name__}）。请查看运行日志。")
    checks = audit.get("checks")
    if not isinstance(checks, list):
        checks = []
    else:
        checks = [check for check in checks if isinstance(check, dict) and
                  all(isinstance(check.get(key), str) for key in ("stage", "status", "detail"))]
    audit_status = audit.get("status", "")
    if not isinstance(audit_status, str):
        audit_status = ""
    params = audit.get("params")
    profile = params.get("annotation_profile", "pbmc") if isinstance(params, dict) else "pbmc"
    annotation_mode = audit.get("annotation_mode")
    manual = annotation_mode == "manual_review"
    inherited = annotation_mode == "inherited_parent"
    if profile not in _ANNOTATION_PROFILES:
        errors.append("RNA 审查记录中的注释模式不受支持。")
    if audit_status == "BLOCK":
        details = [row.get("detail") for row in checks if isinstance(row, dict) and row.get("status") == "BLOCK"]
        errors.extend(detail for detail in details if detail)
        if not errors:
            errors.append("分析被阻断。请查看审查记录。")
    elif audit_status not in {"PASS", "WARN"}:
        if not errors:
            errors.append("审查记录中缺少支持的流程状态。")
    elif audit_status in {"PASS", "WARN"}:
        missing = _check_artifacts(out, {
            "report": _html_complete,
            "umap": _png_complete,
            "annotated": _has_hdf5_signature,
            "qc_cells": lambda p: _tsv_has_columns(p, {"cell_id", "qc_pass"}),
            "cells": lambda p: _tsv_has_columns(
                p, {"cell_id", "cluster", "cell_type", "umap_1", "umap_2"} | ({"cell_subtype"} if manual or inherited else set()),
            ),
            "clusters": lambda p: _tsv_has_columns(p, {"cluster", "cell_type", "n_cells"}),
            "marker_evidence": lambda p: _tsv_has_columns(
                p, {"cluster", "candidate", "gene", "supports"}, need_row=profile != "exploratory",
            ),
        })
        if missing:
            errors.append("RNA 产物缺失或格式校验失败 " + "、".join(missing))
        if not isinstance(audit.get("n_cells_kept"), int) or audit["n_cells_kept"] <= 0:
            errors.append("审查记录中没有有效的保留细胞数。")
        if inherited and not _inherited_labels_valid(out, audit):
            errors.append("父谱系记录、逐细胞标签及未定亚型计数不一致。")
        if profile == "exploratory" and not (manual or inherited) and audit.get("n_unknown") != audit.get("n_cells_kept"):
            errors.append("探索性模式要求所有保留细胞的注释状态为 Unknown。")
    warnings.extend(
        row["detail"] for row in checks
        if isinstance(row, dict) and row.get("status") == "WARN" and row.get("detail")
    )

    rna_ok = not errors
    network = audit.get("network")
    if not isinstance(network, dict):
        network = {}
    grn_ok = None
    grn_metrics = {}
    if with_grn:
        grn_ok = False
        if rna_ok and network.get("status") in {"PASS", "WARN"}:
            try:
                grn_metrics = _read_json(out / _ARTIFACTS["grn_metrics"])
            except (OSError, ValueError) as exc:
                warnings.append(f"未能读取网络指标（{type(exc).__name__}）。RNA 结果可单独查看。")
            else:
                has_regulons = isinstance(grn_metrics.get("regulons"), int) and grn_metrics["regulons"] > 0
                missing = _check_artifacts(out, {
                    "grn_adjacencies": lambda p: _tsv_has_columns(p, {"TF", "target", "importance"}, False),
                    "grn_motif_enrichment": lambda p: _tsv_has_columns(p, {"NES", "TargetGenes"}, has_regulons),
                    "grn_regulon_targets": lambda p: _tsv_has_columns(p, {"regulon", "tf", "target"}, has_regulons),
                    "grn_aucell": lambda p: _tsv_has_columns(p, {"cell_id"}),
                })
                if missing:
                    warnings.append("网络产物缺失或格式校验失败 " + "、".join(missing))
                if grn_metrics.get("status") != network.get("status"):
                    warnings.append("网络审查与指标状态不一致。")
                else:
                    grn_ok = not missing
        if rna_ok and not grn_ok and not grn_metrics:
            warnings.append(network.get("detail", "所请求的基因调控网络阶段没有可核验的结果。"))
        if rna_ok and grn_ok and network.get("status") == "WARN" and network.get("detail"):
            warnings.append(network["detail"])
    status = "BLOCK" if not rna_ok else ("WARN" if audit_status == "WARN" or warnings else "PASS")
    result = {
        **{name: audit.get(name) for name in _METRICS},
        "status": status, "audit_status": audit_status, "checks": checks, "network": network,
        "annotation_profile": profile if profile in _ANNOTATION_PROFILES else None,
        "annotation_mode": annotation_mode if manual or inherited else None,
        "ok": rna_ok and grn_ok is not False, "rna_ok": rna_ok, "grn_ok": grn_ok,
        "audit": audit, "grn_metrics": grn_metrics, "artifacts": artifacts,
        "errors": errors, "warnings": warnings, "output_dir": str(out),
    }
    try:
        comparison = _read_json(out / "qc_trial_result.json")
    except (OSError, ValueError):
        pass
    else:
        result["trial_comparison"] = comparison
    return result


def _execute(
    source: Path, target: Path, name: str, references: tuple[Path, ...],
    qc: dict, allow_custom_grn: bool, annotation_profile: str = "pbmc",
    *, trial_config=None, original_sample=None,
) -> int:
    pipeline = _pipeline_root()
    bundled_demo = is_demo(source)
    with_grn = bool(references)
    print(f"分析输入 {source.name}", flush=True)
    if annotation_profile == "exploratory":
        print("探索性模式 · 运行 RNA 质控和聚类，细胞类型保留为 Unknown。", flush=True)
    elif not bundled_demo:
        print("使用人 PBMC 示例的质控与标记配置。自定义数据的注释需要按组织与物种复核。", flush=True)
    with TemporaryDirectory(prefix=".rna-input-", dir=target.parent) as temporary:
        sheet = Path(temporary) / "samples.csv"
        bundled_config = pipeline / "config_pbmc.json"
        config_path = bundled_config
        if qc or annotation_profile != "pbmc" or trial_config:
            effective = dict(trial_config) if trial_config else _read_json(bundled_config)
            effective.update(qc)
            effective["annotation_profile"] = annotation_profile
            config_path = Path(temporary) / "effective_config.json"
            config_path.write_text(json.dumps(effective, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")
        with sheet.open("w", encoding="utf-8", newline="") as handle:
            if is_manifest(source):
                fields = ("sample_id", "counts_path", "dataset_id", "donor_id", "condition", "batch",
                          "species", "reference", "source")
                writer = csv.DictWriter(handle, fieldnames=fields, extrasaction="ignore")
                writer.writeheader()
                writer.writerows(manifest_rows(source))
            else:
                writer = csv.writer(handle)
                writer.writerow(("sample_id", "counts_path", "reference", "source"))
                source_label = _DEMO_SOURCE if bundled_demo else (
                    "自定义本地输入（探索性聚类，标签待定）" if annotation_profile == "exploratory"
                    else "自定义本地输入（当前使用人 PBMC 示例配置）"
                )
                reference = "GRCh38" if bundled_demo else ("GRCh38（用户确认）" if allow_custom_grn else "")
                prior = original_sample or {}
                writer.writerow((prior.get("sample_id") or name, str(source),
                                 prior.get("reference", reference), prior.get("source", source_label)))
        arguments = [
            str(pipeline / "run.py"), "--samples", str(sheet),
            "--config", str(config_path), "--out", str(target),
        ]
        if with_grn:
            for flag, path in zip(("--tf-list", "--ranking-db", "--motif-annotations"), references):
                arguments.extend((flag, str(path)))
        saved_argv = sys.argv
        sys.argv = arguments
        sys.path.insert(0, str(pipeline))
        os.environ.setdefault("SCRNA_THREADS", "2")
        exit_code = 0
        try:
            runpy.run_path(arguments[0], run_name="__main__")
        except SystemExit as exc:
            if isinstance(exc.code, int):
                exit_code = exc.code
            elif exc.code is not None:
                print(str(exc.code), file=sys.stderr, flush=True)
                exit_code = 1
        finally:
            sys.argv = saved_argv
            sys.path.remove(str(pipeline))
        if (target / "audit.json").is_file():
            shutil.copyfile(sheet, target / "samples.csv")
            if config_path != bundled_config:
                shutil.copyfile(config_path, target / "effective_config.json")
    if target.is_dir():
        review = verify(target, with_grn)
        for error in review["errors"]:
            print(error, file=sys.stderr, flush=True)
        for warning in review["warnings"]:
            print(warning, flush=True)
        print(f"产物核查 {review['status']}", flush=True)
        if not review["rna_ok"]:
            return exit_code or 2
        if review["grn_ok"] is False:
            return exit_code or 3
    return exit_code


def _run(
    input_path: Path, output_dir: Path, display_name: str, with_grn: bool, reference_dir: Path | None,
    qc: dict | None, allow_custom_grn: bool, trial_receipt: Path | None = None,
    annotation_profile: str = "pbmc",
) -> int:
    source, target, name, references = _job_options(
        input_path, output_dir, display_name, with_grn, reference_dir, allow_custom_grn,
    )
    overrides = _validate_qc(qc)
    profile = _validate_annotation_profile(annotation_profile)
    target.parent.mkdir(parents=True, exist_ok=True)
    lock_path = target.parent / f".{target.name}.running"
    try:
        with lock_path.open("x", encoding="ascii") as lock:
            lock.write(f"{os.getpid()}\n")
    except FileExistsError as exc:
        raise ValueError("该运行目录正在使用。请使用新的运行目录。") from exc
    try:
        if target.exists():
            raise ValueError("该结果目录已存在。请使用新的运行目录。")
        trial = _verify_trial(trial_receipt, source, overrides, profile) if trial_receipt else None
        baseline = Path(trial["baseline"]) if trial else None
        original = _read_json(baseline / "audit.json") if baseline else None
        code = _execute(source, target, name, references, overrides, allow_custom_grn, profile,
                        trial_config=trial.get("execution_config") if trial else None, original_sample=original)
        if trial and code in (0, 3):
            from qc_preview import compare_trial
            from trial_report import write_comparison

            actual = _read_json(target / "audit.json")
            comparison = compare_trial(trial, actual)
            comparison["baseline_metrics"] = {key: original.get(key) for key in ("n_cells_kept", "n_genes_kept", "n_clusters", "n_unknown")}
            comparison["model_review"] = trial["model_review"]
            (target / "qc_trial_result.json").write_text(
                json.dumps(comparison, ensure_ascii=False, indent=2) + "\n", encoding="utf-8",
            )
            write_comparison(target, baseline, original, actual, comparison)
        return code
    finally:
        lock_path.unlink(missing_ok=True)


def _verify_trial(receipt: Path, source: Path, overrides: dict, annotation_profile: str = "pbmc") -> dict:
    from qc_preview import preview

    record = _read_json(receipt)
    baseline, prior = record.get("baseline"), record.get("preview")
    if not isinstance(baseline, str) or not isinstance(prior, dict):
        raise ValueError("质控试算回执无效，请重新试算。")
    actual = preview(Path(baseline), overrides, input_path=source)
    if actual.get("annotation_profile") != annotation_profile or prior.get("annotation_profile", "pbmc") != annotation_profile:
        raise ValueError("注释模式与基线试算不一致。请保留基线模式重新运行。")
    if (not actual.get("input_match") or not actual.get("rerun_config_compatible")
            or actual.get("status") == "BLOCK"
            or any(actual.get(field) != prior.get(field) for field in (
                "config_after", "provenance", "after_kept", "scope", "sample_changes", "execution_config"))):
        raise ValueError("基线、原始输入或试算结果已变化，请重新试算后再启动。")
    print(f"质控试算已核对 · 预计保留 {actual['after_kept']:,} 个细胞", flush=True)
    claimed = record.get("model_review")
    review = {}
    if isinstance(claimed, dict) and isinstance(claimed.get("model"), str):
        review["model"] = claimed["model"][:128]
        ids = claimed.get("evidence_ids")
        if isinstance(ids, list):
            review["evidence_ids"] = [value[:80] for value in ids[:12] if isinstance(value, str)]
        patch = claimed.get("params_patch")
        if isinstance(patch, dict):
            review["params_patch"] = _validate_qc(patch)
    actual["baseline"] = baseline
    actual["model_review"] = review
    return actual


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input", type=Path, required=True)
    parser.add_argument("--out", type=Path)
    parser.add_argument("--name")
    parser.add_argument("--inspect", action="store_true")
    parser.add_argument("--grn", action="store_true")
    parser.add_argument("--references", type=Path)
    parser.add_argument("--qc", help="JSON object overriding selected QC and clustering parameters")
    parser.add_argument("--annotation-profile", choices=_ANNOTATION_PROFILES, default="pbmc")
    parser.add_argument("--human-grch38", action="store_true", help="Explicit user declaration for a custom GRN input")
    parser.add_argument("--trial-receipt", type=Path, help="Local QC preview receipt for a separate RNA run")
    args = parser.parse_args()
    if args.inspect:
        observation = inspect_input(args.input)
        print(json.dumps(observation, ensure_ascii=False, allow_nan=False), flush=True)
        return 2 if observation["status"] == "BLOCK" else 0
    if args.out is None or args.name is None:
        parser.error("--out and --name are required when running analysis")
    try:
        qc = json.loads(args.qc) if args.qc else None
        return _run(args.input, args.out, args.name, args.grn, args.references, qc, args.human_grch38,
                    args.trial_receipt, args.annotation_profile)
    except (ValueError, OSError) as exc:
        print(f"分析无法继续（{exc}）", file=sys.stderr, flush=True)
        return 2


if __name__ == "__main__":
    raise SystemExit(main())
