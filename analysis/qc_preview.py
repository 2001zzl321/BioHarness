"""Show the effect of changing RNA cell QC cutoffs using archived metrics."""

from __future__ import annotations

import argparse
import csv
import hashlib
import json
import math
import re
import runpy
import struct
from pathlib import Path
from urllib.parse import quote


_FIELDS = ("min_genes", "max_genes", "max_mt_pct", "resolution")
_FLAGS = ("qc_low_genes", "qc_high_genes", "qc_high_mt")
_BOOL = {"True": True, "False": False}
_PART_NAMES = {
    "matrix": ("matrix.mtx", "matrix.mtx.gz"),
    "barcodes": ("barcodes.tsv", "barcodes.tsv.gz"),
    "features": ("features.tsv", "features.tsv.gz", "genes.tsv", "genes.tsv.gz"),
}
_DEFAULT_RETENTION = 0.5
_ANNOTATION_PROFILES = ("pbmc", "exploratory")
_SAMPLE_FIELDS = ("sample_key", "dataset_id", "sample_id", "donor_id", "condition", "batch", "species", "reference", "source")
_JOINT_FLAGS = ("joint_included", "no_common_feature_counts", "no_retained_feature_counts")
_SCOPE_JOINT_QC = "pre_alignment_cell_qc"


def _finite_positive(value, maximum=None):
    if type(value) not in (int, float) or value <= 0 or (maximum is not None and value > maximum):
        return False
    try:
        return math.isfinite(value)
    except OverflowError:
        return False


def validate_proposal(proposed: dict) -> dict:
    """Validate partial changes before merging them with the archived settings."""
    if not isinstance(proposed, dict) or set(proposed) - set(_FIELDS):
        raise ValueError("仅支持最低基因数、最高基因数、线粒体比例和聚类分辨率。")
    for name in ("min_genes", "max_genes"):
        if name in proposed and (type(proposed[name]) is not int or proposed[name] <= 0):
            raise ValueError("最低与最高基因数必须是正整数。")
    if {"min_genes", "max_genes"} <= proposed.keys() and proposed["min_genes"] >= proposed["max_genes"]:
        raise ValueError("最低基因数必须小于最高基因数。")
    if "max_mt_pct" in proposed and not _finite_positive(proposed["max_mt_pct"], 100):
        raise ValueError("最高线粒体比例必须大于 0 且不超过 100%。")
    if "resolution" in proposed and not _finite_positive(proposed["resolution"]):
        raise ValueError("聚类分辨率必须为有限的正数。")
    return {key: proposed[key] for key in _FIELDS if key in proposed}


def _read_json(path: Path) -> tuple[dict, str]:
    data = path.read_bytes()
    obj = json.loads(data.decode("utf-8-sig"))
    if not isinstance(obj, dict):
        raise ValueError(f"{path.name} 应为 JSON 对象。")
    return obj, hashlib.sha256(data).hexdigest()


def _file_hash(path: Path) -> str:
    with path.open("rb") as handle:
        return hashlib.file_digest(handle, "sha256").hexdigest()


def _is_sha256(value) -> bool:
    return type(value) is str and bool(re.fullmatch(r"[0-9a-fA-F]{64}", value))


def _settings(result_dir: Path, audit: dict) -> tuple[dict, dict, str | None]:
    config = audit.get("params")
    if not isinstance(config, dict) or not set(_FIELDS) <= config.keys():
        raise ValueError("原始审查缺少完整的质控与聚类参数。")
    original = validate_proposal({key: config[key] for key in _FIELDS})
    effective_path = result_dir / "effective_config.json"
    if not effective_path.is_file():
        return config, original, None
    stored, digest = _read_json(effective_path)
    recorded = audit.get("config_sha256")
    if recorded is not None and (not _is_sha256(recorded) or digest != recorded.lower()):
        raise ValueError("有效配置文件与原始审查的 SHA-256 不一致。")
    # The pipeline added the retention alert default to the in-memory parameters.
    stored.setdefault("min_qc_retention_fraction", _DEFAULT_RETENTION)
    compare = {**config}
    compare.setdefault("min_qc_retention_fraction", _DEFAULT_RETENTION)
    for settings in (stored, compare):
        settings.setdefault("annotation_profile", "pbmc")
    if stored != compare:
        raise ValueError("有效配置文件与原始审查记录参数不一致。")
    return config, original, digest


def _float32(number) -> float:
    return struct.unpack("<f", struct.pack("<f", number))[0]


def _mt_value(text: str, n_genes: int) -> float | None:
    if not text and n_genes == 0:
        return None
    value = float(text)
    if not math.isfinite(value) or not 0 <= value <= 100:
        raise ValueError("线粒体比例无效。")
    # The workflow calculates percentages from float32 count matrices.
    # Reconstruct the dtype used by pandas when comparing with the threshold.
    return _float32(value)


def _flags(n_genes: int, mt: float | None, config: dict) -> tuple[bool, bool, bool]:
    return (
        n_genes < config["min_genes"],
        n_genes >= config["max_genes"],
        mt is not None and mt >= config["mt32"],
    )


def _scan(path: Path, before: dict, after: dict, samples: dict | None = None) -> tuple[dict, str]:
    original = {**before, "mt32": _float32(before["max_mt_pct"])}
    proposal = {**after, "mt32": _float32(after["max_mt_pct"])}
    initial = path.stat()
    ids = set()
    before_counts = dict.fromkeys(_FLAGS, 0)
    after_counts = dict.fromkeys(_FLAGS, 0)
    before_kept = after_kept = added = removed = 0
    sample_changes = {
        key: {**{field: sample[field] for field in _SAMPLE_FIELDS[:3]}, "n_cells_input": 0,
              "before_kept": 0, "after_kept": 0, "added": 0, "removed": 0, "before_joint_kept": 0,
              "before_lost_common": 0, "before_lost_retained": 0, "flags_before": dict.fromkeys(_FLAGS, 0),
              "flags_after": dict.fromkeys(_FLAGS, 0), "has_mitochondrial_metrics": sample["mt_metrics_available"]}
        for key, sample in (samples or {}).items()
    }
    with path.open("r", encoding="utf-8-sig", newline="") as handle:
        rows = csv.DictReader(handle, delimiter="\t")
        names = rows.fieldnames or []
        required = {"cell_id", "n_genes_by_counts", "qc_pass", *_FLAGS}
        if samples:
            required.update((*_SAMPLE_FIELDS, "barcode_raw", *_JOINT_FLAGS))
        if not required <= set(names) or len(names) != len(set(names)):
            raise ValueError("qc_cells.tsv 缺少必要列或含重复列名。")
        has_mt = "pct_counts_mt" in names
        for number, row in enumerate(rows, 2):
            try:
                if None in row or any(value is None for value in row.values()):
                    raise ValueError("各行数据列数须一致。")
                cell_id = row["cell_id"]
                if not cell_id.strip() or cell_id in ids:
                    raise ValueError("细胞标识为空或重复。")
                n_genes = int(row["n_genes_by_counts"])
                if n_genes < 0:
                    raise ValueError("基因计数不能为负数。")
                sample = samples[row["sample_key"]] if samples else None
                mt_expected = sample["mt_metrics_available"] if sample else has_mt
                mt = _mt_value(row["pct_counts_mt"], n_genes) if mt_expected else None
                flags_before = _flags(n_genes, mt, original)
                flags_after = _flags(n_genes, mt, proposal)
                before_pass = not any(flags_before)
                after_pass = not any(flags_after)
                recorded = tuple(_BOOL[row[name]] for name in _FLAGS)
                if recorded != flags_before or _BOOL[row["qc_pass"]] != before_pass:
                    raise ValueError("该行基线标志与记录的原始参数不一致。")
                if sample:
                    if (any(row[key] != sample[key] for key in _SAMPLE_FIELDS) or not row["barcode_raw"]
                            or cell_id != f'{sample["sample_key"]}|{quote(row["barcode_raw"], safe="")}'):
                        raise ValueError("细胞标识或样本来源与基线不一致。")
                    if not mt_expected and row.get("pct_counts_mt"):
                        raise ValueError("线粒体指标与基线文库元数据不一致。")
                    inclusion, lost_common, lost_retained = (_BOOL[row[key]] for key in _JOINT_FLAGS)
                    if sum((inclusion, lost_common, lost_retained)) != before_pass:
                        raise ValueError("共同基因过滤标志与逐样本细胞质控不一致。")
                    change = sample_changes[row["sample_key"]]
                    change["n_cells_input"] += 1
                    change["before_kept"] += before_pass
                    change["after_kept"] += after_pass
                    change["added"] += not before_pass and after_pass
                    change["removed"] += before_pass and not after_pass
                    change["before_joint_kept"] += inclusion
                    change["before_lost_common"] += lost_common
                    change["before_lost_retained"] += lost_retained
                    for flag, old, new in zip(_FLAGS, flags_before, flags_after, strict=True):
                        change["flags_before"][flag] += old
                        change["flags_after"][flag] += new
            except (KeyError, ValueError, OverflowError) as exc:
                reason = str(exc) if isinstance(exc, ValueError) else "存在无效的数值或布尔标志。"
                raise ValueError(f"qc_cells.tsv 第 {number} 行无效。{reason}") from exc
            ids.add(cell_id)
            for flag, old, new in zip(_FLAGS, flags_before, flags_after, strict=True):
                before_counts[flag] += old
                after_counts[flag] += new
            before_kept += before_pass
            after_kept += after_pass
            added += not before_pass and after_pass
            removed += before_pass and not after_pass
    digest = _file_hash(path)
    last = path.stat()
    if (initial.st_size, initial.st_mtime_ns) != (last.st_size, last.st_mtime_ns):
        raise ValueError("质控文件在读取过程中改变，请重新载入结果。")
    result = {
        "n_cells_input": len(ids),
        "before_kept": before_kept, "after_kept": after_kept, "added": added, "removed": removed,
        "flags_before": before_counts, "flags_after": after_counts, "has_mitochondrial_metrics": has_mt,
    }
    if samples:
        result["sample_changes"] = list(sample_changes.values())
        result["baseline_joint_kept"] = sum(row["before_joint_kept"] for row in sample_changes.values())
    return result, digest


def _check_baseline(audit: dict, result: dict, samples: dict | None = None) -> None:
    kept_field = "n_cells_qc_pass" if samples else "n_cells_kept"
    for recorded, checked in (("n_cells_input", "n_cells_input"), (kept_field, "before_kept")):
        value = audit.get(recorded)
        if type(value) is not int or value != result[checked]:
            raise ValueError("审查记录的基线细胞数与逐细胞质控表不一致。")
    baseline_flags = audit.get("qc_flags")
    if baseline_flags is not None and (
        not isinstance(baseline_flags, dict)
        or any(type(baseline_flags.get(name)) is not int for name in _FLAGS)
        or baseline_flags != result["flags_before"]
    ):
        raise ValueError("审查记录的基线过滤标志与逐细胞质控表不一致。")
    ratio = audit.get("qc_retention_fraction")
    expected = result.get("baseline_joint_kept", result["before_kept"]) / result["n_cells_input"]
    if ratio is not None and (
        type(ratio) not in (int, float) or not 0 <= ratio <= 1
        or not math.isclose(ratio, expected, rel_tol=0.0, abs_tol=1e-8)
    ):
        raise ValueError("审查记录的基线保留率与逐细胞质控表不一致。")
    if samples:
        if audit.get("n_cells_kept") != result["baseline_joint_kept"]:
            raise ValueError("归档的联合分析细胞数量与逐细胞审查不一致。")
        keys = (("n_cells_input", "n_cells_input"), ("n_cells_qc_pass", "before_kept"),
                ("n_cells_kept", "before_joint_kept"), ("lost_all_common_features", "before_lost_common"),
                ("lost_all_retained_features", "before_lost_retained"), ("qc_flags", "flags_before"))
        for change in result["sample_changes"]:
            sample = samples[change["sample_key"]]
            if any(sample.get(key) != change[old_key] for key, old_key in keys):
                raise ValueError(f'文库 {sample["sample_key"]} 的逐样本质控结果与审查不一致。')


def _file_records(parts: list[dict]) -> list[dict]:
    if not isinstance(parts, list) or len(parts) not in (1, 3) or not all(isinstance(part, dict) for part in parts):
        raise ValueError("审查中的输入文件清单格式无效。")
    expected = {"matrix"} if len(parts) == 1 else set(_PART_NAMES)
    roles = [part.get("role") for part in parts]
    if not all(type(role) is str for role in roles) or set(roles) != expected:
        raise ValueError("审查中的输入文件清单角色无效。")
    for part in parts:
        name, size = part.get("name"), part.get("bytes")
        if (
            type(name) is not str or not name or "/" in name or "\\" in name
            or not _is_sha256(part.get("sha256")) or type(size) is not int or size <= 0
        ):
            raise ValueError("审查中的输入文件名称、大小或 SHA-256 无效。")
        if len(parts) == 3 and name not in _PART_NAMES[part["role"]]:
            raise ValueError("审查中的 MEX 输入文件名称不受支持。")
    return [{key: part[key] for key in ("role", "name", "bytes", "sha256")} for part in parts]


def _archived_parts(audit: dict) -> list[dict]:
    parts = audit.get("input_files")
    if parts is None:
        return []
    safe = _file_records(parts)
    if len(parts) == 3 and audit.get("counts_sha256_scope") == "canonical_input_file_records_json":
        encoded = json.dumps(safe, ensure_ascii=False, sort_keys=True, separators=(",", ":")).encode("utf-8")
        if hashlib.sha256(encoded).hexdigest() != str(audit.get("counts_sha256")).lower():
            raise ValueError("审查中的 MEX 汇总哈希与输入文件清单不一致。")
    if len(parts) == 1 and audit.get("counts_sha256") is not None:
        if str(audit["counts_sha256"]).lower() != safe[0]["sha256"].lower():
            raise ValueError("审查中的输入哈希与文件清单不一致。")
    return safe


def _archived_samples(audit: dict) -> tuple[dict, list[dict]]:
    archive = audit.get("sample_qc")
    method = audit.get("integration")
    if (audit.get("status") not in ("PASS", "WARN") or not isinstance(method, dict)
            or method.get("method") != "uncorrected_joint_pca" or method.get("batch_corrected") is not False):
        raise ValueError("多样本试算需要一份已完成的未校正联合 RNA 基线。")
    if not isinstance(archive, list) or len(archive) < 2 or audit.get("n_samples") != len(archive):
        raise ValueError("多样本基线缺少完整的样本记录。")
    samples = {}
    for row in archive:
        if (not isinstance(row, dict) or any(type(row.get(key)) is not str for key in _SAMPLE_FIELDS)
                or not row["dataset_id"] or not row["sample_id"] or type(row.get("mt_metrics_available")) is not bool
                or any(type(row.get(k)) is not int or row[k] <= 0
                       for k in ("n_cells_input", "n_cells_qc_pass", "n_cells_kept"))):
            raise ValueError("多样本基线的样本元数据无效。")
        expected = "|".join(quote(row[key], safe="") for key in ("dataset_id", "sample_id"))
        if row["sample_key"] != expected or expected in samples:
            raise ValueError("多样本基线的样本标识不一致或重复。")
        samples[expected] = row

    parts = audit.get("input_files")
    if (audit.get("counts_sha256_scope") != "canonical_multisample_input_records_json" or not isinstance(parts, list)
            or any(not isinstance(part, dict) or type(part.get("sample_key")) is not str
                   or part["sample_key"] not in samples for part in parts)):
        raise ValueError("多样本基线缺少可核对的按样本输入清单。")
    safe = []
    for sample_key, sample in samples.items():
        records = [part for part in parts if part["sample_key"] == sample_key]
        for part, fields in zip(records, _file_records(records), strict=True):
            identity = {field: sample[field] for field in _SAMPLE_FIELDS[:3]}
            if any(part.get(field) != value for field, value in identity.items()):
                raise ValueError("文件清单中的样本身份与基线不一致。")
            safe.append({**identity, **fields})
    encoded = json.dumps(safe, ensure_ascii=False, sort_keys=True, separators=(",", ":")).encode("utf-8")
    if hashlib.sha256(encoded).hexdigest() != str(audit.get("counts_sha256")).lower():
        raise ValueError("多样本基线的汇总 SHA-256 与按样本输入清单不一致。")
    return samples, safe


def _matches_input(source: Path | None, audit: dict, parts: list[dict]) -> tuple[bool | None, str]:
    if source is None:
        return None, "选择本次运行的原始输入后可以核对其校验值。"
    path = Path(source).expanduser()
    if str(path).startswith(("\\\\", "//")):
        return False, "请选择一个可读取的本地输入。"
    try:
        if path.is_file() and path.name in _PART_NAMES["matrix"]:
            path = path.parent
        if len(parts) == 3:
            if not path.is_dir():
                return False, "此运行需要原始 MEX 目录。"
            for row in parts:
                candidates = [path / name for name in _PART_NAMES[row["role"]] if (path / name).is_file()]
                if len(candidates) != 1 or candidates[0].name != row["name"]:
                    return False, "选择的 MEX 目录与运行时的输入文件清单不一致。"
                if candidates[0].stat().st_size != row["bytes"] or _file_hash(candidates[0]) != row["sha256"].lower():
                    return False, "选择的 MEX 目录中有文件的 SHA-256 与原始输入不一致。"
            return True, "原始 MEX 的三份文件均通过 SHA-256 核对。"
        expected = parts[0]["sha256"] if parts else audit.get("counts_sha256")
        if not _is_sha256(expected):
            return None, "历史记录缺少可核对的输入 SHA-256。"
        if not path.is_file() or path.suffix.lower() not in {".h5", ".h5ad"}:
            return False, "请选择此次运行的原始 H5 或 H5AD 文件。"
        if parts and path.suffix.lower() != Path(parts[0]["name"]).suffix.lower():
            return False, "所选文件扩展名对应的输入格式与原始运行不一致。"
        if _file_hash(path) != expected.lower():
            return False, "所选输入的 SHA-256 与原始运行不一致。"
        return True, "所选输入的 SHA-256 与原始运行一致。"
    except OSError:
        return False, "无法读取所选原始输入。"


def _pipeline_dir() -> Path:
    directory = Path(__file__).resolve().parent
    bundled = directory / "scrna_mvp"
    return bundled if (bundled / "multisample.py").is_file() else directory.parent / "scrna_mvp"


def _matches_manifest(source: Path | None, samples: dict, parts: list[dict]) -> tuple[bool | None, str]:
    if source is None:
        return None, "选择原始多样本表后可逐样本核对身份和计数文件。"
    path = Path(source).expanduser()
    if str(path).startswith(("\\\\", "//")) or path.suffix.lower() not in (".csv", ".tsv"):
        return False, "请选择此次运行的本地 CSV 或 TSV 样本表。"
    try:
        parser = runpy.run_path(str(_pipeline_dir() / "multisample.py"))["read_manifest"]
        sep = "\t" if path.suffix.lower() == ".tsv" else ","
        initial = path.stat()
        with path.open(encoding="utf-8-sig", newline="") as stream:
            for row in csv.DictReader(stream, delimiter=sep):
                if any((row.get(field) or "").strip().startswith(("\\\\", "//")) for field in ("path", "counts_path")):
                    return False, "样本表中的计数文件须位于本地。"
        rows = parser(path)
        if [row["sample_key"] for row in rows] != list(samples):
            return False, "样本表的文库身份或顺序与原始运行不一致。"
        for row in rows:
            key = row["sample_key"]
            if any(row[field] != samples[key][field] for field in _SAMPLE_FIELDS):
                return False, f"文库 {key} 的样本元数据与原始运行不一致。"
            source_path = Path(row["counts_path"])
            records = [part for part in parts if part["sample_key"] == key]
            if len(records) == 1 and (source_path.name != records[0]["name"] or source_path.stat().st_size != records[0]["bytes"]):
                return False, f"文库 {key} 的原始计数文件与基线不一致。"
            matched, _ = _matches_input(source_path, {}, records)
            if not matched:
                return False, f"文库 {key} 的原始计数文件与基线不一致。"
        last = path.stat()
        if (last.st_size, last.st_mtime_ns) != (initial.st_size, initial.st_mtime_ns):
            return False, "样本表在读取时改变，请重新试算。"
        return True, f"已核对 {len(rows)} 个文库的身份、顺序、元数据及计数文件 SHA-256。"
    except (OSError, ValueError, csv.Error):
        return False, "无法读取或核对该本地样本表及其计数文件。"


def _compatible_config(config: dict) -> bool:
    bundled = _pipeline_dir() / "config_pbmc.json"
    try:
        current, _ = _read_json(bundled)
    except (OSError, ValueError):
        return False
    historical = {**config}
    for settings in (current, historical):
        settings.setdefault("min_qc_retention_fraction", _DEFAULT_RETENTION)
        settings.pop("annotation_profile", None)
        for key in _FIELDS:
            settings.pop(key, None)
    return historical == current


def preview(result_dir: Path, proposed: dict, input_path: Path | None = None) -> dict:
    """Preview filter membership. This function never modifies the run directory."""
    result_dir = Path(result_dir)
    audit, audit_hash = _read_json(result_dir / "audit.json")
    if audit.get("status") not in ("PASS", "WARN", "BLOCK"):
        raise ValueError("原始审查记录的状态无效。")
    if audit.get("parent_population") or audit.get("annotation_mode") == "manual_review":
        raise ValueError("请从原始 RNA 运行启动质控试算。")
    for key in ("counts_sha256", "config_sha256", "sample_sheet_sha256"):
        if audit.get(key) is not None and not _is_sha256(audit[key]):
            raise ValueError("原始审查记录中存在无效的 SHA-256。")
    original, before, config_hash = _settings(result_dir, audit)
    profile = original.get("annotation_profile", "pbmc")
    if profile not in _ANNOTATION_PROFILES:
        raise ValueError("原始审查记录的注释模式不受支持。")
    after = validate_proposal({**before, **validate_proposal(proposed)})
    samples, parts = _archived_samples(audit) if audit.get("input_mode") == "multi_sample" else (None, _archived_parts(audit))
    counts, qc_hash = _scan(result_dir / "qc_cells.tsv", before, after, samples)
    if counts["n_cells_input"] <= 0:
        raise ValueError("该结果没有可用于预览的逐细胞质控记录。")
    _check_baseline(audit, counts, samples)
    input_match, match_detail = (_matches_manifest(input_path, samples, parts) if samples
                                 else _matches_input(input_path, audit, parts))
    before_retention = counts["before_kept"] / counts["n_cells_input"]
    after_retention = counts["after_kept"] / counts["n_cells_input"]
    neighbors = original.get("n_neighbors")
    warning_line = original.get("min_qc_retention_fraction", _DEFAULT_RETENTION)
    if type(neighbors) is not int or neighbors < 2 or not _finite_positive(warning_line, 1):
        raise ValueError("原始审查的近邻数或低保留率触发值无效。")
    minimum = max(neighbors + 1, 20)
    warnings = []
    if samples:
        no_mito = [row["sample_key"] for row in counts["sample_changes"] if not row["has_mitochondrial_metrics"]]
        low = [row["sample_key"] for row in counts["sample_changes"]
               if row["after_kept"] / row["n_cells_input"] < warning_line]
        if no_mito:
            warnings.append(f'文库 {"、".join(no_mito)} 缺少线粒体指标，调整此阈值不会改变其试算结果。')
        if low:
            warnings.append(f'文库 {"、".join(low)} 的预估保留率低于 {warning_line:.0%}。')
    elif not counts["has_mitochondrial_metrics"]:
        warnings.append("缺少线粒体基因指标。更改线粒体比例阈值不会影响本次预览。")
    if after_retention < warning_line:
        warnings.append(f"预览保留率低于 {warning_line:.0%} 的审查触发值。")
    status = "WARN" if warnings else "PASS"
    if counts["after_kept"] < minimum:
        warnings.append(f"预览保留细胞少于建立近邻图所需的 {minimum} 个。")
        status = "BLOCK"
    if samples:
        empty = [row["sample_key"] for row in counts["sample_changes"] if not row["after_kept"]]
        if empty:
            warnings.append(f'文库 {"、".join(empty)} 在试算中没有细胞通过质控。')
            status = "BLOCK"
    compatible = bool(samples) or _compatible_config(original)
    if not compatible:
        warnings.append("历史运行的其他参数与当前程序默认配置不一致，不能由界面直接重跑。")
    if "min_qc_retention_fraction" not in original:
        warnings.append("历史记录未写入低保留率触发值。预览使用当前默认的 50%。")
    result = {
        "status": status, **counts,
        "before_retention_pct": round(100 * before_retention, 2),
        "after_retention_pct": round(100 * after_retention, 2),
        "config_before": before, "config_after": after, "annotation_profile": profile,
        "warnings": warnings,
        "notes": [
            "按归档的逐细胞指标重新计算过滤。基因保留、聚类、注释和网络变化需通过重跑确认。",
            "最低基因数包含边界值。最高基因数和最高线粒体比例不包含边界值。",
        ],
        "input_match": input_match, "input_match_detail": match_detail, "rerun_config_compatible": compatible,
        "provenance": {
            "run_id": audit.get("run_id") if isinstance(audit.get("run_id"), str) else None,
            "audit_sha256": audit_hash, "qc_cells_sha256": qc_hash,
            "counts_sha256": audit.get("counts_sha256"), "input_files": parts,
            "config_sha256": audit.get("config_sha256"), "effective_config_sha256": config_hash,
        },
    }
    if samples:
        result["scope"] = _SCOPE_JOINT_QC
        result["execution_config"] = {**original, **after, "annotation_profile": profile}
        result["notes"].insert(0, "多样本数字为逐文库细胞质控的保留上限。联合基因过滤还可能剔除细胞，最终数量、聚类和注释以重跑为准。")
        result["provenance"]["sample_sheet_sha256"] = audit.get("sample_sheet_sha256")
    return result


def compare_trial(trial: dict, audit: dict) -> dict:
    """Compare totals at the same QC stage and report actual downstream joint counts."""
    joint = trial.get("scope") == _SCOPE_JOINT_QC
    actual = audit.get("n_cells_qc_pass" if joint else "n_cells_kept")
    result = {"status": "PASS" if actual == trial["after_kept"] else "WARN",
              "predicted_kept": trial["after_kept"], "actual_kept": actual,
              "annotation_profile": trial["annotation_profile"], "baseline_kept": trial["before_kept"],
              "config_before": trial["config_before"], "config_after": trial["config_after"],
              "provenance": trial["provenance"]}
    if joint:
        observed = {row["sample_key"]: row for row in audit.get("sample_qc", [])}
        comparison = []
        for predicted in trial["sample_changes"]:
            key = predicted["sample_key"]
            sample = observed.get(key, {})
            comparison.append({**{field: predicted[field] for field in _SAMPLE_FIELDS[:3]},
                               "baseline_kept": predicted["before_kept"], "predicted_kept": predicted["after_kept"],
                               "actual_kept": sample.get("n_cells_qc_pass"), "actual_joint_kept": sample.get("n_cells_kept"),
                               "baseline_joint_kept": predicted["before_joint_kept"]})
        inputs_match = audit.get("counts_sha256") == trial["provenance"].get("counts_sha256") and list(observed) == [
            row["sample_key"] for row in comparison
        ]
        effective = {**trial["execution_config"]}
        effective.setdefault("min_qc_retention_fraction", _DEFAULT_RETENTION)
        config_matches = audit.get("params") == effective
        if (not inputs_match or not config_matches
                or any(row["actual_kept"] != row["predicted_kept"] for row in comparison)):
            result["status"] = "WARN"
        result.update(scope=_SCOPE_JOINT_QC, baseline_joint_kept=trial["baseline_joint_kept"],
                      actual_joint_kept=audit.get("n_cells_kept"), sample_comparison=comparison,
                      input_identity_match=inputs_match, execution_config_match=config_matches,
                      note="按逐文库细胞质控计数核对预估。联合基因过滤后的实测细胞另列。")
    return result


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--result", required=True, type=Path)
    parser.add_argument("--qc-json", required=True)
    parser.add_argument("--input", type=Path)
    args = parser.parse_args()
    try:
        report = preview(args.result, json.loads(args.qc_json), args.input)
    except (OSError, ValueError, csv.Error) as exc:
        print(json.dumps({"status": "BLOCK", "error": str(exc)}, ensure_ascii=False))
        return 2
    print(json.dumps(report, ensure_ascii=False, allow_nan=False))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
