"""Local RNA intake, reviewable parameter plans, and a Cell Workbench adapter.

These functions perform deterministic checks and local analysis. A language model
can receive the aggregate review candidate, independent of the uploaded counts.
"""

from __future__ import annotations

import argparse
import csv
import gzip
import hashlib
import json
import math
import os
from pathlib import Path
import re
import shutil
import subprocess
import sys
from tempfile import TemporaryDirectory


_H5_SIGNATURE = b"\x89HDF\r\n\x1a\n"
_MEX = {"matrix": "matrix.mtx", "features": "features.tsv", "barcodes": "barcodes.tsv"}
_LIMIT_BYTES = {"h5": 280 * 1024**2, "matrix": 200 * 1024**2, "features": 25 * 1024**2, "barcodes": 15 * 1024**2}
_MAX_CELLS, _MAX_FEATURES, _MAX_NNZ = 40_000, 100_000, 36_000_000
_H5_MAX_TOTAL_FEATURES, _H5_MAX_TOTAL_VALUES, _H5_MAX_RNA_VALUES = 500_000, 90_000_000, 50_000_000
_MIB = 1024**2
_MAX_COUNT = 16_777_216
_MAX_LINE = 4096
_MEX_MAX_COORDINATE_BYTES = 144 * 1024**2
_REAL_COUNT = re.compile(rb"[+-]?(?:[0-9]+(?:\.[0-9]*)?|\.[0-9]+)(?:[Ee][+-]?[0-9]+)?\Z")
_GENOMES = {"grch38", "hg38", "grch37", "hg19", "human", "homo sapiens"}
_QC = {"min_genes": 200, "max_genes": 2500, "max_mt_pct": 5.0, "resolution": 0.55}
_FIXED = {"min_cells_per_gene": 3, "n_hvg": 1800, "n_pcs": 30, "n_neighbors": 15, "seed": 17}
_ARTIFACTS = {"report.html": "RNA analysis report", "audit.json": "Execution audit", "umap.png": "Cluster UMAP",
              "ranked_markers.tsv": "Ranked cluster markers", "clusters.tsv": "Cluster counts and provisional labels",
              "qc_cells.tsv": "Cell QC table, local access", "annotated.h5ad": "Analyzed AnnData, local access",
              "effective_config.json": "Effective runner settings", "harness_receipt.json": "Harness provenance receipt"}
_SOURCES = {
    "10X_H5": {"title": "Cell Ranger feature-barcode HDF5 matrices", "url": "https://www.10xgenomics.com/support/software/cell-ranger/7.2/analysis/outputs/cr-outputs-h5-matrices"},
    "10X_MEX": {"title": "Cell Ranger feature-barcode MEX matrices", "url": "https://www.10xgenomics.com/support/software/cell-ranger/8.0/analysis/cr-outputs-mex-matrices"},
    "SCANPY_PBMC3K": {"title": "Scanpy PBMC 3k preprocessing example", "url": "https://scanpy-tutorials.readthedocs.io/en/latest/pbmc3k.html"},
    "LUECKEN_2019": {"title": "Current best practices in single-cell RNA-seq analysis: a tutorial", "url": "https://doi.org/10.15252/msb.20188746", "pmid": "31217225"},
    "LEIDEN_2019": {"title": "From Louvain to Leiden: guaranteeing well-connected communities", "url": "https://doi.org/10.1038/s41598-019-41695-z"},
}


class MatrixLimitError(ValueError):
    def __init__(self, detail, observed, limits):
        super().__init__(detail)
        self.observed, self.limits = observed, limits


def _limits_error(error):
    return {"code": "H5_MATRIX_LIMIT", "observed": error.observed, "limits": error.limits} if isinstance(error, MatrixLimitError) else {}


def evidence_catalog():
    """Return pinned public citations and scoped claims, without online retrieval."""
    return {"schema_version": 1, "references": {key: dict(item) for key, item in _SOURCES.items()}, "rules": [
        {"id": "rna.input.format.v1", "references": ["10X_H5", "10X_MEX"],
         "scope": "One or more named RNA libraries, each as 10x H5 or three-file MEX."},
        {"id": "rna.qc.pbmc_start.v1", "references": ["SCANPY_PBMC3K", "LUECKEN_2019"],
         "scope": "PBMC tutorial starting points for this pilot. Review distributions and sample context before generalizing."},
        {"id": "rna.graph.leiden.v1", "references": ["LEIDEN_2019"],
         "scope": "Leiden graph communities are provisional groupings. Marker and independent evidence inform cell identity."},
    ]}


def _blocked(stage, detail, *, actual=False):
    return {"status": "BLOCK", "stage": stage, "actual_analysis": actual, "detail": detail}


def _fingerprint(value):
    encoded = json.dumps(value, sort_keys=True, ensure_ascii=False, allow_nan=False, separators=(",", ":"))
    return hashlib.sha256(encoded.encode("utf-8")).hexdigest()


def _sha(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def _paths(files, source_root=None):
    if not isinstance(files, dict) or set(files) not in ({"h5"}, set(_MEX)):
        raise ValueError("Provide one H5, or the three separate matrix, features, and barcodes files.")
    root = Path(source_root).resolve(strict=True) if source_root is not None else None
    seen, selected = set(), {}
    for role, item in files.items():
        path = Path(item)
        if path.is_symlink():
            raise ValueError("Symbolic links are excluded from accepted count uploads.")
        path = path.resolve(strict=True)
        if (root is not None and not path.is_relative_to(root)) or not path.is_file():
            raise ValueError("The upload is outside its configured storage or is not a regular file.")
        stat = path.stat()
        if not 0 < stat.st_size <= _LIMIT_BYTES[role]:
            raise ValueError(f"{role} 文件大小为 {stat.st_size / _MIB:,.1f} MiB。本地上限为 {_LIMIT_BYTES[role] / _MIB:,.0f} MiB，且文件不能为空。请使用过滤后的计数文件。")
        identity = (stat.st_dev, stat.st_ino) if stat.st_ino else path
        if identity in seen:
            raise ValueError("Use distinct physical files for the MEX roles.")
        seen.add(identity)
        selected[role] = path
    return selected


def _uses_gzip(path):
    with path.open("rb") as stream:
        return stream.read(2) == b"\x1f\x8b"


def _input_files(paths):
    return {role: {"sha256": _sha(path), "bytes": path.stat().st_size,
                   "encoding": "hdf5" if role == "h5" else ("gzip" if _uses_gzip(path) else "text")}
            for role, path in sorted(paths.items())}


def _dimensions(features, cells, entries):
    if not (1 <= features <= _MAX_FEATURES and 1 <= cells <= _MAX_CELLS and 1 <= entries <= _MAX_NNZ):
        raise ValueError("Count matrix dimensions or stored values exceed the pilot bounds or are empty.")
    return {"n_features": features, "n_cells": cells, "n_stored_values": entries}


def _mex_lines(path, byte_limit):
    opener = gzip.open if _uses_gzip(path) else Path.open
    with opener(path, "rb") as stream:
        total = 0
        while line := stream.readline(_MAX_LINE + 1):
            total += len(line)
            if len(line) > _MAX_LINE or total > byte_limit or b"\x00" in line:
                raise ValueError("MEX text exceeds the decompressed size or row-length bounds.")
            yield line.rstrip(b"\r\n")


def _matrix_shape(path):
    lines = iter(_mex_lines(path, 1000 * 1024**2))
    header = next(lines, b"").lower().split()
    if len(header) != 5 or header[:3] != [b"%%matrixmarket", b"matrix", b"coordinate"] or header[3] not in {b"integer", b"real"} or header[4] != b"general":
        raise ValueError("MEX requires a Matrix Market general sparse coordinate matrix.")
    shape = next((line for line in lines if line and not line.startswith(b"%")), b"").split()
    if len(shape) != 3 or any(not value.isdigit() or len(value) > 9 for value in shape):
        raise ValueError("MEX matrix shape is malformed.")
    features, cells, total = map(int, shape)
    summary = _dimensions(features, cells, total)
    size = (features * cells + 7) // 8
    if size > _MEX_MAX_COORDINATE_BYTES:
        raise ValueError("MEX dimensions exceed the bounded duplicate-coordinate check. Use a filtered H5 matrix for this pilot.")
    filled = bytearray(size)
    observed, is_real = 0, header[3] == b"real"
    positive = False
    for line in lines:
        if not line.strip():
            continue
        observed += 1
        values = line.split()
        if observed > total or len(values) != 3 or any(len(value) > 26 for value in values):
            raise ValueError("MEX sparse records disagree with the declared count or field widths.")
        if not values[0].isdigit() or not values[1].isdigit() or not (
            _REAL_COUNT.fullmatch(values[2]) if is_real else values[2].lstrip(b"+-").isdigit()
        ):
            raise ValueError("MEX sparse records contain nonnumeric values.")
        try:
            row, col = int(values[0]), int(values[1])
            count = float(values[2]) if is_real else int(values[2])
        except ValueError:
            raise ValueError("MEX sparse records contain nonnumeric values.") from None
        if not (1 <= row <= features and 1 <= col <= cells and 0 <= count <= _MAX_COUNT and
                (not is_real or count.is_integer())):
            raise ValueError("MEX indices or values violate the raw count bounds.")
        offset, bit = divmod((col - 1) * features + row - 1, 8)
        mask = 1 << bit
        if filled[offset] & mask:
            raise ValueError("MEX has duplicate feature-cell coordinates.")
        filled[offset] |= mask
        positive = positive or count > 0
    if observed != total:
        raise ValueError("MEX sparse record count differs from the declared shape.")
    if not positive:
        raise ValueError("The MEX matrix has only zero counts.")
    return summary


def _mex_labels(path, expected, *, features=False):
    identifiers, kinds = set(), set()
    mitochondrial, width = 0, None
    for index, line in enumerate(_mex_lines(path, 2 * _LIMIT_BYTES["features" if features else "barcodes"])):
        fields = line.decode("utf-8-sig" if not index else "utf-8").split("\t")
        if width is None:
            width = len(fields)
        if len(fields) != width or len(fields) not in ({1, 2, 3} if features else {1}) or not all(field.strip() for field in fields):
            raise ValueError("MEX feature or barcode rows have invalid fields.")
        key = fields[0]
        if key in identifiers or len(identifiers) >= expected:
            raise ValueError("MEX identifiers duplicate a value or disagree with matrix dimensions.")
        identifiers.add(key)
        if features:
            if len(fields) == 3:
                kinds.add(fields[2])
            mitochondrial += fields[min(1, len(fields) - 1)].upper().startswith("MT-")
    if len(identifiers) != expected or kinds - {"Gene Expression"}:
        raise ValueError("MEX sidecar lengths or feature types are incompatible with single-library RNA.")
    return mitochondrial, width == 3


def _inspect_mex(paths):
    summary = _matrix_shape(paths["matrix"])
    _mex_labels(paths["barcodes"], summary["n_cells"])
    mt, declared = _mex_labels(paths["features"], summary["n_features"], features=True)
    return {**summary, "mitochondrial_features": mt, "feature_type_declared": declared, "genome": None}


def _h5_strings(group, name, length, *, allow_empty=False):
    import h5py
    dataset = _h5_member(group, name, h5py.Dataset)
    encoding = h5py.check_string_dtype(dataset.dtype)
    if dataset.shape != (length,) or encoding is None or encoding.encoding not in {"utf-8", "ascii"}:
        raise ValueError("H5 标签需要长度与矩阵维度一致的文本向量。")
    if encoding.length is not None and encoding.length > 256:
        raise ValueError("H5 标签超过允许的字节长度。")
    decoded = []
    for start in range(0, length, 128 if encoding.length is None else 2048):
        stop = start + (128 if encoding.length is None else 2048)
        for raw in dataset[start:stop]:
            if len(raw) > 256:
                raise ValueError("H5 标签超过允许的字节长度。")
            item = raw.decode(encoding.encoding)
            if (not allow_empty and not item.strip()) or any(ord(char) < 32 for char in item):
                raise ValueError("H5 标签为空或含有无效字符。")
            decoded.append(item)
    return decoded


def _h5_member(parent, name, kind):
    import h5py
    if not isinstance(parent.get(name, getlink=True), h5py.HardLink):
        raise ValueError("H5 必须在本文件内部存储所需矩阵，且不能通过符号或外部链接引用。")
    value = parent[name]
    if not isinstance(value, kind):
        raise ValueError("H5 矩阵组件类型不符合 10x 格式。")
    if kind is h5py.Dataset:
        layout = value.id.get_create_plist()
        if value.ndim != 1 or value.is_virtual or value.external or (value.chunks and math.prod(value.chunks) * value.dtype.itemsize > 32 * _MIB):
            raise ValueError("H5 数据需要本地存储的一维向量，且块大小不能超出界限。")
        if any(layout.get_filter(index)[0] not in {1, 2, 3} for index in range(layout.get_nfilters())):
            raise ValueError("H5 使用了当前流程未支持的压缩过滤器。")
    return value


def _inspect_h5(path):
    import h5py
    import numpy as np

    def vector(group, name, length, kinds):
        dataset = _h5_member(group, name, h5py.Dataset)
        if dataset.shape != (length,) or dataset.dtype.kind not in kinds:
            raise ValueError("An H5 vector has an unexpected length or scalar type.")
        return dataset

    with path.open("rb") as stream:
        if stream.read(8) != _H5_SIGNATURE:
            raise ValueError("The H5 upload has no recognized HDF5 signature.")
    with h5py.File(path, "r") as h5:
        if set(h5) != {"matrix"}:
            raise ValueError("The H5 root contains groups outside the supported count-matrix schema.")
        matrix = _h5_member(h5, "matrix", h5py.Group)
        if set(matrix) != {"shape", "data", "indices", "indptr", "barcodes", "features"}:
            raise ValueError("Unexpected H5 matrix members are outside the supported schema.")
        features, cells = map(int, vector(matrix, "shape", 2, "iu")[:])
        data = _h5_member(matrix, "data", h5py.Dataset)
        if data.dtype.kind not in "iuf":
            raise ValueError("H5 matrix values require numeric raw counts.")
        entries = data.shape[0]
        if not (1 <= features <= _H5_MAX_TOTAL_FEATURES and 1 <= cells <= _MAX_CELLS and 1 <= entries <= _H5_MAX_TOTAL_VALUES):
            raise MatrixLimitError(f"H5 实测 {features:,} 项总特征、{cells:,} 个细胞、{entries:,} 条存储记录。"
                             f"要求维度与记录数为正，且分别不超过 {_H5_MAX_TOTAL_FEATURES:,}、{_MAX_CELLS:,}、{_H5_MAX_TOTAL_VALUES:,}。"
                             "可先导出 Gene Expression 的过滤后 H5，或按独立文库分别运行。",
                             {"n_features_total": features, "n_cells": cells, "n_stored_values_total": entries},
                             {"n_features_total": _H5_MAX_TOTAL_FEATURES, "n_cells": _MAX_CELLS, "n_stored_values_total": _H5_MAX_TOTAL_VALUES})
        labels = _h5_member(matrix, "features", h5py.Group)
        if set(labels) - {"id", "name", "feature_type", "genome", "_all_tag_keys"}:
            raise ValueError("H5 含有当前 RNA 流程未支持的特征字段。请导出标准 Gene Expression 文件。")
        if "_all_tag_keys" in labels:
            tags = _h5_member(labels, "_all_tag_keys", h5py.Dataset)
            if tags.shape[0] > 8 or set(_h5_strings(labels, "_all_tag_keys", tags.shape[0])) - {"genome"}:
                raise ValueError("H5 包含当前 RNA 流程未支持的特征元数据标签。")
        types = _h5_strings(labels, "feature_type", features)
        kind_set = set(types)
        keep = np.asarray([kind == "Gene Expression" for kind in types], dtype=bool)
        rna_features = int(keep.sum())
        if not rna_features or kind_set - {"Gene Expression", "Peaks"}:
            raise ValueError(f"H5 实测 {features:,} 项总特征，其中 {rna_features:,} 项为 Gene Expression。"
                             "当前支持 Gene Expression H5 或标准 Gene Expression + Peaks H5；其他特征请先分离。")
        if rna_features > _MAX_FEATURES:
            raise MatrixLimitError(f"H5 实测 {features:,} 项总特征，其中 {rna_features:,} 项为 Gene Expression。"
                                   f"RNA 特征上限为 {_MAX_FEATURES:,}。请核对基因参考，或导出适用的 RNA 计数矩阵。",
                                   {"n_features_total": features, "n_features": rna_features}, {"n_features": _MAX_FEATURES})
        indices = vector(matrix, "indices", data.shape[0], "iu")
        pointers = vector(matrix, "indptr", cells + 1, "iu")[:]
        if pointers[0] != 0 or pointers[-1] != data.shape[0] or np.any(pointers[1:] < pointers[:-1]):
            raise ValueError("H5 sparse column pointers are inconsistent.")
        if np.any(pointers[1:] - pointers[:-1] > features):
            raise ValueError("An H5 sparse column exceeds its feature count.")
        positive = False
        rna_entries = 0
        for start in range(0, data.shape[0], 250_000):
            stop = start + 250_000
            values, rows = data[start:stop], indices[start:stop]
            if (np.any(rows < 0) or np.any(rows >= features) or not np.isfinite(values).all()
                    or np.any(values < 0) or np.any(values > _MAX_COUNT)
                    or (values.dtype.kind == 'f' and np.any(values != np.floor(values)))):
                raise ValueError("H5 sparse indices or values violate the raw count bounds.")
            rna_positions = keep[rows]
            rna_entries += int(rna_positions.sum())
            positive = positive or bool(np.any(values[rna_positions] > 0))
        if not positive:
            raise ValueError("H5 的 Gene Expression 部分没有正计数。请重新导出有效的 RNA 计数文件。")
        if rna_entries > _H5_MAX_RNA_VALUES:
            raise MatrixLimitError(f"H5 实测 {entries:,} 条总记录，其中 {rna_entries:,} 条属于 RNA。RNA 上限为 {_H5_MAX_RNA_VALUES:,} 条。"
                                   "可按独立文库分别运行，或在较大资源环境中分析。",
                                   {"n_stored_values_total": entries, "n_stored_values": rna_entries},
                                   {"n_stored_values": _H5_MAX_RNA_VALUES})
        for start, stop in zip(pointers[:-1], pointers[1:]):
            column = indices[int(start):int(stop)]
            if np.any(column[1:] <= column[:-1]) and np.unique(column).size != column.size:
                raise ValueError("H5 has duplicate feature-cell coordinates.")
        identifiers = _h5_strings(labels, "id", features)
        names = _h5_strings(labels, "name", features)
        barcodes = _h5_strings(matrix, "barcodes", cells)
        if len(set(identifiers)) != features or len(set(barcodes)) != cells:
            raise ValueError("H5 feature IDs and barcodes must be unique.")
        genomes = {item.casefold() for item in _h5_strings(labels, "genome", features, allow_empty=True) if item} if "genome" in labels else set()
        if genomes - _GENOMES or len(genomes) > 1:
            raise ValueError("The H5 genome labels are outside this human single-reference pilot.")
    mt = sum(name.upper().startswith("MT-") for name, selected in zip(names, keep, strict=True) if selected)
    return {"n_features": rna_features, "n_cells": cells, "n_stored_values": rna_entries,
            "n_features_total": features, "n_stored_values_total": entries,
            "rna_projection": "gene_expression_only" if rna_features != features else "identity",
            "mitochondrial_features": mt, "feature_type_declared": True, "genome": next(iter(genomes), None)}


def _h5_summary(path, python):
    if python:
        try:
            executable = Path(python).resolve(strict=True)
            result = subprocess.run([str(executable), "-B", "-X", "utf8", str(Path(__file__).resolve()), "--inspect-h5", str(path)],
                                    env=_execution_env(), capture_output=True, encoding="utf-8", check=False, timeout=90)
            reply = json.loads(result.stdout)
        except (OSError, ValueError, subprocess.TimeoutExpired):
            raise ValueError("The configured local H5 inspection runtime did not produce a verification receipt.") from None
        if not isinstance(reply, dict):
            raise ValueError("The H5 inspection worker returned an invalid receipt.")
        if result.returncode or reply.get("status") != "PASS":
            detail = reply.get("detail") or "H5 结构预检失败。"
            if reply.get("code") == "H5_MATRIX_LIMIT":
                raise MatrixLimitError(detail, reply["observed"], reply["limits"])
            raise ValueError(detail)
        return reply["summary"]
    return _inspect_h5(path)


def _system_memory():
    if os.name == "nt":
        import ctypes

        class MemoryStatus(ctypes.Structure):
            _fields_ = [("length", ctypes.c_uint32), ("load", ctypes.c_uint32),
                        *[(key, ctypes.c_uint64) for key in ("total", "available", "page_total", "page_available",
                                                            "virtual_total", "virtual_available", "virtual_extended")]]

        status = MemoryStatus()
        status.length = ctypes.sizeof(status)
        if ctypes.windll.kernel32.GlobalMemoryStatusEx(ctypes.byref(status)):
            return status.total, status.available
    elif hasattr(os, "sysconf"):
        try:
            size = os.sysconf("SC_PAGE_SIZE")
            return size * os.sysconf("SC_PHYS_PAGES"), size * os.sysconf("SC_AVPHYS_PAGES")
        except (ValueError, OSError):
            pass
    return None, None


def _h5_resource_estimate(cells, entries, upload_bytes):
    return {"estimated_ram_mib": math.ceil((768 * _MIB + 48 * entries + 8 * cells * _FIXED["n_hvg"]) / _MIB),
            "estimated_workspace_mib": math.ceil((384 * _MIB + 2 * upload_bytes + 20 * entries) / _MIB)}


def _project_rna_h5(source, destination, expected_entries):
    """Create RNA-only compressed sparse columns from a validated, staged H5 copy."""
    import h5py
    import numpy as np

    if type(expected_entries) is not int or not 0 < expected_entries <= _H5_MAX_RNA_VALUES:
        raise ValueError("RNA 切片预期记录数无效。请重新核验矩阵。")
    with h5py.File(source, "r") as original, h5py.File(destination, "x") as target:
        matrix = original["matrix"]
        features, cells = (int(value) for value in matrix["shape"][:])
        labels = matrix["features"]
        keep = np.asarray([kind == "Gene Expression" for kind in _h5_strings(labels, "feature_type", features)], dtype=bool)
        n_rna = int(keep.sum())
        mapping = np.cumsum(keep, dtype=np.int32) - 1
        projected = target.create_group("matrix")
        projected.create_dataset("shape", data=np.asarray([n_rna, cells], dtype=np.int32))

        def fixed_strings(values):
            return np.asarray([value.encode("utf-8") for value in values], dtype="S")

        projected.create_dataset("barcodes", data=fixed_strings(_h5_strings(matrix, "barcodes", cells)))
        rna_labels = projected.create_group("features")
        for key in ("id", "name", "feature_type", "genome"):
            if key in labels:
                fields = _h5_strings(labels, key, features, allow_empty=key == "genome")
                rna_labels.create_dataset(key, data=fixed_strings(value for value, selected in zip(fields, keep, strict=True) if selected))
        if "genome" in rna_labels:
            rna_labels.create_dataset("_all_tag_keys", data=np.asarray([b"genome"]))
        raw_indices, raw_data = matrix["indices"], matrix["data"]
        chunk = (min(expected_entries, 65_536),)
        counts = projected.create_dataset("data", shape=(expected_entries,), dtype="i4", compression="gzip", compression_opts=1, chunks=chunk)
        rows = projected.create_dataset("indices", shape=(expected_entries,), dtype="i4", compression="gzip", compression_opts=1, chunks=chunk)
        pointers = matrix["indptr"][:]
        new_pointers = np.zeros(cells + 1, dtype=np.int64)
        position = 0
        for i, (start, end) in enumerate(zip(pointers[:-1], pointers[1:], strict=True), 1):
            span = slice(int(start), int(end))
            old_rows = raw_indices[span]
            selected = keep[old_rows]
            count = int(selected.sum())
            next_position = position + count
            if next_position > expected_entries:
                raise ValueError("实际 RNA 切片超出预检记录数。请重新核验。")
            if count:
                rows[position:next_position] = mapping[old_rows[selected]]
                counts[position:next_position] = raw_data[span][selected].astype(np.int32)
            new_pointers[i] = position = next_position
        if position != expected_entries:
            raise ValueError("实际 RNA 切片与预检记录数不一致。请重新核验。")
        projected.create_dataset("indptr", data=new_pointers)
    return {"n_features": n_rna, "n_cells": cells, "n_stored_values": position, "sha256": _sha(destination)}


def _stage_h5_projection(source, plan, python, stage):
    expected = plan["accepted_input"]
    if expected.get("rna_projection") != "gene_expression_only":
        return source, None
    destination = source.with_name("rna-counts.h5")
    command = [str(python), "-B", "-X", "utf8", str(Path(__file__).resolve()), "--project-rna-h5", str(source),
               "--project-to", str(destination), "--expected-values", str(expected["n_stored_values"])]
    completed = subprocess.run(command, env=_execution_env(stage), cwd=stage, capture_output=True,
                               encoding="utf-8", timeout=120, check=False)
    result = json.loads(completed.stdout)
    if completed.returncode or result.get("status") != "PASS":
        raise ValueError(result.get("detail") or "无法生成本地 RNA 切片。")
    receipt = result["summary"]
    if not all(expected[name] == receipt[name] for name in ("n_features", "n_cells", "n_stored_values")):
        raise ValueError("切片的 RNA 尺寸和计数与预检收据不一致。")
    return destination, receipt


def verify_rna(files, config=None):
    """Validate explicit files and return aggregate dimensions plus immutable file identities."""
    config = config or {}
    try:
        if not isinstance(config, dict):
            raise ValueError("The local inspection configuration must be an object.")
        if isinstance(files,list):
            from .rna_batch import verify
            return verify(files,config)
        paths = _paths(files, config.get("source_root"))
        before = {role: (path.stat().st_size, path.stat().st_mtime_ns) for role, path in paths.items()}
        identities = _input_files(paths)
        modern = "h5" in paths
        summary = _h5_summary(paths["h5"], config.get("python")) if modern else _inspect_mex(paths)
        if before != {role: (path.stat().st_size, path.stat().st_mtime_ns) for role, path in paths.items()}:
            raise ValueError("An upload changed during validation. Upload a stable copy.")
    except (OSError, EOFError, TypeError, ValueError, ImportError) as exc:
        detail = str(exc) if isinstance(exc, ValueError) and not isinstance(exc, UnicodeError) else "The upload or the local inspection runtime could not be read."
        return {**_blocked("input_validation", detail), **_limits_error(exc)}
    warnings = []
    if modern:
        estimate = _h5_resource_estimate(summary["n_cells"], summary["n_stored_values"], identities["h5"]["bytes"])
        total_ram, available_ram = _system_memory()
        if total_ram is not None:
            estimate["total_ram_mib"] = total_ram // _MIB
        if available_ram is not None:
            estimate["available_ram_mib"] = available_ram // _MIB
            if estimate["available_ram_mib"] < estimate["estimated_ram_mib"]:
                warnings.append(f"RNA 计算预估需要约 {estimate['estimated_ram_mib']:,} MiB 内存，本次核验时可用约 {estimate['available_ram_mib']:,} MiB。可先关闭占用资源的任务。")
        summary["resources"] = estimate
        if summary["rna_projection"] == "gene_expression_only":
            peaks = summary["n_features_total"] - summary["n_features"]
            warnings.append(f"检测到 RNA 和 ATAC Peaks。后续仅分析 {summary['n_features']:,} 项 RNA 特征，{peaks:,} 项 Peaks 留在原文件中。")
    if not summary["mitochondrial_features"]:
        warnings.append("No MT- gene symbols are present. The mitochondrial cutoff will be reported as unassessed.")
    if not summary["feature_type_declared"]:
        warnings.append("The legacy feature table lacks a feature-type column. RNA is the declared pilot context.")
    if summary["genome"] is None:
        warnings.append("The count container does not establish species or reference. This RNA pilot assumes a user-declared human sample.")
    return {"status": "WARN" if warnings else "PASS", "stage": "input_validation", "actual_analysis": False,
            "detail": "Validated the uploaded count container and its identities.", "format": "10x_h5" if modern else "10x_mex",
            "rules": ["rna.input.format.v1"], "files": identities, "input_sha256": _fingerprint(identities),
            "warnings": warnings, **summary}


def _settings(params):
    if params is None:
        params = {}
    if not isinstance(params, dict) or set(params) - {*_QC, "profile", "annotation_profile"}:
        raise ValueError("The selected parameter set contains unsupported keys.")
    profile = params.get("profile", params.get("annotation_profile", "exploratory"))
    if profile not in ("exploratory", "pbmc") or ("profile" in params and "annotation_profile" in params and params["annotation_profile"] != profile):
        raise ValueError("Select exploratory grouping or explicitly declare the PBMC annotation profile.")
    qc = {name: params.get(name, value) for name, value in _QC.items()}
    lo, hi = qc["min_genes"], qc["max_genes"]
    if type(lo) is not int or type(hi) is not int or not 0 < lo < hi <= _MAX_FEATURES:
        raise ValueError("Minimum and maximum detected genes need ordered positive integer values.")
    for field, maximum in (("max_mt_pct", 100), ("resolution", 10)):
        value = qc[field]
        if type(value) not in (int, float) or not math.isfinite(value) or not 0 < value <= maximum:
            raise ValueError(f"{field} is outside the supported numerical range.")
    return profile, qc


def plan_rna(input_receipt, params=None):
    """Generate a fingerprinted preview. It contains no computed QC, labels, or clusters."""
    try:
        if not isinstance(input_receipt, dict) or input_receipt.get("stage") != "input_validation" or input_receipt.get("status") not in ("PASS", "WARN"):
            raise ValueError("Finish a successful input validation before choosing analysis parameters.")
        if input_receipt["n_cells"] < 20:
            raise ValueError("At least 20 uploaded cells are needed for this local workflow.")
        profile, qc = _settings(params)
        if qc["min_genes"] > input_receipt["n_features"]:
            raise ValueError("The minimum detected-gene cutoff exceeds the matrix feature count.")
        inputs = {key: input_receipt[key] for key in ("format", "input_sha256", "n_cells", "n_features")}
        if inputs["format"]=="10x_joint":
            inputs.update({k:input_receipt[k] for k in ("n_samples","samples","n_stored_values")})
        if inputs["format"] == "10x_h5" and "rna_projection" in input_receipt:
            inputs.update({key: input_receipt[key] for key in ("rna_projection", "n_stored_values", "n_features_total", "n_stored_values_total")})
            inputs["original_sha256"] = input_receipt["files"]["h5"]["sha256"]
        conditions = {"accepted_input": inputs, "annotation_profile": profile, "qc": qc, "fixed": dict(_FIXED),
                      "rule_ids": ["rna.input.format.v1", "rna.qc.pbmc_start.v1", "rna.graph.leiden.v1"]}
        provenance = {key: ("explicit_selection" if params and key in params else "pilot_preset") for key in _QC}
        warnings = list(input_receipt.get("warnings", []))
        if profile == "exploratory":
            warnings.append("The starting QC values come from a PBMC pilot. Review dataset-specific distributions before interpreting them.")
    except (KeyError, TypeError, ValueError) as exc:
        return _blocked("parameter_plan", str(exc))
    return {"status": "WARN" if warnings else "PASS", "stage": "parameter_plan", "actual_analysis": False,
            "detail": "Preview of the chosen parameters. Actual QC and clustering start only during execution.",
            **conditions, "plan_sha256": _fingerprint(conditions), "parameter_origin": provenance, "warnings": warnings}


def _stage_inputs(paths, receipts, stage):
    data = stage / "input"
    data.mkdir()
    for role, source in paths.items():
        expected = receipts[role]
        filename = ("counts.h5" if role == "h5" else _MEX[role] + (".gz" if expected["encoding"] == "gzip" else ""))
        destination = data / filename
        shutil.copyfile(source, destination)
        if _sha(destination) != expected["sha256"] or destination.stat().st_size != expected["bytes"]:
            raise ValueError("An uploaded count file changed before the analysis started.")
    return data / "counts.h5" if "h5" in paths else data


def _execution_env(stage=None):
    # Avoid inheriting provider keys and Python startup hooks in the local RNA subprocess.
    required = {"PATH", "SYSTEMROOT", "WINDIR", "TEMP", "TMP", "HOME", "USERPROFILE", "LOCALAPPDATA", "APPDATA", "SYSTEMDRIVE"}
    keep = {name: value for name, value in os.environ.items() if name.upper() in required}
    environment = {**keep, "MPLBACKEND": "Agg", "OMP_NUM_THREADS": "2", "OPENBLAS_NUM_THREADS": "2", "MKL_NUM_THREADS": "2"}
    if stage is not None:
        environment["MPLCONFIGDIR"] = str(stage / "matplotlib")
    return environment


def _analysis_result(output, plan, runner_hash, projection=None):
    audit = json.loads((output / "audit.json").read_text(encoding="utf-8-sig"))
    args = audit.get("params", {})
    if audit.get("status") not in ("PASS", "WARN") or not all(args.get(key) == value for key, value in {**plan["qc"], **_FIXED}.items()):
        raise ValueError("The executed parameter configuration does not match the approved plan.")
    if args.get("annotation_profile") != plan["annotation_profile"] or audit.get("n_cells_input") != plan["accepted_input"]["n_cells"]:
        raise ValueError("The execution input dimensions or annotation profile differ from the approved plan.")
    if projection and (audit.get("n_genes_input") != projection["n_features"] or audit.get("counts_sha256") != projection["sha256"]):
        raise ValueError("RNA 切片的哈希或特征数与实际执行记录不一致。")
    kept, clusters = audit.get("n_cells_kept"), audit.get("n_clusters")
    if type(kept) is not int or not 0 < kept <= audit["n_cells_input"] or type(clusters) is not int or clusters < 1:
        raise ValueError("The execution audit has incomplete computed counts.")
    required = ("report.html", "audit.json", "umap.png", "annotated.h5ad", "clusters.tsv", "qc_cells.tsv")
    if not all((output / filename).is_file() and (output / filename).stat().st_size for filename in required):
        raise ValueError("The completed worker did not write all required evidence artifacts.")
    with (output / "clusters.tsv").open(encoding="utf-8-sig", newline="") as handle:
        rows = list(csv.DictReader(handle, delimiter="\t"))
    if len(rows) != clusters or len({row["cluster"] for row in rows}) != clusters or sum(int(row["n_cells"]) for row in rows) != kept:
        raise ValueError("Cluster membership totals do not agree with the audit.")
    review = {key: audit[key] for key in ("n_cells_input", "n_cells_kept", "n_genes_kept", "n_clusters", "n_unknown")}
    review["retention_fraction"] = round(kept / audit["n_cells_input"], 6)
    review["marker_labels"] = "provisional_pbmc_markers" if plan["annotation_profile"] == "pbmc" else "unresolved_exploratory"
    review["doublets"] = "not_measured_by_this_pilot"
    versions = audit.get("versions", {})
    result = {"status": audit["status"], "stage": "rna_execution", "actual_analysis": True,
            "detail": "The trusted local worker completed and the audit agrees with the approved plan.",
            "qc_review": review, "runtime": {"adapter": "cell_workbench_rna_cli", "runner_sha256": runner_hash,
                                            "versions": versions, "effective_params": {**plan["qc"], **_FIXED}},
            "limitations": ["QC cutoffs are starting values and require sample-specific review.",
                            "This single-library pilot does not quantify doublets, ambient RNA or between-donor stability.",
                            "Leiden clusters and provisional marker labels need independent biological review."],
            "plan_sha256": plan["plan_sha256"], "input_sha256": plan["accepted_input"]["input_sha256"],
            "reference_ids": ["SCANPY_PBMC3K", "LUECKEN_2019", "LEIDEN_2019"],
            "artifacts": {name: label for name, label in _ARTIFACTS.items() if (output / name).is_file() or name == "harness_receipt.json"}}
    if plan['accepted_input']['format']=='10x_joint':
        from .rna_batch import check_result
        check_result(output,plan['accepted_input'],audit,review)
        result['detail']=f"已完成 {review['n_samples']} 个样本联合聚类，保留 {kept:,} 个细胞，获得 {clusters} 个簇。"
        result['limitations'][1]='未校正批次效应。请结合样本构成复核各簇，独立检查双细胞和环境 RNA。'
        result['artifacts'].update({'sample_qc.tsv':'逐样本质控','feature_alignment.tsv':'共同基因核对','cells.tsv':'细胞及样本归属'})
    if projection:
        inputs = plan["accepted_input"]
        result["rna_projection"] = {"mode": "gene_expression_only", "original_sha256": inputs["original_sha256"],
                                    "n_features_total": inputs["n_features_total"], "n_stored_values_total": inputs["n_stored_values_total"],
                                    "n_peaks_excluded": inputs["n_features_total"] - projection["n_features"],
                                    "n_peak_values_excluded": inputs["n_stored_values_total"] - projection["n_stored_values"], **projection}
    return result


def run_rna(files, plan, out_dir, *, runner, python=None):
    """Execute an approved plan in a new local directory using the configured trusted runner."""
    attempted = False
    try:
        if not isinstance(plan, dict) or plan.get("status") not in ("PASS", "WARN") or plan.get("stage") != "parameter_plan":
            raise ValueError("A successful deterministic parameter plan is required.")
        conditions = {key: plan[key] for key in ("accepted_input", "annotation_profile", "qc", "fixed", "rule_ids")}
        if _fingerprint(conditions) != plan.get("plan_sha256") or plan["fixed"] != _FIXED:
            raise ValueError("The chosen plan fingerprint no longer matches its settings.")
        _settings({**plan["qc"], "profile": plan["annotation_profile"]})
        joint=isinstance(files,list)
        if joint != (plan["accepted_input"]["format"]=="10x_joint"):
            raise ValueError("输入格式和核验清单不符。")
        if joint:
            from .rna_batch import identify,stage_joint
            paths=files
            receipts=identify(files)
        else:
            paths = _paths(files)
            receipts = _input_files(paths)
        if _fingerprint(receipts) != plan["accepted_input"]["input_sha256"]:
            raise ValueError("The uploaded count files differ from the verified plan.")
        if runner is None:
            raise ValueError("Configure a local trusted Cell Workbench RNA runner before execution.")
        runner = Path(runner).resolve(strict=True)
        python = Path(python or sys.executable).resolve(strict=True)
        out = Path(out_dir).resolve()
        if not runner.is_file() or out.exists():
            raise ValueError("The runner must be a configured file and the analysis destination must be new.")
        out.parent.mkdir(parents=True, exist_ok=True)
        if joint or ("h5" in paths and "n_stored_values" in plan["accepted_input"]):
            estimate = _h5_resource_estimate(plan["accepted_input"]["n_cells"], plan["accepted_input"]["n_stored_values"], sum(f['bytes'] for rec in receipts for f in rec['files'].values()) if joint else receipts["h5"]["bytes"])
            free = shutil.disk_usage(out.parent).free // _MIB
            total, _ = _system_memory()
            if free < estimate["estimated_workspace_mib"]:
                raise ValueError(f"输出磁盘可用 {free:,} MiB，RNA 预计需要约 {estimate['estimated_workspace_mib']:,} MiB 工作空间。请释放空间再运行。")
            if total and total // _MIB < estimate["estimated_ram_mib"]:
                raise ValueError(f"系统总内存为 {total // _MIB:,} MiB，RNA 预计需要约 {estimate['estimated_ram_mib']:,} MiB。请调整输入规模。")
        with TemporaryDirectory(prefix="rna-stage-", dir=out.parent) as folder:
            stage = Path(folder)
            if joint:
                source=stage_joint(paths,receipts,plan["accepted_input"],stage,python,out.parent/"progress.json")
                projection=None
            else:
                source = _stage_inputs(paths, receipts, stage)
                source, projection = _stage_h5_projection(source, plan, python, stage)
            output = stage / "result"
            command = [str(python), "-B", "-X", "utf8", str(runner), "--input", str(source),
                       "--out", str(output), "--name=RNA pilot", "--annotation-profile", plan["annotation_profile"],
                       "--qc=" + json.dumps(plan["qc"], allow_nan=False, separators=(",", ":"))]
            runner_hash = _sha(runner)
            attempted = True
            completed = subprocess.run(command, env=_execution_env(stage), cwd=stage, stdout=subprocess.DEVNULL,
                                       stderr=subprocess.DEVNULL, timeout=3600 if joint else 600, check=False,
                                       creationflags=getattr(subprocess,"CREATE_NO_WINDOW",0))
            if completed.returncode:
                if joint:
                    audit_path=output/"audit.json"
                    if audit_path.is_file():
                        failed=json.loads(audit_path.read_text('utf8'))
                        msg=next((c['detail'] for c in reversed(failed.get('checks',[])) if c['status']=='BLOCK'),'')
                        if msg and not re.search(r'[a-zA-Z]:[\\/]|/Users/|/home/',msg):
                            raise ValueError('联合分析停止 · '+msg[:350])
                    raise ValueError('联合分析未完成。请检查可用内存、共同基因以及各样本的质控保留量。')
                raise ValueError("The local worker did not complete. Check the installed analysis runtime and chosen QC bounds.")
            receipt = _analysis_result(output, plan, runner_hash, projection)
            (output / "harness_receipt.json").write_text(json.dumps(receipt, ensure_ascii=False, indent=2, allow_nan=False), encoding="utf-8")
            output.rename(out)
        return receipt
    except (KeyError, TypeError, OSError, ValueError, subprocess.TimeoutExpired) as exc:
        detail = str(exc) if isinstance(exc, ValueError) else "The local worker or result directory did not provide a complete execution receipt."
        return {**_blocked("rna_execution", detail), "execution_attempted": attempted}


def _main():
    parser = argparse.ArgumentParser(description=__doc__)
    modes = parser.add_mutually_exclusive_group(required=True)
    modes.add_argument("--inspect-h5", type=Path)
    modes.add_argument("--project-rna-h5", type=Path)
    parser.add_argument("--project-to", type=Path)
    parser.add_argument("--expected-values", type=int)
    args = parser.parse_args()
    try:
        summary = (_inspect_h5(args.inspect_h5) if args.inspect_h5 else
                   _project_rna_h5(args.project_rna_h5, args.project_to, args.expected_values))
        result = {"status": "PASS", "summary": summary}
        code = 0
    except (ImportError, OSError, ValueError) as exc:
        detail = str(exc) if isinstance(exc, ValueError) and not isinstance(exc, UnicodeError) else "The trusted H5 runtime could not read this container."
        result, code = {"status": "BLOCK", "detail": detail, **_limits_error(exc)}, 2
    print(json.dumps(result, ensure_ascii=False))
    return code


if __name__ == "__main__":
    raise SystemExit(_main())
