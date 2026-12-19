"""Content-based recipe fingerprints and local archive relationship metadata."""

import argparse
import csv
import hashlib
import json
import re
import sys
from importlib.metadata import PackageNotFoundError, version
from pathlib import Path

import runner


_DIGEST = re.compile(r"[0-9a-f]{64}")
_FIELDS = ("dataset_id", "sample_id", "donor_id", "condition", "batch", "species", "reference", "source")
_MEX = {
    "matrix": ("matrix.mtx", "matrix.mtx.gz"),
    "barcodes": ("barcodes.tsv", "barcodes.tsv.gz"),
    "features": ("features.tsv", "features.tsv.gz", "genes.tsv", "genes.tsv.gz"),
}


def read_json(path):
    path = Path(path)
    if path.stat().st_size > 64 * 1024 * 1024:
        raise ValueError("归档记录超过读取上限。")
    data = json.loads(path.read_text(encoding="utf-8-sig"))
    if not isinstance(data, dict):
        raise ValueError("归档需要 JSON 对象。")
    return data


def sha256(path):
    with Path(path).open("rb") as handle:
        return hashlib.file_digest(handle, "sha256").hexdigest()


def _hash_document(record):
    return hashlib.sha256(json.dumps(record, sort_keys=True, ensure_ascii=False, allow_nan=False,
                                    separators=(",", ":")).encode("utf-8")).hexdigest()


def archive_parent(audit):
    manual = audit.get("manual_annotation")
    if audit.get("annotation_mode") == "manual_review" and isinstance(manual, dict):
        return "annotation", manual.get("source_run_id"), manual.get("source_sha256")
    subset = audit.get("parent_population")
    if isinstance(subset, dict):
        files = subset.get("files")
        info = files.get("annotated.h5ad") if isinstance(files, dict) else None
        return "subcluster", subset.get("run_id"), info.get("sha256") if isinstance(info, dict) else None
    return "rna", None, None


def _physical(source):
    if source.is_file():
        return [["counts", sha256(source)]]
    files = []
    for role, names in _MEX.items():
        matches = [source / name for name in names if (source / name).is_file()]
        if len(matches) != 1:
            raise ValueError(f"MEX 的 {role} 需要恰好一个输入文件。")
        files.append([role, sha256(matches[0])])
    return files


def _input_format(source):
    if source.is_dir():
        return "10x MEX"
    return "H5AD" if source.suffix.lower() == ".h5ad" else "10x H5"


def _normalized_input_files(records):
    result = []
    for item in records:
        digest = item.get("sha256")
        role = item.get("role")
        if not isinstance(digest, str) or not _DIGEST.fullmatch(digest) or not isinstance(role, str):
            raise ValueError("缺少可比较的原始输入校验值。")
        result.append([role if len(records) > 1 and role in _MEX else "counts", digest])
    if not result:
        raise ValueError("缺少物理输入记录。")
    return result


def _config(data):
    data = dict(data)
    data.setdefault("min_qc_retention_fraction", 0.5)
    data.setdefault("annotation_profile", "pbmc")
    for name in ("max_mt_pct", "resolution"):
        data[name] = float(data[name])
    return data


def _metadata(row):
    return {name: str(row.get(name) or ("default" if name == "dataset_id" else "")) for name in _FIELDS}


def rna_recipe(source, qc=None, profile="pbmc", *, grn=False, references=None, human_grch38=False,
               trial_baseline=None, effective_config=None):
    """Hash actual input bytes, effective configuration, software, and optional references."""
    source = runner.validate_input(Path(source))
    profile = runner._validate_annotation_profile(profile)
    config = read_json(runner._pipeline_root() / "config_pbmc.json")
    if effective_config is not None:
        if not isinstance(effective_config, dict) or effective_config.get("annotation_profile", profile) != profile:
            raise ValueError("试算的有效配置与所选注释方式不一致。")
        config.update(effective_config)
    config.update(runner._validate_qc(qc))
    config["annotation_profile"] = profile
    mode = "manifest" if runner.is_manifest(source) else "direct"
    if mode == "manifest":
        inputs = []
        for row in runner.manifest_rows(source):
            path = Path(row["counts_path"])
            inputs.append([_metadata(row), _input_format(path), _physical(path)])
    else:
        inputs = [_input_format(source), _physical(source)]
    ref_parts = runner._check_grn(references) if grn else ()
    ref_files = sorted(sha256(path) for path in ref_parts)
    observed = _hash_document({"config": _config(config), "input": inputs, "refs": ref_files, "mode": mode})
    pipeline = runner._pipeline_root()
    code = [sha256(pipeline / name) for name in ("run.py", "multisample.py", "config_pbmc.json")]
    code.append(sha256(Path(runner.__file__)))
    packages = ["scanpy", "anndata", "numpy", "scipy", "scikit-learn", "igraph", "leidenalg", "numba", "h5py", "pandas"]
    if grn:
        code.append(sha256(pipeline / "grn_backend.py"))
        packages.extend(("pyscenic", "arboreto", "ctxcore", "pyarrow"))
    versions = {}
    for package in packages:
        try:
            versions[package] = version(package)
        except PackageNotFoundError:
            versions[package] = "absent"
    prior = None
    if trial_baseline is not None:
        baseline = Path(trial_baseline)
        prior = [sha256(baseline / name) for name in ("audit.json", "qc_cells.tsv")]
    execution = _hash_document({"code": code, "python": list(sys.version_info[:3]), "packages": versions, "trial": prior,
                                "human_grch38": bool(human_grch38 or runner.is_demo(source))})
    return f"r1:{mode}:{observed}:{execution}"


def archive_matches_recipe(result, recipe_key):
    """Check archived inputs and parameters before trusting the pre-run fingerprint."""
    try:
        schema, mode, claimed, execution = recipe_key.split(":")
        if schema != "r1" or not _DIGEST.fullmatch(execution):
            return False
        result = Path(result)
        audit = read_json(result / "audit.json")
        if audit.get("status") not in {"PASS", "WARN"}:
            return False
        records = audit.get("input_files") or []
        if mode == "manifest":
            with (result / "samples.csv").open(encoding="utf-8-sig", newline="") as source:
                rows = list(csv.DictReader(source))
            if not rows:
                return False
            inputs = []
            by_sample = {}
            formats = {}
            if len(rows) > 1:
                for item in records:
                    key = (item["dataset_id"], item["sample_id"])
                    by_sample.setdefault(key, []).append(item)
                for item in audit["sample_qc"]:
                    formats[(item["dataset_id"], item["sample_id"])] = item["input_format"]
            for row in rows:
                metadata = _metadata(row)
                if len(rows) == 1:
                    sample_records, fmt = records, audit["input_format"]
                else:
                    key = (metadata["dataset_id"], metadata["sample_id"])
                    sample_records, fmt = by_sample[key], formats[key]
                inputs.append([metadata, fmt, _normalized_input_files(sample_records)])
        elif mode == "direct":
            inputs = [audit["input_format"], _normalized_input_files(records)]
        else:
            return False
        grn_path = result / "grn/grn_metrics.json"
        refs = []
        if grn_path.is_file():
            metrics = read_json(grn_path)
            refs = sorted(item["sha256"] for item in metrics["inputs"].values())
        observed = _hash_document({"config": _config(audit["params"]), "input": inputs, "refs": refs, "mode": mode})
        return observed == claimed
    except (OSError, ValueError, AttributeError, KeyError, TypeError):
        return False


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input", type=Path, required=True)
    parser.add_argument("--profile", "--annotation-profile", choices=("pbmc", "exploratory"), default="pbmc")
    parser.add_argument("--qc-json", "--qc", default="{}")
    parser.add_argument("--grn", action="store_true")
    parser.add_argument("--references", type=Path)
    parser.add_argument("--human-grch38", action="store_true")
    parser.add_argument("--trial-baseline", type=Path)
    parser.add_argument("--effective-config-json")
    args = parser.parse_args()
    try:
        key = rna_recipe(args.input, json.loads(args.qc_json), args.profile, grn=args.grn,
                         references=args.references, human_grch38=args.human_grch38,
                         trial_baseline=args.trial_baseline,
                         effective_config=json.loads(args.effective_config_json) if args.effective_config_json else None)
    except (OSError, ValueError, ImportError) as error:
        print(json.dumps({"status": "BLOCK", "detail": str(error)}, ensure_ascii=False))
        return 2
    print(json.dumps({"status": "PASS", "recipe_key": key}, ensure_ascii=False))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
