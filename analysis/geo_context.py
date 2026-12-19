"""Read public NCBI GEO metadata and suggest exact local CellMarker choices."""

from __future__ import annotations

import argparse
from datetime import datetime, timedelta, timezone
import json
import os
from pathlib import Path
import re
import sqlite3
from time import monotonic
from urllib.error import URLError
from urllib.parse import urlencode, urlsplit
from urllib.request import HTTPRedirectHandler, Request, build_opener
from uuid import uuid4


_GEO = "https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi"
_SERIES = re.compile(r"GSE[1-9][0-9]{0,11}")
_SAMPLE = re.compile(r"GSM[1-9][0-9]{0,11}")
_PROJECT = re.compile(r"[a-zA-Z0-9][a-zA-Z0-9_-]{0,79}")
_PMID = re.compile(r"[1-9][0-9]{0,10}")
_TIMEOUT = 12
_SERIES_BYTES = 1024 * 1024
_SAMPLE_BYTES = 4 * 1024 * 1024
_MAX_SAMPLES = 400
_SCHEMA = 2
_CATEGORIES = ("organism", "tissue", "disease", "assay", "condition", "genotype", "pmids")
_TISSUE = {"tissue", "tissue type", "organ", "anatomical site", "tissue of origin", "source tissue"}
_DISEASE = {"disease", "disease state", "disease status", "disease type", "diagnosis",
            "clinical diagnosis", "disease condition", "cancer type", "pathology"}
_ASSAY = {"assay", "assay type", "modality", "sequencing assay", "library strategy"}
_OTHER = {"phenotype", "histology", "sample type", "sample group", "group", "cell type",
          "tumor stage", "normal tumor", "tumor normal"}
_TISSUE_ALIASES = {
    "pancreatic tissue": "Pancreas", "pancreas tissue": "Pancreas", "human pancreas": "Pancreas",
    "peripheral blood mononuclear cells": "Peripheral blood", "peripheral blood mononuclear cell": "Peripheral blood",
    "pbmc": "Peripheral blood", "pbmcs": "Peripheral blood", "human peripheral blood": "Peripheral blood",
    "lung tissue": "Lung", "human lung": "Lung", "colon tissue": "Colon", "human colon": "Colon",
    "colorectal": "Colorectum", "colorectal tissue": "Colorectum",
}
_DISEASE_ALIASES = {"pdac": "Pancreatic ductal adenocarcinoma"}
_HUMAN = {"homo sapiens", "human", "homo sapiens (human)"}
_MISSING = {"", "unknown", "not provided", "not applicable", "not available", "n/a", "na", "not specified", "unspecified"}


def normalize_accession(value: str) -> str:
    """Accept an accession alone, with surrounding whitespace and case normalized."""
    accession = value.strip().upper() if isinstance(value, str) else ""
    if not _SERIES.fullmatch(accession):
        raise ValueError("请输入单个 GEO 系列编号，例如 GSE292095。")
    return accession


def _accession_url(accession):
    return f"{_GEO}?acc={accession}"


def _text_key(text):
    return " ".join(text.casefold().split())


class _OfficialRedirect(HTTPRedirectHandler):
    def redirect_request(self, req, fp, code, msg, headers, newurl):
        url = urlsplit(newurl)
        if (url.scheme, url.netloc, url.path) != ("https", "www.ncbi.nlm.nih.gov", "/geo/query/acc.cgi"):
            raise URLError("GEO returned an unexpected redirect")
        return super().redirect_request(req, fp, code, msg, headers, newurl)


def _fetch(accession, target, limit):
    query = urlencode({"acc": accession, "targ": target, "view": "brief", "form": "text"})
    request = Request(f"{_GEO}?{query}", headers={"User-Agent": "CellWorkbench/1.0 GEO-metadata",
                                                  "Accept": "geo/text, text/plain"})
    data = bytearray()
    deadline = monotonic() + _TIMEOUT
    with build_opener(_OfficialRedirect()).open(request, timeout=_TIMEOUT) as response:
        while len(data) <= limit:
            if monotonic() > deadline:
                raise TimeoutError("GEO metadata request reached its time limit")
            chunk = response.read1(min(65536, limit + 1 - len(data)))
            if not chunk:
                break
            data.extend(chunk)
    truncated = len(data) > limit
    if truncated:
        data = data[:limit].rsplit(b"\n", 1)[0]
    return data.decode("utf-8-sig", errors="replace"), truncated


def _blocks(text, entity):
    """Yield exact key/value pairs in each public SOFT record."""
    current = None
    fields = []
    for line in text.splitlines():
        if line.startswith("^"):
            if current is not None:
                yield current, fields
            key, sep, value = line.partition(" = ")
            current = value.strip() if sep and key == f"^{entity}" else None
            fields = []
        elif current is not None and line.startswith("!"):
            key, sep, value = line.partition(" = ")
            if sep:
                fields.append((key.removeprefix("!"), value.strip()))
    if current is not None:
        yield current, fields


def _unique(values):
    result = {}
    for value in values:
        result.setdefault(_text_key(value), value)
    return list(result.values())


def _evidence(accession, field, raw, value, category, index, *, limit=1000):
    return {
        "id": f"{accession}.{index}", "accession": accession, "field": field,
        "raw": raw[:limit], "value": value[:limit], "category": category,
        "truncated": len(raw) > limit or len(value) > limit, "url": _accession_url(accession),
    }


def _series_record(accession, fields):
    bag = {}
    for field, raw in fields:
        bag.setdefault(field, []).append(raw)
    if bag.get("Series_geo_accession") != [accession]:
        raise ValueError("返回内容未核对为指定的公开 GEO 系列。")
    evidence = []
    categories = {"Series_title": "title", "Series_summary": "summary", "Series_overall_design": "design",
                  "Series_type": "assay", "Series_pubmed_id": "pmids", "Series_sample_organism": "organism",
                  "Series_organism": "organism"}
    for field, raw in fields:
        category = categories.get(field)
        if category and raw and (category != "pmids" or _PMID.fullmatch(raw)):
            evidence.append(_evidence(accession, field, raw, raw, category, len(evidence) + 1, limit=3200))
    pmids = _unique(item["value"] for item in evidence if item["category"] == "pmids")
    sample_ids = sorted({item for item in bag.get("Series_sample_id", []) if _SAMPLE.fullmatch(item)},
                        key=lambda value: int(value[3:]))
    result = {
        "title": next((row["value"] for row in evidence if row["category"] == "title"), ""),
        "summary": "\n".join(item["value"] for item in evidence if item["category"] == "summary")[:4800],
        "design": "\n".join(item["value"] for item in evidence if item["category"] == "design")[:4800],
        "series_assays": _unique(item["value"] for item in evidence if item["category"] == "assay"),
        "series_organisms": _unique(item["value"] for item in evidence if item["category"] == "organism"),
        "pmids": pmids, "papers": [{"pmid": pmid, "url": f"https://pubmed.ncbi.nlm.nih.gov/{pmid}/"} for pmid in pmids],
        "series_evidence": evidence,
    }
    return result, sample_ids


def _sample_record(accession, fields):
    result = {"accession": accession, "url": _accession_url(accession), "title": "", "source_name": [],
              **{field: [] for field in _CATEGORIES}, "evidence": []}
    for field, raw in fields:
        if not raw:
            continue
        value = raw
        category = None
        if field == "Sample_title":
            result["title"] = raw[:300]
            continue
        if re.fullmatch(r"Sample_organism_ch[0-9]+", field):
            category = "organism"
        elif re.fullmatch(r"Sample_source_name_ch[0-9]+", field):
            category = "source_name"
        elif field in {"Sample_library_strategy", "Sample_assay_type"}:
            category = "assay"
        elif field == "Sample_pubmed_id" and _PMID.fullmatch(raw):
            category = "pmids"
        elif re.fullmatch(r"Sample_characteristics_ch[0-9]+", field):
            label, sep, value = raw.partition(":")
            if not sep:
                continue
            label = _text_key(label).replace("_", " ")
            value = value.strip()
            if label in _TISSUE:
                category = "tissue"
            elif label in _DISEASE:
                category = "disease"
            elif label in _ASSAY:
                category = "assay"
            elif label in {"condition", "genotype"}:
                category = label
            elif label in _OTHER:
                category = "other_context"
        if category:
            result["evidence"].append(_evidence(accession, field, raw, value, category, len(result["evidence"]) + 1))
            if category != "other_context" and _text_key(value) not in _MISSING:
                result[category].append(value[:1000])
    for category in (*_CATEGORIES, "source_name"):
        result[category] = _unique(result[category])
    return result


def _aggregate(samples):
    fields = {}
    for field in _CATEGORIES:
        present = [sample for sample in samples if sample[field]]
        values = _unique(value for sample in present for value in sample[field])
        state = "missing" if not values else "mixed" if len(values) > 1 else "partial" if len(present) < len(samples) else "single"
        fields[field] = {"state": state, "values": values, "reported_samples": len(present),
                         "unreported_samples": len(samples) - len(present)}
    return fields


def parse_geo_metadata(accession, series_text, sample_text, *, series_truncated=False, sample_truncated=False,
                       sample_error=False):
    """Parse the separate self and gsm metadata responses without interpreting prose."""
    accession = normalize_accession(accession)
    series_fields = [fields for key, fields in _blocks(series_text, "SERIES") if key == accession]
    if len(series_fields) != 1:
        raise ValueError("GEO 未返回指定的公开 GSE 记录。")
    series, declared = _series_record(accession, series_fields[0])
    sample_blocks = list(_blocks(sample_text, "SAMPLE"))
    if sample_truncated:
        sample_blocks = sample_blocks[:-1]
    declared_set = set(declared)
    samples = {}
    for sample_id, fields in sample_blocks:
        if sample_id not in declared_set or sample_id in samples:
            continue
        if not any(name == "Sample_geo_accession" and value == sample_id for name, value in fields):
            continue
        if len(samples) >= _MAX_SAMPLES:
            break
        samples[sample_id] = _sample_record(sample_id, fields)
    records = [samples[key] for key in declared if key in samples]
    complete = bool(declared and len(records) == len(declared) and not series_truncated and not sample_truncated)
    notes = []
    if sample_error:
        notes.append("暂未取得 GSM 级背景。系列文字仅供查阅。")
    elif not complete:
        notes.append("GSM 元数据覆盖不完整。以已读样本为限核对，补查缺失样本。")
    if series_truncated or sample_truncated or len(declared) > _MAX_SAMPLES:
        notes.append("达到查询的元数据读取上限。")
    return {
        "schema_version": _SCHEMA, "accession": accession, "source_url": _accession_url(accession), **series,
        "sample_count": len(declared), "samples": records, "fields": _aggregate(records),
        "coverage": {"complete": complete, "listed_samples": len(declared), "read_samples": len(records),
                     "series_truncated": series_truncated, "sample_truncated": sample_truncated or len(declared) > _MAX_SAMPLES},
        "notes": notes,
    }


def _valid_record(record):
    if not isinstance(record, dict) or record.get("schema_version") != _SCHEMA:
        return False
    accession = normalize_accession(record.get("accession"))
    if (record.get("source_url") != _accession_url(accession)
            or not isinstance(record.get("samples"), list) or not isinstance(record.get("coverage"), dict)):
        return False
    for item in record["samples"]:
        if not isinstance(item, dict) or not _SAMPLE.fullmatch(str(item.get("accession") or "")):
            return False
        for field in _CATEGORIES:
            if not isinstance(item.get(field), list) or not all(isinstance(value, str) for value in item[field]):
                return False
    return True


def _read_record(path):
    if not path.is_file():
        return None
    try:
        if path.stat().st_size > 16 * 1024 * 1024:
            return None
        record = json.loads(path.read_text(encoding="utf-8"))
        if _valid_record(record):
            return record
    except (ValueError, OSError):
        pass
    return None


def _write_record(path, record):
    path.parent.mkdir(parents=True, exist_ok=True)
    scratch = path.with_name(f".{path.name}.{uuid4().hex}.tmp")
    try:
        scratch.write_text(json.dumps(record, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")
        os.replace(scratch, path)
    finally:
        scratch.unlink(missing_ok=True)
    return path


def _age(context):
    try:
        return datetime.now(timezone.utc) - datetime.fromisoformat(context["fetched_at"])
    except (KeyError, ValueError, TypeError):
        return timedelta(days=999)


def _project_path(root, project_id):
    if not isinstance(project_id, str) or not _PROJECT.fullmatch(project_id):
        raise ValueError("项目编号无效。")
    return Path(root) / "geo_context" / "projects" / f"{project_id}.json"


def load_project_context(root, project_id):
    """Return a linked public snapshot without making a network request."""
    return _read_record(_project_path(root, project_id))


def save_project_context(root, project_id, context):
    """Persist the user-requested GEO snapshot on this local project."""
    if not _valid_record(context):
        raise ValueError("请选择有效的 GEO 背景记录。")
    return _write_record(_project_path(root, project_id), context)


def fetch_geo(accession, *, cache_root=None, refresh=False):
    accession = normalize_accession(accession)
    path = Path(cache_root) / "geo_context" / "cache" / f"{accession}.json" if cache_root is not None else None
    cached = _read_record(path) if path is not None else None
    if cached and cached.get("accession") != accession:
        cached = None
    complete_cache = bool(cached and cached["coverage"].get("complete"))
    ttl = timedelta(days=7) if complete_cache else timedelta(hours=3)
    if cached and not refresh and timedelta(0) <= _age(cached) < ttl:
        return {**cached, "retrieval": "cache"}
    try:
        series_text, series_truncated = _fetch(accession, "self", _SERIES_BYTES)
        # Verify the requested accession before requesting the associated samples.
        confirmed = parse_geo_metadata(accession, series_text, "", series_truncated=series_truncated)
        samples_text, samples_truncated, sample_error = "", False, False
        if confirmed["sample_count"]:
            try:
                samples_text, samples_truncated = _fetch(accession, "gsm", _SAMPLE_BYTES)
            except OSError:
                sample_error = True
        context = parse_geo_metadata(accession, series_text, samples_text, series_truncated=series_truncated,
                                     sample_truncated=samples_truncated, sample_error=sample_error)
    except (OSError, ValueError) as exc:
        if cached:
            return {**cached, "retrieval": "stale_cache",
                    "notes": ["本次联网未能更新，以下是此前核对到的 GEO 元数据。", *cached.get("notes", [])]}
        if isinstance(exc, ValueError):
            raise
        raise ValueError("暂时无法从 NCBI GEO 读取公开系列。请检查网络或稍后重试。") from exc
    if sample_error and complete_cache:
        return {**cached, "retrieval": "stale_cache",
                "notes": ["本次未能更新 GSM 元数据，保留已完整核对的此前快照。", *cached.get("notes", [])]}
    context.update(fetched_at=datetime.now(timezone.utc).isoformat(), retrieval="live")
    if path is not None:
        _write_record(path, context)
    return context


def _matches(values, labels, aliases):
    by_key = {}
    for label in labels:
        by_key.setdefault(_text_key(label), []).append(label)
    matches = {}
    for value in values:
        key = _text_key(value)
        choices = by_key.get(key) or by_key.get(_text_key(aliases.get(key, ""))) or ()
        matches[value] = list(choices)
    return matches


def _series_disease_mentions(context, reference_diseases):
    evidence = [item for item in context.get("series_evidence", [])
                if item["category"] in {"title", "summary", "design"}]
    result = []
    for disease in reference_diseases:
        # Phrase matches are a guide to the submitted study text, never diagnoses of its samples.
        if len(disease.split()) < 2:
            continue
        pattern = re.compile(r"(?<!\w)" + re.escape(_text_key(disease)) + r"(?!\w)")
        ids = [item["id"] for item in evidence if pattern.search(_text_key(item["value"]))]
        if ids:
            result.append({"disease": disease, "evidence_ids": ids, "scope": "series_text",
                           "requires_confirmation": True})
    return result


def suggest_cellmarker(context, index, *, sample_accessions=None):
    """Map submitted fields to actual human reference selections, retaining ambiguity."""
    from cellmarker_reference import disease_choices, tissue_choices

    samples = context["samples"]
    complete = bool(context["coverage"]["complete"])
    scope = "gse"
    if sample_accessions is not None:
        requested = list(sample_accessions)
        if not requested or any(not isinstance(item, str) or not _SAMPLE.fullmatch(item) for item in requested):
            raise ValueError("请选择一个或多个有效 GSM 编号。")
        asked = set(requested)
        samples = [sample for sample in samples if sample["accession"] in asked]
        complete = {sample["accession"] for sample in samples} == asked
        scope = "gsm"
    notes = ["只使用 GEO 样本明确提交的字段。将选项用于本地数据前，请确认其样本范围一致。"]
    options = []
    human = [sample for sample in samples if sample["organism"] and
             all(_text_key(item) in _HUMAN for item in sample["organism"])]
    fields = _aggregate(samples)
    try:
        known_tissues = tissue_choices(index) if index is not None else ()
    except (OSError, ValueError, sqlite3.Error):
        known_tissues = ()
    if not known_tissues:
        return {"scope": scope, "status": "index_unavailable", "options": [], "recommended": None,
                "ambiguous": True, "fields": fields, "notes": notes + ["还未配置可用的 CellMarker 本地索引。"]}
    tissue_matches = _matches(_unique(value for sample in human for value in sample["tissue"]),
                              known_tissues, _TISSUE_ALIASES)
    for tissue in _unique(label for labels in tissue_matches.values() for label in labels):
        covering = [sample for sample in human if any(tissue in tissue_matches.get(value, []) for value in sample["tissue"])]
        tissue_values = _unique(value for sample in covering for value in sample["tissue"] if tissue in tissue_matches.get(value, []))
        disease_values = _unique(value for sample in covering for value in sample["disease"])
        available_diseases = disease_choices(index, tissue)
        disease_matches = _matches(disease_values, available_diseases, _DISEASE_ALIASES)
        if all(_text_key(value) == _text_key(tissue) for value in tissue_values):
            basis = "GEO 提交的组织名称与 CellMarker 选项一致。"
        else:
            changes = "、".join(f"{value} → {tissue}" for value in tissue_values if _text_key(value) != _text_key(tissue))
            basis = f"使用明确的组织名称映射（{changes}）。"
        if len(covering) < len(samples):
            basis += f"选定范围仅 {len(covering)}/{len(samples)} 个样本提交可匹配的组织字段。"
        options.append({"tissue": tissue, "geo_tissue_values": tissue_values,
                        "sample_accessions": [sample["accession"] for sample in covering],
                        "matched_samples": len(covering), "scope_samples": len(samples), "reason": basis,
                        "requires_confirmation": True,
                        "diseases": _unique(label for labels in disease_matches.values() for label in labels),
                        "reference_diseases": list(available_diseases),
                        "series_disease_mentions": _series_disease_mentions(context, available_diseases),
                        "geo_disease_values": disease_values,
                        "unmatched_disease_values": [value for value, labels in disease_matches.items() if not labels]})
    recommended = None
    all_tissue_match = bool(human and all(sample["tissue"] and all(
        len(tissue_matches.get(value, [])) == 1 for value in sample["tissue"]) for sample in human))
    coherent = complete and len(human) == len(samples) and all_tissue_match and len(options) == 1
    if coherent:
        option = options[0]
        exact_disease = (len(option["diseases"]) == 1 and not option["unmatched_disease_values"]
                         and fields["disease"]["reported_samples"] == len(samples))
        recommended = {"tissue": option["tissue"], "disease": option["diseases"][0] if exact_disease else "",
                       "requires_confirmation": True}
    if not complete:
        notes.append("已选范围的 GSM 元数据覆盖不完整，请核对具体样本。")
    if len(human) != len(samples) or not human:
        notes.append("可应用 human CellMarker 的样本必须明确提交人类物种。")
    if not all_tissue_match or len(options) != 1:
        notes.append("组织字段缺失、存在多种组织或缺少准确的 CellMarker 选项。")
    if recommended and not recommended["disease"]:
        notes.append("疾病未全部明确提交、存在差异或缺少可核对的同名选项，疾病留空。")
    ambiguous = recommended is None or not recommended.get("disease")
    return {"scope": scope, "status": "review" if ambiguous else "matched", "options": options,
            "recommended": recommended, "ambiguous": ambiguous, "notes": notes, "fields": fields,
            "unmatched_tissue_values": [value for value, labels in tissue_matches.items() if not labels]}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--accession", required=True)
    parser.add_argument("--cache-root", type=Path)
    parser.add_argument("--project-id")
    parser.add_argument("--index", type=Path)
    parser.add_argument("--sample", action="append", help="Limit CellMarker suggestions to an explicitly selected GSM")
    parser.add_argument("--refresh", action="store_true")
    args = parser.parse_args()
    if args.project_id and not args.cache_root:
        parser.error("--project-id requires --cache-root")
    try:
        context = fetch_geo(args.accession, cache_root=args.cache_root, refresh=args.refresh)
        try:
            suggestions = suggest_cellmarker(context, args.index, sample_accessions=args.sample)
        except (OSError, sqlite3.Error):
            suggestions = suggest_cellmarker(context, None, sample_accessions=args.sample)
        if args.project_id:
            save_project_context(args.cache_root, args.project_id, context)
        partial = not context["coverage"]["complete"] or context["retrieval"] == "stale_cache"
        payload = {"status": "WARN" if partial else "PASS", "detail": "已读取公开 GEO 项目背景。",
                   "context": context, "suggestions": suggestions}
    except (ValueError, OSError) as exc:
        payload = {"status": "BLOCK", "detail": str(exc)}
    print(json.dumps(payload, ensure_ascii=False, allow_nan=False))
    return 2 if payload["status"] == "BLOCK" else 0


if __name__ == "__main__":
    raise SystemExit(main())
