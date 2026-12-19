"""Bounded child process for trusted Cell Workbench annotation tools."""

from contextlib import closing, redirect_stdout
import io
import json
from pathlib import Path
import re
import sqlite3
import sys


_BINDING = ("source_sha256", "clustering_sha256", "evidence_sha256")
_KNOWN_ACTIONS = {"catalogue", "preview", "suggest", "save"}


def resolve_samples(samples, names):
    """Match only whole aliases, using the RNA assay to disambiguate paired samples."""
    result = []
    for name in names:
        exact = name.upper().startswith("GSM") and name[3:].isdigit()
        token = re.compile(r"(?<![A-Za-z0-9])" + re.escape(name) + r"(?![A-Za-z0-9])", re.I)
        matches = []
        for item in samples:
            if exact:
                if item["accession"] != name.upper():
                    continue
            elif not token.search(item["title"]):
                continue
            assay = " ".join(item["assay"] + [item["title"]])
            if re.search(r"ATAC|ChIP[- ]?seq|WGS|Hi-C", assay, re.I):
                continue
            if exact or re.search(r"RNA[-_ ]?seq|transcriptom", assay, re.I):
                matches.append(item["accession"])
        if len(matches) != 1:
            reason = "匹配到多份 RNA 数据" if matches else "未找到对应的 RNA 样本"
            raise ValueError(f"{name} {reason}。请核对该系列的 RNA GSM 编号，或仅按组织检索。")
        result.append(matches[0])
    return list(dict.fromkeys(result))


def tissue_panel(index, tissue):
    """Select a bounded tissue-wide panel from repeatedly cited CellMarker entries."""
    from cellmarker_reference import _open_index, _record, _CONTEXT
    from reference_agent import _lineage_label

    sql = """
        SELECT c.cell_name_class, upper(m.gene) AS symbol, count(DISTINCT cast(c.pmid AS INTEGER)) AS studies,
               min(m.line) AS example
        FROM context c JOIN marker m ON m.context_id=c.id
        WHERE c.tissue_type=? AND c.evidence_type IN ('experiment','single_cell')
          AND c.pmid GLOB '[1-9]*' AND c.pmid IN (cast(cast(c.pmid AS INTEGER) AS TEXT), cast(c.pmid AS INTEGER)||'.0')
          AND m.gene!=''
        GROUP BY c.cell_name_class, m.gene HAVING studies>=3
        ORDER BY studies DESC, c.cell_name_class, symbol
    """
    classes, sources = {}, {}
    with closing(_open_index(index)) as conn:
        conn.row_factory = sqlite3.Row
        collected = {}
        for name, gene, studies, line in conn.execute(sql, (tissue,)):
            if not _lineage_label(name) or name.casefold() in {'cell', 'immune cell', 'hematopoietic cell',
                                                              'stem cell', 'progenitor cell', 'lymphocyte'}:
                continue
            if not re.fullmatch(r'[A-Z0-9][A-Z0-9.-]{0,39}', gene):
                continue
            group = collected.setdefault(name, [])
            if len(group) < 5:
                group.append((gene, studies, line))
        columns = ", ".join("c." + name for name in _CONTEXT)
        for name, group in collected.items():
            if len(classes) == 16:
                break
            if len(group) < 2:
                continue
            classes[name] = {"positive": [gene for gene, _, _ in group]}
            for gene, count, example in group:
                match = conn.execute("SELECT m.line,m.gene,m.marker,m.gene_id,c.evidence_type," + columns +
                                     " FROM marker m JOIN context c ON c.id=m.context_id WHERE m.line=?", (example,)).fetchone()
                sources[name, gene] = {**_record(match), "study_count": count, "scope": "tissue"}
    return {"panel_name": f"CellMarker 3.0 Human · {tissue}", "cell_types": classes}, sources


def review_cluster(index, row, tissue, disease, sources, request):
    from reference_agent import run_local_review

    threshold = request["min_delta"] / 100

    def supported(item):
        delta = item.get("delta")
        return delta is not None and delta > 0 and delta >= threshold

    markers = sorted((m for m in row["markers"] if supported(m)), key=lambda m: -m["delta"])
    conflicts = [m for m in row["contrasts"] if m["polarity"] == "lineage_conflict" and supported(m)]
    review = run_local_review(index, {**row, "markers": markers, "contrasts": conflicts}, tissue, disease)
    refs = {ref["evidence_id"]: ref for ref in review["records"]}
    options = {}
    if not row.get("parent_lineage"):
        for item in row["contrasts"]:
            if not supported(item):
                continue
            name, gene = item["cell_type"], item["gene"]
            ref = sources[name, gene]
            key = ref["evidence_id"]
            if key not in refs and len(refs) >= 96:
                review["has_more"] = True
                continue
            refs.setdefault(key, ref)
            option = options.setdefault(name, {"cell_type": name, "genes": [], "local_ids": [],
                                               "reference_ids": [], "scope": "tissue"})
            option["genes"].append(gene)
            option["local_ids"].append(item["id"])
            option["reference_ids"].append(key)
    review["panel_suggestions"] = sorted(options.values(), key=lambda item: (-len(item["genes"]), item["cell_type"]))
    review["records"] = list(refs.values())
    review["min_support"] = request["min_support"]
    review["min_delta"] = request["min_delta"]
    return review


def execute(request):
    action = request["action"]
    if action not in _KNOWN_ACTIONS:
        raise ValueError("不支持该注释请求。")
    desktop = Path(request["desktop"]).resolve()
    if not (desktop / "manual_annotation.py").is_file():
        raise ValueError("精细注释工具未配置。")
    sys.path.insert(0, str(desktop))
    if action == "suggest":
        return _suggest(request)
    from cellmarker_reference import disease_choices, index_info, resolve_context, tissue_choices

    index = Path(request["index"]) if request.get("index") else None
    try:
        meta = index_info(index) if index else {}
    except (ValueError, OSError, sqlite3.DatabaseError):
        index, meta = None, {}
    catalogue = {"reference_available": index is not None, "tissues": list(tissue_choices(index)) if index else [],
                 "reference": meta.get("reference"), "indexed_records": meta.get("indexed_records", 0)}
    if action == "catalogue":
        return catalogue

    source = Path(request["source"])
    from manual_annotation import apply_records, list_evidence

    if action == "save":
        return apply_records(source, request["mapping"], Path(request["out"]),
                             marker_panel=request.get("marker_panel"), top_markers=request.get("top_markers", 12))
    tissue, disease = request.get("tissue", ""), request.get("disease", "")
    if tissue:
        if not index:
            raise ValueError("本机 CellMarker 索引不可用。")
        tissue, disease = resolve_context(index, tissue, disease or None)
        disease = disease or ""
    elif disease:
        raise ValueError("先选择本机索引中的组织。")
    geo, geo_suggestions = None, None
    samples = request.get("samples", [])
    if accession := request.get("accession"):
        from geo_context import fetch_geo, suggest_cellmarker

        geo = fetch_geo(accession, cache_root=request["cache_root"], refresh=request.get("refresh", False))
        if not geo["coverage"]["complete"] and any(not re.fullmatch("GSM[0-9]+", s, re.I) for s in samples):
            raise ValueError("GEO 样本列表不完整，无法唯一核实别名。请填 GSM 编号或仅按组织检索。")
        samples = resolve_samples(geo["samples"], samples)
        geo_suggestions = suggest_cellmarker(geo, index, sample_accessions=samples or None)
        if not tissue and (suggestion := geo_suggestions.get("recommended")):
            tissue, disease = suggestion["tissue"], suggestion.get("disease") or ""
        if not tissue and samples and "Breast" in catalogue["tissues"]:
            selected = [s for s in geo["samples"] if s["accession"] in samples]
            if all(s["organism"] == ["Homo sapiens"] and
                   [value.lower() for value in s["tissue"]] == ["primary breast tumor"] for s in selected):
                tissue = "Breast"
    panel, sources = request.get("marker_panel"), {}
    if tissue and request.get("use_panel"):
        panel, sources = tissue_panel(index, tissue)
    top_markers = request.get("top_markers", 20)
    evidence = list_evidence(source, marker_panel=panel, top_markers=top_markers)
    binding = {key: evidence[key] for key in _BINDING}
    clusters = evidence["clusters"]
    if tissue:
        for row in clusters:
            row["local_review"] = review_cluster(index, row, tissue, disease, sources, request)
    return {
        **catalogue, "binding": binding, "clusters": clusters,
        "n_cells": evidence["n_cells"], "n_clusters": len(clusters),
        "geo": geo, "geo_suggestions": geo_suggestions,
        "marker_panel": panel, "top_markers": top_markers,
        "context": {"tissue": tissue, "disease": disease, "accession": request.get("accession", ""),
                    "samples": samples, "min_support": request["min_support"], "min_delta": request["min_delta"],
                    "use_panel": request["use_panel"]},
        "diseases": list(disease_choices(index, tissue)) if tissue else [],
    }


def _suggest(request):
    from chat_api import ChatError, ChatSettings, send_chat
    from reference_agent import _result, _parent_prompt, _DRAFT_PROMPT

    model = request["model"]
    endpoint = request["base_url"].rstrip("/")
    key = request["api_key"]
    if endpoint not in {"https://api.deepseek.com", "https://api.deepseek.com/v1"}:
        raise ValueError("请选择 DeepSeek 官方 HTTPS API 地址。")
    if not re.fullmatch(r"[A-Za-z0-9_.:/-]{1,80}", model) or not re.fullmatch(r"[!-~]{1,2048}", key):
        raise ValueError("请选择有效的模型和 API 密钥。")
    settings = ChatSettings(endpoint, model, key, thinking=False)
    wanted = request["clusters"]
    if not 1 <= len(wanted) <= 12:
        raise ValueError("请选择本轮的 1 至 12 个簇。")
    drafts = {}
    for source in wanted:
        measured = source["cluster_evidence"]
        name = measured["cluster"]
        offered = {row["evidence_id"]: row for row in source["records"]}
        if not offered:
            drafts[name] = {"status": "BLOCK", "detail": "缺少可供模型核对的参考记录，建议人工复核。"}
            continue
        try:
            payload = {**source, "tissue": request["tissue"], "disease": request["disease"]}
            prompt = ("核对本簇证据与阈值，说明相互矛盾的候选。scope 为 tissue 的记录来自同组织多疾病面板。"
                      "不得把面板当作疾病特异证据。panel_checks 中 tested 表示可测数，passing 为达标基因，缺测和未达标都不能用来排除谱系。"
                      "sample_mix 给出样本级组成，与供体数分开解释。不要仅凭命中数或单篇来源指定细分状态。"
                      "先解释主要谱系，再区分状态与跨谱系冲突。冲突无法解决时保留 Unknown。"
                      + _DRAFT_PROMPT + _parent_prompt(measured.get("parent_lineage")))
            messages = [{"role": "system", "content": prompt},
                        {"role": "user", "content": json.dumps(payload, ensure_ascii=False)}]
            draft = _result(send_chat(settings, messages, json_response=True), measured, offered)
            drafts[name] = {"status": "WARN" if draft["cell_type"] == "Unknown" else "PASS", "model": model,
                            "draft": draft, "offered_reference_ids": list(offered)}
        except (ChatError, OSError, ValueError):
            drafts[name] = {"status": "BLOCK", "detail": "该簇的模型草案无法通过请求或证据校验。"}
    return {"drafts": drafts}


def main():
    try:
        request = json.loads(sys.stdin.buffer.read(2_000_001).decode("utf-8"))
        with redirect_stdout(io.StringIO()):
            result = execute(request)
        print(json.dumps({"ok": True, "result": result}, ensure_ascii=False, allow_nan=False))
    except (ValueError, OSError, ImportError, RuntimeError, KeyError, TypeError) as error:
        # A provider error is never returned verbatim with the request credentials.
        detail = str(error) if isinstance(error, ValueError) else "本机注释工具无法生成有效结果。"
        if isinstance(locals().get("request"), dict):
            if key := request.get("api_key"):
                detail = detail.replace(key, "[已隐去]")
        print(json.dumps({"ok": False, "detail": detail[:1000]}, ensure_ascii=False))
        return 2
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
