"""Use the model to compare one measured RNA cluster with official marker records."""
from __future__ import annotations

from collections import defaultdict
from contextlib import closing
from datetime import datetime, timezone
import json
import re
import sqlite3
from uuid import uuid4

import chat_api
import tool_api
from cellmarker_reference import SOURCE, lookup, resolve_context
from parent_lineage import reference_status, validate_parent_label


_SYMBOL = re.compile(r"[A-Za-z0-9][A-Za-z0-9_.:+/\-]{0,49}")
_TUMOR_LABEL = re.compile(r"\b(?:cancers?|carcinomas?|adenocarcinomas?|malignan\w*|neopla\w*|tumou?r\w*|"
                          r"metasta\w*|sarcomas?|leukemi\w*|lymphomas?)\b", re.IGNORECASE)
_ROW_FIELDS = ("evidence_id", "gene", "cell_name", "cell_name_class", "disease", "evidence_type", "pmid")
_ANSWER_FIELDS = {"cell_type", "cell_subtype", "local_ids", "reference_ids", "reason"}
_DRAFT_PROMPT = (
    "选择可区分相近谱系的基因。数据库条目是背景证据，结合簇内外检出和组别覆盖判断。"
    "不要推断恶性、临床结论或未证实的亚型。证据不足时写 Unknown。"
    "若选择非 Unknown 标签，请使用返回记录中的原始 cell_name 或 cell_name_class。"
    "至少一条引用记录的基因也要对应引用的簇内富集实测 marker。具体亚型应有对应的 cell_name。"
    "调用完成后只输出一个 JSON 对象，字段为 cell_type、cell_subtype、local_ids、reference_ids、reason。"
    "未知亚型用空字符串。列出实际返回的支持编号，用不超过 250 个字的中文字符串简述依据和冲突。"
    "界面会从本机证据生成检出率表格，reason 只定性描述，不写百分比或统计数值。"
)


class BatchStopped(Exception):
    """Stop between requests while preserving already completed drafts."""


def load_reference_context(database, workflow_key):
    if not database.is_file():
        return None
    try:
        with closing(sqlite3.connect(database, timeout=1)) as conn:
            return conn.execute("SELECT tissue,disease FROM reference_context WHERE workflow_key=?", (workflow_key,)).fetchone()
    except sqlite3.DatabaseError:
        return None


def save_reference_context(database, workflow_key, tissue, disease):
    database.parent.mkdir(parents=True, exist_ok=True)
    with closing(sqlite3.connect(database, timeout=1)) as conn, conn:
        conn.execute("CREATE TABLE IF NOT EXISTS reference_context (workflow_key TEXT PRIMARY KEY, "
                     "tissue TEXT NOT NULL, disease TEXT NOT NULL)")
        conn.execute("INSERT INTO reference_context VALUES (?, ?, ?) ON CONFLICT(workflow_key) "
                     "DO UPDATE SET tissue=excluded.tissue, disease=excluded.disease", (workflow_key, tissue, disease))


def cluster_evidence(cluster):
    """Keep measured summaries and aggregate distribution, without local names or file references."""
    selected = []
    contrasting = sorted(cluster.get("contrasts", []),
                         key=lambda row: (row.get("polarity") == "lineage_conflict", abs(row.get("delta") or 0)), reverse=True)
    for entry in [*cluster.get("markers", [])[:12], *contrasting[:12]]:
        symbol = entry.get("gene", "")
        if not isinstance(symbol, str) or not _SYMBOL.fullmatch(symbol) or not entry.get("gene_available"):
            continue
        groups = entry.get("donor_detection", [])
        selected.append({
            "id": entry["id"], "gene": symbol.upper(), "cluster_detected_fraction": entry.get("fraction_in"),
            "outside_detected_fraction": entry.get("fraction_out"), "logfc": entry.get("logfoldchange"),
            "groups_with_detection": sum(row["detected_in"] > 0 for row in groups),
            "groups_assessed": len(groups),
        })
        if entry.get("polarity") == "lineage_conflict":
            selected[-1]["conflicting_lineage"] = entry["cell_type"]
    grouped = cluster.get("composition", [])
    field = next((row.get("field") for row in grouped
                  if row.get("field") in {"donor_id", "patient_id"}), None)
    if not field and grouped:
        field = grouped[0].get("field")
    shares = [row["fraction"] for row in grouped if row.get("field") == field]
    evidence = {
        "cluster": cluster["cluster"], "n_cells": cluster["n_cells"], "summary_id": cluster["summary_id"],
        "group_count": len(shares), "largest_group_fraction": max(shares, default=None), "markers": selected,
    }
    if (guard := cluster.get("parent_lineage")) is not None:
        evidence["parent_lineage"] = guard
    return evidence


def _enriched(measurement):
    inside = measurement.get("cluster_detected_fraction")
    outside = measurement.get("outside_detected_fraction")
    return inside is not None and outside is not None and inside > outside


def _lineage_label(name):
    return (0 < len(name) <= 100 and name.casefold() not in {"unknown", "undefined"}
            and _TUMOR_LABEL.search(name) is None)


def _gene_matches(observed, records):
    measured = {}
    for row in observed["markers"]:
        if _enriched(row):
            measured.setdefault(row["gene"].upper(), row)
    supported = defaultdict(dict)
    guard = observed.get("parent_lineage")
    for record in records:
        gene = record["gene"].upper()
        name = record["cell_name_class"].strip() or record["cell_name"].strip()
        if guard:
            if record["lineage_status"] != "compatible":
                continue
            name = record["cell_name"].strip()
        if gene in measured and _lineage_label(name):
            supported[name].setdefault(gene, (measured[gene]["id"], record["evidence_id"]))
    return [
        {**({"cell_type": guard["parent_type"], "cell_subtype": name} if guard else {"cell_type": name}),
         "genes": sorted(pairs),
         "local_ids": [pair[0] for pair in pairs.values()], "reference_ids": [pair[1] for pair in pairs.values()]}
        for name, pairs in sorted(supported.items(), key=lambda entry: (-len(entry[1]), entry[0].casefold()))[:20]
    ]


def _context_records(observed, records):
    guard = observed.get("parent_lineage")
    return [{**row, "lineage_status": reference_status(guard, row)} for row in records] if guard else records


def run_local_review(index, cluster, tissue, disease=""):
    """Find published matches to the selected cluster without model or network access."""
    tissue, disease = resolve_context(index, tissue, disease or None)
    observed = cluster_evidence(cluster)
    measured = sorted((row for row in observed["markers"] if _enriched(row)),
                      key=lambda row: row["cluster_detected_fraction"] - row["outside_detected_fraction"], reverse=True)
    genes = list(dict.fromkeys(row["gene"] for row in measured))[:12]
    result = (lookup(index, tissue, genes=genes, disease=disease, evidence="curated", limit=48)
              if genes else {"status": "WARN", "records": [], "has_more": False})
    refs = _context_records(observed, result["records"])
    matches = _gene_matches(observed, refs)
    return {
        "status": "PASS" if matches else "WARN", "mode": "local", "model": None,
        "cluster_evidence": observed, "reference": SOURCE, "records": refs,
        "tissue": tissue, "disease": disease, "suggestions": matches,
        "events": [{"tool": "lookup_cellmarker", "status": result["status"],
                    "detail": f"已在本机查询官方快照，返回 {len(result['records'])} 条记录。"}],
        "queried_genes": genes, "has_more": result["has_more"], "requires_confirmation": True,
    }


def choose_local_draft(review, cell_type):
    """Bind a human's selection from the local citations to a still-unconfirmed draft."""
    if review.get("mode") != "local":
        raise ValueError("请先运行本地参考查询。")
    observed = review["cluster_evidence"]
    guard = observed.get("parent_lineage")
    if cell_type == "Unknown":
        draft = {"cell_type": guard["parent_type"] if guard else "Unknown", "cell_subtype": "",
                 "local_ids": [observed["summary_id"]], "reference_ids": [],
                 "reason": "保留已归档父类型，亚型待复核。" if guard else "人工选择保留 Unknown，待补充或复核表达证据。"}
    else:
        candidate = next((row for row in review["suggestions"] if row.get("cell_subtype", row["cell_type"]) == cell_type), None)
        if candidate is None:
            raise ValueError("请选择本轮参考证据中显示的候选类型，或保留 Unknown。")
        parent, subtype = validate_parent_label(guard, candidate["cell_type"], candidate.get("cell_subtype", ""))
        draft = {"cell_type": parent, "cell_subtype": subtype, "local_ids": candidate["local_ids"],
                 "reference_ids": candidate["reference_ids"],
                 "reason": "人工从本轮参考记录中选择的候选。请核对同一簇的表达证据和可替代谱系。"}
    return {**review, "draft": draft, "status": "WARN" if cell_type == "Unknown" else "PASS"}


def _function(name, description, properties):
    return {"type": "function", "function": {
        "name": name, "description": description,
        "parameters": {"type": "object", "properties": properties, "required": list(properties),
                       "additionalProperties": False},
    }}


def _result(answer, observed, received_records):
    clean = answer.strip()
    if clean.startswith("```") and clean.endswith("```"):
        clean = clean.partition("\n")[2].removesuffix("```").strip()
    try:
        raw = json.loads(clean, object_pairs_hook=tool_api._unique_keys)
    except (TypeError, ValueError):
        raise chat_api.ChatError("模型没有返回可核验的注释草案，请重试。") from None
    if not isinstance(raw, dict) or set(raw) != _ANSWER_FIELDS:
        raise chat_api.ChatError("模型返回的注释草案字段不完整。")
    if raw["cell_subtype"] is None:
        raw["cell_subtype"] = ""
    for name, limit in (("cell_type", 100), ("cell_subtype", 100), ("reason", 1600)):
        value = raw[name]
        if not isinstance(value, str) or len(value) > limit or (name != "cell_subtype" and not value.strip()):
            raise chat_api.ChatError(f"模型返回的 {name} 字段为空、超长或类型不符。")
        raw[name] = value.strip()
    allowed = {"local_ids": {observed["summary_id"], *(row["id"] for row in observed["markers"])},
               "reference_ids": set(received_records)}
    for name, choices in allowed.items():
        chosen = raw[name]
        if not isinstance(chosen, list) or len(chosen) > 12 or any(
            not isinstance(item, str) or item not in choices for item in chosen
        ):
            raise chat_api.ChatError("模型引用了本次没有返回的证据编号。")
        raw[name] = list(dict.fromkeys(chosen))
    if re.search(r"\d(?:\.\d+)?\s*[%％]", raw["reason"]):
        raise chat_api.ChatError("草案正文包含百分比。检出率由工作台直接显示。")
    if not raw["local_ids"]:
        raise chat_api.ChatError("草案缺少此簇的实际测量证据。")
    guard = observed.get("parent_lineage")
    if guard:
        try:
            if raw["cell_type"].casefold() == "unknown" and not raw["cell_subtype"]:
                raw["cell_type"] = guard["parent_type"]
            raw["cell_type"], raw["cell_subtype"] = validate_parent_label(guard, raw["cell_type"], raw["cell_subtype"])
        except ValueError as exc:
            raise chat_api.ChatError(str(exc)) from None
        if not raw["cell_subtype"]:
            return raw
    if raw["cell_type"].casefold() == "unknown":
        raw.update(cell_type="Unknown", cell_subtype="")
        return raw
    if not _lineage_label(raw["cell_type"]) or raw["cell_subtype"] and not _lineage_label(raw["cell_subtype"]):
        raise chat_api.ChatError("参考 RNA 只能支持谱系草案。良恶性需另行核实。")
    measured = {row["gene"].upper() for row in observed["markers"] if row["id"] in raw["local_ids"] and _enriched(row)}
    relevant = [received_records[key] for key in raw["reference_ids"] if received_records[key]["gene"].upper() in measured]
    if guard:
        if not any(raw["cell_subtype"].casefold() == row["cell_name"].casefold()
                   and reference_status(guard, row) == "compatible" for row in relevant):
            raise chat_api.ChatError("拟议亚型缺少与本簇富集实测基因匹配且兼容父谱系的参考记录。")
        return raw
    named = [row for row in relevant if raw["cell_type"].casefold() in {
        row["cell_name"].casefold(), row["cell_name_class"].casefold()
    }]
    if not named:
        raise chat_api.ChatError("候选类型需要至少一条匹配的数据库记录，其基因也应在该簇的实测证据中富集。")
    if raw["cell_subtype"] and raw["cell_subtype"].casefold() not in {row["cell_name"].casefold() for row in named}:
        raise chat_api.ChatError("亚型缺少与该类型及实测基因对应的参考记录。")
    return raw


def _parent_prompt(guard):
    if not guard:
        return ""
    return (f"本簇来自已选父类型 {guard['parent_type']}。cell_type 一律保留归档父标签。"
            "CellMarker 原始名称要求适用于拟议亚型。只有同谱系实测及参考证据均支持才填写 cell_subtype，否则留空。"
            "在 reason 说明可能的冲突，保留冲突记录用于复核。")


def _prefetched_review(settings, index, cluster, tissue, disease, progress, cancelled):
    if cancelled and cancelled():
        raise BatchStopped
    local = run_local_review(index, cluster, tissue, disease)
    if cancelled and cancelled():
        raise BatchStopped
    guard = local["cluster_evidence"].get("parent_lineage")
    if guard and not guard["family"] or not local["records"]:
        empty = choose_local_draft(local, "Unknown")
        empty["draft"]["reason"] = "本轮候选缺少可核对的参考证据。保留已有父类型或未定标签，转人工复核。"
        return {**empty, "mode": "model", "retrieval_mode": "prefetched", "offered_reference_ids": []}
    public = {"cluster_evidence": local["cluster_evidence"], "tissue": local["tissue"], "disease": local["disease"], "records": []}
    keys = _ROW_FIELDS + (("lineage_status",) if guard else ())
    offered = {}
    for row in local["records"][:24]:
        public["records"].append({key: row[key] for key in keys})
        if len(json.dumps(public, ensure_ascii=False, separators=(",", ":")).encode("utf-8")) > 10_000:
            public["records"].pop()
            break
        offered[row["evidence_id"]] = row
    if not offered:
        raise chat_api.ChatError("本簇证据无法在有界请求中呈现。请使用单簇逐步复核。")
    if progress:
        progress(f"已查到 {len(offered)} 条参考记录，正在请求一份注释草案。")
    if cancelled and cancelled():
        raise BatchStopped
    request = [{"role": "system", "content": "比较已提供的本机实测证据和官方参考记录，完成可复核的 JSON 草案。"
                + _DRAFT_PROMPT + _parent_prompt(guard)},
               {"role": "user", "content": json.dumps(public, ensure_ascii=False, separators=(",", ":"))}]
    answer = chat_api.send_chat(settings, request, json_response=True)
    if cancelled and cancelled():
        raise BatchStopped
    draft = _result(answer, local["cluster_evidence"], offered)
    return {**local, "mode": "model", "model": settings.model, "retrieval_mode": "prefetched", "draft": draft,
            "offered_reference_ids": list(offered),
            "status": "PASS" if (bool(draft["cell_subtype"]) if guard else draft["cell_type"] != "Unknown") else "WARN",
            "events": [*local["events"], {"tool": "validate_draft", "status": "PASS", "detail": "草案证据编号通过校验。"}]}


def run_reference_review(settings, index, cluster, tissue, disease="", *, progress=None, cancelled=None, prefetched=False):
    """Read measured evidence, perform permitted source lookups, validate and return a draft receipt."""
    if prefetched:
        return _prefetched_review(settings, index, cluster, tissue, disease, progress, cancelled)
    try:
        tissue, disease = resolve_context(index, tissue, disease or None)
    except ValueError as exc:
        raise chat_api.ChatError(str(exc)) from None
    observed = cluster_evidence(cluster)
    guard = observed.get("parent_lineage")
    if guard and not guard["family"]:
        local = choose_local_draft(run_local_review(index, cluster, tissue, disease or ""), "Unknown")
        return {**local, "mode": "model", "events": [*local["events"], {
            "tool": "parent_lineage", "status": "WARN", "detail": "保留本地父标签，当前兼容规则未覆盖其亚型。"}]}
    genes = sorted({row["gene"] for row in observed["markers"]})
    if not genes:
        raise chat_api.ChatError("该簇暂无可用于数据库检索的基因符号，请先核对 marker。")
    tools = [
        _function("read_cluster_evidence", "读取已选簇的 marker 测量及组别汇总。", {}),
        _function("lookup_cellmarker", "在已选人体组织中查询官方 CellMarker 3.0 记录。", {
            "genes": {"type": "array", "items": {"type": "string", "enum": genes}, "minItems": 1, "maxItems": 6},
        }),
    ]
    request = f"请先核对此簇测量，然后在人类组织 {tissue} 查询 CellMarker 并生成待复核草案。"
    if disease:
        request += f"病理背景 {disease}。"
    prompt = ("你在给出人工复核前的 RNA 注释草案。先调用 read_cluster_evidence，收到测量后再调用 lookup_cellmarker。"
              + _DRAFT_PROMPT + _parent_prompt(guard))
    messages = [{"role": "system", "content": prompt}, {"role": "user", "content": request}]
    logs, records = [], {}
    read, queried, repaired, count = False, False, False, 0

    def step(name, label, outcome):
        logs.append({"tool": name, "detail": label, "status": outcome})
        if progress:
            progress(label)

    for _ in range(6):
        if cancelled and cancelled():
            raise BatchStopped
        answer = tool_api.send_turn(settings, messages, tools)
        if cancelled and cancelled():
            raise BatchStopped
        calls = answer.get("tool_calls") or []
        if not calls:
            if not (read and queried):
                raise chat_api.ChatError("模型未完成表达证据与 CellMarker 两项工具查询。")
            try:
                draft = _result(answer["content"], observed, records)
            except chat_api.ChatError:
                if repaired:
                    raise
                repaired = True
                messages.extend((answer, {"role": "user", "content":
                    "上一稿未通过结构、编号、参考名称或定性说明校验。请仅重写最终 JSON。"
                    "reason 不写百分比，cell_subtype 无证据时用空字符串，引用只用已返回的编号。"
                    "若提出类型，至少一个引用的实测富集基因应同时出现在该类型的引用数据库记录中。"}))
                step("validate_draft", "请模型修正草案格式或证据引用。", "WARN")
                continue
            return {
                "status": "PASS" if (draft["cell_subtype"] if guard else draft["cell_type"] != "Unknown") else "WARN",
                "mode": "model", "model": settings.model, "cluster_evidence": observed, "reference": SOURCE,
                "records": list(records.values()),
                "tissue": tissue, "disease": disease, "draft": draft, "events": logs, "requires_confirmation": True,
            }
        if count + len(calls) > 4:
            break
        count += len(calls)
        messages.append(answer)
        previously_read = read
        for call in calls:
            definition = call["function"]
            name, arguments = definition["name"], json.loads(definition["arguments"])
            if name == "read_cluster_evidence":
                outcome = {"status": "PASS", **observed}
                read = True
                step(name, "已读取此簇的本机表达证据。", "PASS")
            elif not previously_read or not 1 <= len(set(arguments["genes"])) <= 6:
                outcome = {"status": "BLOCK", "code": "READ_PREVIOUSLY_AND_SELECT_UP_TO_SIX_GENES"}
                step(name, "数据库查询等待有效的实测基因。", "BLOCK")
            else:
                local = lookup(index, tissue, genes=arguments["genes"], disease=disease or None,
                               evidence="curated", limit=18)
                returned = _context_records(observed, local["records"])
                records.update((row["evidence_id"], row) for row in returned)
                queried = True
                outcome = {"status": local["status"], "version": SOURCE["name"],
                           "records": [{key: row[key] for key in _ROW_FIELDS + (("lineage_status",) if guard else ())} for row in returned],
                           "has_more": local["has_more"]}
                step(name, f"已查询官方参考快照，返回 {len(returned)} 条匹配记录。", local["status"])
            messages.append({"role": "tool", "tool_call_id": call["id"],
                             "content": json.dumps(outcome, ensure_ascii=False, separators=(",", ":"))})
    raise chat_api.ChatError("本次工具调用已达上限。可检查组织和 marker 后重试。")


def run_reference_batch(settings, index, clusters, tissue, disease, destination, binding, *, progress, cancelled, prefetched=True):
    """Draft a fixed set of unreviewed clusters, keeping independent per-cluster outcomes."""
    completed = failed = 0
    total = len(clusters)
    for ordinal, cluster in enumerate(clusters, 1):
        if cancelled():
            break
        unit = {"cluster": cluster["cluster"], "ordinal": ordinal, "total": total}

        def step(detail):
            progress({**unit, "state": "running", "detail": detail})

        step("正在核对表达和 CellMarker 参考。")
        try:
            payload = run_reference_review(settings, index, cluster, tissue, disease, progress=step,
                                           cancelled=cancelled, prefetched=prefetched)
            path = save_reference_draft(destination, payload, binding)
        except BatchStopped:
            break
        except (chat_api.ChatError, ValueError) as exc:
            failed += 1
            progress({**unit, "state": "failed", "detail": str(exc)})
            continue
        except (OSError, sqlite3.DatabaseError):
            failed += 1
            progress({**unit, "state": "failed", "detail": "读取本地参考或写入草案失败。请检查数据目录和参考库。"})
            continue
        completed += 1
        progress({**unit, "state": "draft", "detail": "草案已归档，待人工复核。",
                  "draft": {**payload["draft"], "receipt": path.name}})
    return {"completed": completed, "failed": failed, "stopped": total - completed - failed}


def save_reference_draft(root, data, binding):
    root.mkdir(parents=True, exist_ok=True)
    path = root / f"annotation-reference-{uuid4().hex[:12]}.json"
    temporary = path.with_suffix(".tmp")
    try:
        with temporary.open("x", encoding="utf-8") as stream:
            json.dump({**binding, **data, "created_utc": datetime.now(timezone.utc).isoformat()},
                      stream, ensure_ascii=False, indent=2, allow_nan=False)
        temporary.rename(path)
    finally:
        temporary.unlink(missing_ok=True)
    return path
