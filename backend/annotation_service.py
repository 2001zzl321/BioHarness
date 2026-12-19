"""Run-scoped, human-confirmed fine annotation of verified coarse RNA results."""

from __future__ import annotations

from hashlib import sha256
import json
import os
from pathlib import Path
import re
import subprocess
from threading import RLock
from uuid import uuid4

from .engine import RunDeletionConflict
from .annotation_tools import preliminary
from . import annotation_tools
from .reference_library import shared_index, checksum
from .store import document


_ID = re.compile(r"[0-9a-f]{32}")
_GSE = re.compile(r"GSE[1-9][0-9]{0,11}")
_SAMPLE = re.compile(r"[A-Za-z0-9][A-Za-z0-9_.-]{0,79}")
_BINDING = ("source_sha256", "clustering_sha256", "evidence_sha256")
_ROW = {"cluster", "cell_type", "cell_subtype", "evidence_ids", "reference_ids", "review_note", "reviewed"}
_WORKER = Path(__file__).with_name("annotation_worker.py")


def _text(value, limit):
    if not isinstance(value, str) or len(value) > limit or any(ord(c) < 32 and c not in "\t\n" for c in value):
        raise ValueError("输入内容或长度无效。")
    return value.strip()


def _digest(value):
    return sha256(document(value).encode("utf-8")).hexdigest()


def _atomic(path, data):
    path.parent.mkdir(parents=True, exist_ok=True)
    staged = path.with_name(f".tmp-{uuid4().hex[:16]}")
    try:
        staged.write_text(document(data) + "\n", encoding="utf-8")
        os.replace(staged, path)
    finally:
        staged.unlink(missing_ok=True)


def _read(path):
    try:
        if path.stat().st_size <= 16_000_000:
            return json.loads(path.read_text(encoding="utf-8"))
    except (OSError, ValueError):
        pass
    return None


class AnnotationService:
    def __init__(self, flow, *, desktop=None, index=None):
        self.flow = flow
        repository = Path(__file__).resolve().parents[3]
        fallback = repository / "outputs" / "CellWorkbench_v0.11" / "app"
        app_candidates = (desktop, os.environ.get("BIOHARNESS_CELLWORKBENCH_APP"), flow.runner.parent, fallback)
        self.desktop = next((Path(item).resolve() for item in app_candidates if item and
                             (Path(item) / "manual_annotation.py").is_file()), None)
        preferred = self.desktop.parent / "data" / "cellmarker" / "cellmarker3_human_v1.sqlite3" if self.desktop else None
        packaged = fallback.parent / "data" / "cellmarker" / "cellmarker3_human_v1.sqlite3"
        override = index or os.environ.get("BIOHARNESS_CELLMARKER_INDEX")
        self.index = Path(override).resolve() if override else None
        self._seed = next((p for p in (preferred, packaged) if p and p.is_file()), None)
        self._reference_ready = False
        self._reference_hash = ''
        self._reference_error = ''
        self._catalogue_cache = None
        self._catalogue_lock = RLock()
        self._locks = {}
        self._lock_guard = RLock()

    def _lock(self, run_id):
        if not isinstance(run_id, str) or not _ID.fullmatch(run_id):
            raise KeyError("任务不存在。")
        with self._lock_guard:
            return self._locks.setdefault(run_id, RLock())

    def delete_run(self, run_id):
        lock = self._lock(run_id)
        if not lock.acquire(blocking=False):
            raise RunDeletionConflict("当前正在生成精细注释。请等待本次操作结束。")
        try:
            return self.flow.delete(run_id)
        finally:
            lock.release()

    def _call(self, action, **values):
        if self.desktop is None or not self.flow.python.is_file():
            raise ValueError("此运行环境缺少精细注释工具。")
        with self._catalogue_lock:
            if not self._reference_ready:
                try:
                    self.index = self.index or shared_index(self.flow.root, self._seed)
                    self._reference_hash = checksum(self.index) if self.index else ''
                except (OSError, ValueError, KeyError):
                    self.index = None
                    self._reference_error = '参考索引读取失败，请检查知识库目录和数据包。'
                self._reference_ready = True
        request = {"action": action, "desktop": str(self.desktop),
                   "index": str(self.index) if self.index else None, **values}
        allowed_env = {"PATH", "SYSTEMROOT", "WINDIR", "TEMP", "TMP", "HOME", "USERPROFILE",
                       "LOCALAPPDATA", "APPDATA", "SYSTEMDRIVE"}
        environment = {key: value for key, value in os.environ.items() if key.upper() in allowed_env}
        workspace = self.flow.root / "annotation_cache"
        workspace.mkdir(exist_ok=True)
        environment.update(MPLBACKEND="Agg", MPLCONFIGDIR=str(workspace / "matplotlib"),
                           NUMBA_CACHE_DIR=str(workspace / "numba"), OMP_NUM_THREADS="2")
        command = [str(self.flow.python), "-B", "-X", "utf8", str(_WORKER)]
        try:
            result = subprocess.run(
                command, input=document(request).encode("utf-8"), capture_output=True,
                timeout=560 if action == "suggest" else 320, cwd=workspace,
                env=environment, creationflags=getattr(subprocess, "CREATE_NO_WINDOW", 0), check=False,
            )
            if len(result.stdout) > 16_000_000 or not result.stdout:
                raise ValueError("本机注释工具未返回可核对的结果。")
            response = json.loads(result.stdout.decode("utf-8"))
        except (OSError, UnicodeError, json.JSONDecodeError, subprocess.TimeoutExpired):
            raise ValueError("本机注释工具启动失败或超时。请检查计算环境。") from None
        if not isinstance(response, dict) or response.get("ok") is not True or result.returncode:
            detail = response.get("detail") if isinstance(response, dict) else None
            raise ValueError(detail or "本机注释工具未能完成操作。")
        return response["result"]

    def _catalogue(self):
        with self._catalogue_lock:
            if self._catalogue_cache is None:
                try:
                    self._catalogue_cache = {**self._call("catalogue"), "index_sha256": self._reference_hash,
                                             "reference_error": self._reference_error}
                except ValueError:
                    return {"reference_available": False, "tissues": []}
            return self._catalogue_cache

    def _active(self, run_id, verify=False):
        source = self.flow.annotation_source(run_id, verify=verify)
        if source is None:
            return None
        folder = self.flow._disk_path(Path("fine") / source["id"])
        return source, folder

    def get(self, run_id):
        slot = self._active(run_id)
        available = bool(slot and self.desktop and self.flow.python.is_file())
        catalogue = self._catalogue() if available else {"reference_available": False, "tissues": []}
        record = _read(slot[1] / "preview.json") if available else None
        if record and record.get('tool_version') == '2':
            # Interpret the saved measurements in memory only. Keep the original
            # evidence, progress revisions, model drafts and archive bindings.
            annotation_tools.interpret_rows(record['clusters'])
        progress = self._progress(slot[1], record['evidence_sha256']) if available and record else None
        if progress and progress.get('evidence_sha256') != record.get('evidence_sha256'):
            progress = None
        run = self.flow.get(run_id)
        saved = run.get("annotation") or {}
        archives = saved.get("archives", []) if slot and saved.get("source_artifact_id") == slot[0]["id"] else []
        state = "saved" if archives else "prepared" if record else "ready" if available else "unavailable"
        return {**{
            "available": available, "status": state, "detail": {
                "unavailable": "先完成可核验的 RNA 分析，并配置本机精细注释工具。",
                "ready": "读取本轮粗聚类的簇级证据，按需确认 GEO 或 CellMarker 背景。",
                "prepared": "已准备本机证据，请逐簇确认候选标签。",
                "saved": "已另存人工确认的精细注释归档。",
            }[state],
            "context": {"tissue": "", "disease": "", "accession": "", "samples": []},
            "geo": None, "geo_suggestions": None, "diseases": [], "clusters": [],
            "evidence_sha256": None, "archives": archives,
            "progress": progress,
            "intake": _read(slot[1] / "intake.json") if available else None,
            "artifacts": [item for archive in archives for item in archive.get("artifacts", [])],
        }, **catalogue, **{key: value for key, value in (record or {}).items() if key != "binding"}}

    def _require(self, run_id):
        slot = self._active(run_id, verify=True)
        if not slot or self.desktop is None:
            raise ValueError("先完成可核验的粗聚类分析。")
        return slot

    def prepare_requested(self, run):
        tools = annotation_tools.requested_tools(run.get('question') or '')
        if not tools or not any(s['id'] == 'rna' and s['status'] == 'complete' for s in run['stages']):
            return
        with self._lock(run['id']):
            slot = self._active(run['id'])
            if slot is None:
                return
            folder = slot[1]
            if (folder / 'intake.json').is_file() or (folder / 'preview.json').is_file():
                return
            try:
                detail, _, _ = annotation_tools.execute(self, run, tools, run['question'])
            except (ValueError, OSError) as error:
                detail = '首次准备注释未完成，可在复核台重新检索。' + str(error)
            if (current := self._active(run['id'])) and current[0]['id'] == slot[0]['id']:
                _atomic(folder / 'intake.json', {'tools': tools, 'detail': detail})

    @staticmethod
    def _receipt(folder, evidence_sha256):
        record = _read(folder / "preview.json")
        if (not record or not isinstance(evidence_sha256, str) or
                record.get("evidence_sha256") != evidence_sha256):
            raise ValueError("证据已变化。请重新查看当前粗分析的注释证据。")
        return record

    def prepare(self, run_id, *, tissue="", disease="", accession="", samples=None, refresh=False,
                min_support=2, min_delta=10, use_panel=True):
        tissue, disease, accession = _text(tissue, 160), _text(disease, 160), _text(accession, 20).upper()
        samples = [] if samples is None else samples
        if accession and not _GSE.fullmatch(accession):
            raise ValueError("请输入一个公开 GEO GSE 编号。")
        if (not isinstance(samples, list) or len(samples) > 400 or
                any(not isinstance(item, str) or not _SAMPLE.fullmatch(item) for item in samples) or
                (samples and not accession) or type(refresh) is not bool):
            raise ValueError("样本需搭配 GSE 编号。可填 GSM 编号或公开样本别名，多项用逗号分隔。")
        if not (type(min_support) is int and 2 <= min_support <= 10 and type(min_delta) is int
                and 0 <= min_delta <= 95 and type(use_panel) is bool):
            raise ValueError("支持基因数应为 2–10，检出率差值应为 0–95 个百分点。")
        with self._lock(run_id):
            source, folder = self._require(run_id)
            result = self._call("preview", source=str(source["path"]), tissue=tissue, disease=disease, accession=accession,
                                samples=list(dict.fromkeys(samples)), refresh=refresh, cache_root=str(self.flow.root),
                                min_support=min_support, min_delta=min_delta, use_panel=use_panel)
            for row in result["clusters"]:
                row["preliminary"] = preliminary(row)
            result["tool_version"] = "2"
            result["reference_sha256"] = self._reference_hash
            if result["binding"]["source_sha256"] != source["sha256"]:
                raise ValueError("粗分析的 H5AD 在读取证据时已发生变化。")
            current = self.flow.annotation_source(run_id)
            if not current or current["id"] != source["id"]:
                raise ValueError("当前粗分析版本已切换。请重新读取证据。")
            result["evidence_sha256"] = _digest({
                "source": source["id"], "binding": result["binding"], "context": result["context"],
                "local": [row.get("local_review") for row in result["clusters"]],
                "tool_version": result["tool_version"], "reference": self._reference_hash,
            })
            old = _read(folder / 'preview.json') or {}
            if old.get('evidence_sha256') == result['evidence_sha256']:
                drafts = {row['cluster']: row['model_draft'] for row in old['clusters'] if row.get('model_draft')}
                for row in result['clusters']:
                    if row['cluster'] in drafts:
                        row['model_draft'] = drafts[row['cluster']]
            _atomic(folder / "preview.json", result)
            return self.get(run_id)

    @staticmethod
    def _progress(folder, evidence_sha256):
        return _read(folder / ('progress-' + evidence_sha256 + '.json')) or _read(folder / 'progress.json')

    def save_progress(self, run_id, *, evidence_sha256, rows, note='', revision=''):
        with self._lock(run_id):
            _, folder = self._require(run_id)
            record = self._receipt(folder, evidence_sha256)
            keys = {row['cluster'] for row in record['clusters']}
            selected = [row['cluster'] for row in rows]
            if not set(selected) <= keys or len(set(selected)) != len(selected):
                raise ValueError('草稿中包含本轮以外的簇或重复的簇。')
            old = self._progress(folder, evidence_sha256) or {}
            if old.get('evidence_sha256') == evidence_sha256 and old.get('revision') != revision:
                raise ValueError('其他窗口已经更新草稿。请重新打开复核台再保存。')
            _atomic(folder / ('progress-' + evidence_sha256 + '.json'), {
                'revision': uuid4().hex, 'evidence_sha256': evidence_sha256, 'rows': rows, 'note': note})
            return self.get(run_id)

    def suggest(self, run_id, *, evidence_sha256, clusters=None, api_key, model="deepseek-flash",
                base_url="https://api.deepseek.com"):
        if not isinstance(api_key, str) or not 1 <= len(api_key) <= 2048:
            raise ValueError("调用模型草案需要当前窗口中的 DeepSeek 密钥。")
        with self._lock(run_id):
            source, folder = self._require(run_id)
            record = self._receipt(folder, evidence_sha256)
            all_ids = [row["cluster"] for row in record["clusters"]]
            wanted = all_ids if clusters is None else clusters
            if (not isinstance(wanted, list) or not 1 <= len(wanted) <= 12
                    or any(not isinstance(name, str) or name not in all_ids for name in wanted)):
                raise ValueError("请选择本轮的 1 至 12 个簇。")
            context = record["context"]
            if source['sha256'] != record['binding']['source_sha256'] or not context['tissue']:
                raise ValueError('请先检索当前任务的组织参考。')
            selected = [dict(row) for row in record['clusters']]
            if record.get('tool_version') == '2':
                annotation_tools.interpret_rows(selected)
            selected = [row for row in selected if row['cluster'] in wanted]
            result = self._call("suggest", tissue=context["tissue"], disease=context["disease"],
                                clusters=[annotation_tools.model_evidence(row) for row in selected], api_key=api_key,
                                model=_text(model, 80), base_url=_text(base_url, 130))
            current = self.flow.annotation_source(run_id)
            if not current or current["id"] != source["id"]:
                raise ValueError("当前粗分析版本已切换。请重新读取证据。")
            for row in record["clusters"]:
                if row["cluster"] in result["drafts"]:
                    row["model_draft"] = result["drafts"][row["cluster"]]
            _atomic(folder / "preview.json", record)
            return self.get(run_id)

    def save(self, run_id, *, evidence_sha256, rows, note=""):
        note = _text(note, 2000)
        with self._lock(run_id):
            source, folder = self._require(run_id)
            record = self._receipt(folder, evidence_sha256)
            mapping, selected = self._mapping(rows, record)
            destination = folder / "a" / uuid4().hex
            result = self._call("save", source=str(source["path"]), mapping=mapping, out=str(destination),
                                marker_panel=record.get("marker_panel"), top_markers=record.get("top_markers", 12))
            receipt = {"coarse_artifact_id": source["id"], **record["binding"], "bridge_evidence_sha256": evidence_sha256,
                       "reference_sha256": record.get("reference_sha256"), "tool_version": record.get("tool_version"),
                       "context": record["context"], "reviewed_rows": mapping["rows"], "selected_references": selected,
                       "note": note}
            if record.get('tool_version') == '2':
                annotation_tools.interpret_rows(record['clusters'])
                receipt['interpretations'] = {row['cluster']: row['preliminary'] for row in record['clusters']}
            _atomic(destination / "bioharness_annotation.json", receipt)
            summary = {key: result[key] for key in ("status", "n_cells", "n_clusters", "n_unknown")}
            self.flow.register_annotation(run_id, source["id"], destination, summary, evidence_sha256, note)
            (folder / ('progress-' + evidence_sha256 + '.json')).unlink(missing_ok=True)
            if (_read(folder / 'progress.json') or {}).get('evidence_sha256') == evidence_sha256:
                (folder / 'progress.json').unlink(missing_ok=True)
            return self.get(run_id)

    @staticmethod
    def _mapping(rows, record):
        clusters = {row["cluster"]: row for row in record["clusters"]}
        if not isinstance(rows, list) or len(rows) != len(clusters):
            raise ValueError("请逐簇确认全部标签。证据不足时填 Unknown。")
        rows_out, selected = [], []
        seen = set()
        for row in rows:
            if not isinstance(row, dict) or set(row) - _ROW or row.get("reviewed") is not True:
                raise ValueError("每个簇都需要人工确认。")
            name = row.get("cluster")
            if not isinstance(name, str) or name not in clusters or name in seen:
                raise ValueError("请确认每个已有簇且各提交一行。")
            seen.add(name)
            review = clusters[name].get("local_review") or {}
            references = {ref["evidence_id"]: ref for ref in review.get("records", [])}
            ids = row.get("reference_ids", [])
            if (not isinstance(ids, list) or len(ids) > 96 or
                    any(not isinstance(key, str) or key not in references for key in ids)):
                raise ValueError("引用必须属于同一簇本轮已展示的参考记录。")
            rows_out.append({key: value for key, value in row.items() if key != "reference_ids"})
            selected.append({"cluster": name, "records": [references[key] for key in dict.fromkeys(ids)]})
        return {**{key: record["binding"][key] for key in _BINDING}, "rows": rows_out}, selected
