"""Persistent, typed local RNA workflow and immutable execution history."""

from __future__ import annotations

from copy import deepcopy
from datetime import datetime, timezone
from hashlib import file_digest, sha256
from html import escape
import json
import logging
import math
import os
from pathlib import Path, PurePosixPath, PureWindowsPath
import re
import shutil
import sqlite3
import sys
from uuid import uuid4

from .policy import ReviewPolicy
from .store import Store, document


_STAGES = (
    ("verify", "输入核验"),
    ("plan", "分析方案"),
    ("rna", "RNA 聚类与注释"),
    ("review", "质控证据审查"),
    ("archive", "结果归档"),
)
_ORDER = [stage for stage, _ in _STAGES]
_QC_FIELDS = frozenset(("min_genes", "max_genes", "max_mt_pct", "resolution", "annotation_profile"))
_UPLOAD_LIMIT = 1024 * 1024 * 1024
_ARCHIVE_FILES = {
    "audit.json": "RNA 审计记录",
    "report.html": "RNA 分析报告",
    "umap.png": "UMAP",
    "cells.tsv": "细胞注释与坐标",
    "clusters.tsv": "簇摘要",
    "qc_cells.tsv": "逐细胞质控",
    "sample_qc.tsv": "逐样本质控",
    "feature_alignment.tsv": "共同基因核对",
    "sample_umap.png": "样本着色 UMAP",
    "marker_evidence.tsv": "注释证据",
    "ranked_markers.tsv": "簇差异标记",
    "annotated.h5ad": "RNA 归档矩阵",
    "effective_config.json": "实际运行参数",
    "harness_receipt.json": "计算核验与来源回执",
}
_ANNOTATION_FILES = {
    **_ARCHIVE_FILES, "manual_annotations.tsv": "人工确认表",
    "annotation_evidence.json": "簇级证据",
    "annotation_ranked_markers.tsv": "标记基因复核",
    "annotation_reference_contrasts.tsv": "参考标记对照",
    "annotation_donor_detection.tsv": "分组标记检出",
    "annotation_composition.tsv": "簇组成证据",
    "bioharness_annotation.json": "来源与确认回执",
}
_IDENTIFIER = re.compile(r"[0-9a-f]{32}")
_LOGGER = logging.getLogger(__name__)


class RunDeletionConflict(ValueError):
    """The selected task still has an active operation."""


def _now():
    return datetime.now(timezone.utc).isoformat(timespec="milliseconds")


def _sha(path):
    with path.open("rb") as source:
        return file_digest(source, "sha256").hexdigest()


def _text(value, caption, limit, *, required=False):
    if not isinstance(value, str) or len(value) > limit or "\0" in value:
        raise ValueError(f"请核对{caption}（最多 {limit} 字）。")
    value = value.strip()
    if required and not value:
        raise ValueError(f"请输入{caption}。")
    return value


def _kind(name, requested=None):
    lower = name.casefold()
    if lower.endswith(".h5ad"):
        inferred = "h5ad"
    elif lower.endswith(".h5"):
        inferred = "h5"
    elif lower.endswith((".mtx", ".mtx.gz")):
        inferred = "matrix"
    elif lower.endswith((".tsv", ".tsv.gz")) and "barcode" in lower:
        inferred = "barcodes"
    elif lower.endswith((".tsv", ".tsv.gz")) and ("feature" in lower or "gene" in lower):
        inferred = "features"
    elif requested in {"barcodes", "features"} and lower.endswith((".tsv", ".tsv.gz")):
        inferred = requested
    elif lower.endswith((".txt", ".md", ".csv", ".tsv", ".pdf", ".docx", ".xlsx")):
        inferred = "context"
    else:
        raise ValueError("请选择 10x H5、原始计数 H5AD 或标准 MEX 部件。")
    if requested not in (None, "", inferred):
        raise ValueError("声明的文件用途与文件类型不一致。")
    return inferred


def _stored_name(name, role):
    lower = name.casefold()
    if role in {"h5", "h5ad"}:
        return f"counts.{role}"
    if role == "context":
        return "context" + PureWindowsPath(name).suffix.lower()
    extension = ".mtx" if role == "matrix" else ".tsv"
    if lower.endswith(".gz"):
        extension += ".gz"
    return role + extension


def _params(data):
    if data is None:
        return {}
    if not isinstance(data, dict) or set(data) - _QC_FIELDS:
        raise ValueError("仅可使用已支持的质控、聚类和注释参数。")
    result = dict(data)
    for key in ("min_genes", "max_genes"):
        if key in result and (type(result[key]) is not int or not 1 <= result[key] <= 100_000):
            raise ValueError("基因数必须是有效正整数。")
    if result.get("min_genes", 200) >= result.get("max_genes", 2500):
        raise ValueError("最少基因数必须小于最多基因数。")
    for key, maximum in (("max_mt_pct", 100), ("resolution", 10)):
        if key in result and (type(result[key]) not in (float, int) or not math.isfinite(result[key])
                              or not 0 < result[key] <= maximum):
            raise ValueError("请核对线粒体比例和聚类分辨率。")
    if result.get("annotation_profile", "exploratory") not in ("exploratory", "pbmc"):
        raise ValueError("注释方式应为探索性聚类或人类 PBMC 面板。")
    return result


def _options(options):
    if options is None:
        options = {}
    if not isinstance(options, dict):
        raise ValueError("运行选项必须是对象。")
    permitted = _QC_FIELDS | {"params", "approve_plan"}
    if set(options) - permitted or ("params" in options and any(key in options for key in _QC_FIELDS)):
        raise ValueError("运行选项包含不支持或重复的设置。")
    approve_plan = options.get("approve_plan", False)
    if type(approve_plan) is not bool:
        raise ValueError("请指定是否先人工核对分析方案。")
    params = _params(options.get("params") if "params" in options else {key: options[key] for key in _QC_FIELDS if key in options})
    return {"params": params, "approve_plan": approve_plan}


def _new_stage(stage, title, options):
    return {
        "id": stage, "title": title, "status": "pending", "result": None, "error": "",
        "approval_required": stage == "review" or (stage == "plan" and options["approve_plan"]),
        "artifacts": [], "started_at": None, "finished_at": None, "approval": None, "attempt": None,
    }


def _relative_upload(relative_path, name):
    relative = _text(name if relative_path is None else relative_path, "附件相对路径", 250,
                     required=True).replace("\\", "/")
    parts = relative.split("/")
    if (len(parts) > 16 or any(part in {"", ".", ".."} for part in parts) or parts[-1] != name
            or any(char in relative for char in ':<>|?*"') or any(ord(char) < 32 for char in relative)):
        raise ValueError("附件路径应使用普通文件名和相对文件夹。")
    return relative


def _process_alive(pid):
    if type(pid) is not int or pid <= 0:
        return False
    if pid == os.getpid():
        return True
    if os.name != "nt":
        try:
            os.kill(pid, 0)
        except ProcessLookupError:
            return False
        except PermissionError:
            pass
        return True
    import ctypes
    from ctypes import wintypes

    kernel = ctypes.WinDLL("kernel32", use_last_error=True)
    kernel.OpenProcess.argtypes = (wintypes.DWORD, wintypes.BOOL, wintypes.DWORD)
    kernel.OpenProcess.restype = wintypes.HANDLE
    kernel.GetExitCodeProcess.argtypes = (wintypes.HANDLE, ctypes.POINTER(wintypes.DWORD))
    kernel.CloseHandle.argtypes = (wintypes.HANDLE,)
    handle = kernel.OpenProcess(0x1000, False, pid)
    if not handle:
        return ctypes.get_last_error() == 5
    try:
        code = wintypes.DWORD()
        return bool(kernel.GetExitCodeProcess(handle, ctypes.byref(code))) and code.value == 259
    finally:
        kernel.CloseHandle(handle)


class Harness:
    """Serialize state changes in SQLite and run fixed local skills outside DB transactions."""

    def __init__(self, state_root, *, runner=None, python=None):
        self.root = Path(state_root).expanduser().resolve()
        self.root.mkdir(parents=True, exist_ok=True)
        self.store = Store(self.root)
        work = Path(__file__).resolve().parents[2]
        self.runner = Path(runner or os.environ.get("BIOHARNESS_RNA_RUNNER") or
                           work / "desktop_app" / "runner.py").resolve()
        self.python = Path(python or os.environ.get("BIOHARNESS_PYTHON") or sys.executable).resolve()
        self._recover()
        with self.store.connection() as conn:
            pending = self.store.pending_deletions(conn)
        for run_id in pending:
            self._clean_deleted_run(run_id)

    def _disk_path(self, relative):
        path = (self.root / relative).resolve()
        if path == self.root or not path.is_relative_to(self.root):
            raise ValueError("归档文件不在应用的数据目录内。")
        return path

    @staticmethod
    def _public_upload(upload):
        return {**{key: upload[key] for key in ("id", "name", "size", "kind", "sha256", "created_at")},
                "relative_path": upload.get("relative_path", upload["name"])}

    def register_upload(self, path, name=None, kind=None, *, relative_path=None):
        """Copy an explicit local input into an application-owned upload directory."""
        source = Path(path)
        name = _text(name if name is not None else source.name, "文件名", 240, required=True)
        if PureWindowsPath(name).name != name or name in {".", ".."} or any(ord(c) < 32 for c in name):
            raise ValueError("上传只接受普通文件名。")
        kind = _kind(name, kind)
        relative = _relative_upload(relative_path, name)
        if not source.is_file() or not 0 < source.stat().st_size <= _UPLOAD_LIMIT:
            raise ValueError("上传文件为空、不可读或超过大小上限。")
        file_id = uuid4().hex
        destination = self._disk_path(Path("uploads") / file_id / _stored_name(name, kind))
        destination.parent.mkdir(parents=True, exist_ok=False)
        checksum = sha256()
        size = 0
        try:
            with source.open("rb") as reader, destination.open("xb") as writer:
                while chunk := reader.read(1024 * 1024):
                    size += len(chunk)
                    if size > _UPLOAD_LIMIT:
                        raise ValueError("上传文件超过大小上限。")
                    checksum.update(chunk)
                    writer.write(chunk)
            if not size:
                raise ValueError("上传文件为空。")
            upload = {"id": file_id, "name": name, "size": size, "kind": kind, "sha256": checksum.hexdigest(),
                      "created_at": _now(), "relative": destination.relative_to(self.root).as_posix(),
                      "relative_path": relative}
            with self.store.connection(write=True) as conn:
                self.store.add_upload(conn, upload)
        except Exception:
            destination.unlink(missing_ok=True)
            destination.parent.rmdir()
            raise
        return self._public_upload(upload)

    def _files(self, conn, values):
        if isinstance(values, dict):
            values = [{"id": item, "kind": role} for role, item in values.items()]
        if not isinstance(values, (list, tuple)) or not 1 <= len(values) <= 192:
            raise ValueError("请选择本次任务的计数文件和资料附件。")
        result = {}
        for item in values:
            file_id = item.get("id") or item.get("file_id") if isinstance(item, dict) else item
            if not isinstance(file_id, str) or not _IDENTIFIER.fullmatch(file_id):
                raise ValueError("上传文件编号无效。")
            record = self.store.upload(conn, file_id)
            role = record["kind"]
            declared = (item.get("kind") or item.get("role")) if isinstance(item, dict) else None
            if declared not in (None, role):
                raise ValueError("需使用上传记录所标明的文件用途。")
            if file_id in result:
                raise ValueError("同一个附件只能登记一次。")
            result[file_id] = self._public_upload(record)
        return list(result.values())

    @staticmethod
    def _event(run, action, detail, stage=None):
        timestamp = _now()
        run["updated_at"] = timestamp
        run["events"].append({"id": len(run["events"]) + 1, "created_at": timestamp, "action": action,
                              "stage": stage or run["stage"], "status": run["status"], "detail": detail})

    def _checkpoint(self, conn, run, action, note="", stage=None):
        run["version"] += 1
        meta = {"id": run["version"], "created_at": run["updated_at"], "action": action, "stage": stage or run["stage"],
                "status": run["status"], "note": note}
        snapshot = {key: value for key, value in run.items() if key not in {"events", "advisories", "version", "updated_at"}}
        self.store.save_run(conn, run)
        self.store.checkpoint(conn, run["id"], meta, snapshot)

    def _read(self, conn, run_id):
        result = self.store.run(conn, run_id)
        for row in result["stages"]:
            row.pop("owner_pid", None)
            row["artifacts"] = [self._visible_artifact(item) for item in row["artifacts"]]
        for archive in (result.get("annotation") or {}).get("archives", []):
            archive["artifacts"] = [self._visible_artifact(item) for item in archive["artifacts"]]
        result["artifacts"] = list(self._artifact_items(result))
        result["versions"] = self.store.versions(conn, run_id)
        if result['status']=='running' and result['stage'] in ('verify','rna'):
            try:
                path=self._disk_path(Path('runs')/run_id/'attempts'/self._stage(result)['attempt']/'progress.json')
                result['progress']=json.loads(path.read_text('utf8'))
            except (OSError,ValueError,TypeError):
                pass
        return result

    def create(self, title, question="", files=None, options=None):
        title = _text(title, "任务标题", 100, required=True)
        question = _text(question, "分析问题", 4000)
        options = _options(options)
        with self.store.connection(write=True) as conn:
            run = {"id": uuid4().hex, "title": title, "question": question, "status": "ready",
                   "stage": _ORDER[0], "stages": [_new_stage(key, title, options) for key, title in _STAGES],
                   "files": self._files(conn, files), "events": [], "options": options, "pause_requested": False,
                   "created_at": _now(), "updated_at": _now(), "version": 0}
            self._event(run, "create", "已登记本地输入和分析问题。")
            self._checkpoint(conn, run, "create")
            return self._read(conn, run["id"])

    def get(self, run_id):
        with self.store.connection() as conn:
            return self._read(conn, run_id)

    def list_runs(self):
        with self.store.connection() as conn:
            ids = [row[0] for row in conn.execute("SELECT id FROM runs ORDER BY updated_at DESC,id DESC LIMIT 100")]
            return [self._read(conn, run_id) for run_id in ids]

    def delete(self, run_id):
        """Delete a stopped task and release only the workbench files it owns."""
        if not isinstance(run_id, str) or not _IDENTIFIER.fullmatch(run_id):
            raise KeyError("任务不存在。")
        with self.store.connection(write=True) as conn:
            paths = self.store.deletion(conn, run_id)
            if paths is None:
                run = self.store.run(conn, run_id)
                if run["status"] == "running":
                    raise RunDeletionConflict("当前任务正在运行。请先暂停并等待当前步骤结束。")
                uploads, fine = self._owned_files(conn, run)
                unshared = self.store.unshared_uploads(conn, run_id, uploads)
                paths = {"uploads": unshared, "fine": sorted(fine), "shared_uploads": len(uploads) - len(unshared)}
                self.store.remove_run(conn, run_id, paths)
        cleaned = self._clean_deleted_run(run_id)
        return {"id": run_id, "deleted": True, "removed_uploads": len(paths["uploads"]) if cleaned else 0,
                "shared_uploads": paths["shared_uploads"], "cleanup_pending": not cleaned}

    def _owned_files(self, conn, run):
        def ids():
            yield run
            for row in conn.execute("SELECT snapshot FROM versions WHERE run_id=?", (run["id"],)):
                yield json.loads(row[0])

        uploads, fine = set(), set()
        for version in ids():
            uploads.update(item["id"] for item in version.get("files", []))
            fine.update(item["id"] for item in self._stage(version, "rna").get("artifacts", [])
                        if item.get("name") == "annotated.h5ad")
            source = (version.get("annotation") or {}).get("source_artifact_id")
            if source:
                fine.add(source)
        return uploads, fine

    def _remove_managed_folder(self, parent, identifier):
        if not isinstance(identifier, str) or not _IDENTIFIER.fullmatch(identifier):
            raise ValueError("项目目录编号不符合应用格式。")
        base = self.root / parent
        target = base / identifier
        if base.is_symlink() or base.is_junction() or target.is_symlink() or target.is_junction():
            raise ValueError("项目目录包含重定向，不能自动清理。")
        if self._disk_path(Path(parent) / identifier) != target:
            raise ValueError("项目目录不在应用的数据目录内。")
        try:
            shutil.rmtree(target)
        except FileNotFoundError:
            if target.exists():
                raise

    def _clean_deleted_run(self, run_id):
        with self.store.connection() as conn:
            paths = self.store.deletion(conn, run_id)
        if paths is None:
            return True
        try:
            ReviewPolicy.purge_run(self.root, run_id)
            self._remove_managed_folder("runs", run_id)
            for parent in ("fine", "uploads"):
                for identifier in paths[parent]:
                    self._remove_managed_folder(parent, identifier)
            with self.store.connection(write=True) as conn:
                self.store.finish_deletion(conn, run_id)
        except (OSError, ValueError, sqlite3.Error) as error:
            _LOGGER.warning("BioHarness still has pending file cleanup: %s", type(error).__name__)
            return False
        return True

    @staticmethod
    def _stage(run, key=None):
        stage = key or run["stage"]
        if stage not in _ORDER:
            raise ValueError("阶段编号无效。")
        return run["stages"][_ORDER.index(stage)]

    @staticmethod
    def _idle(run):
        if run["status"] == "running":
            raise ValueError("当前步骤仍在运行，请等待阶段边界。")

    @staticmethod
    def _move_forward(run, stage):
        index = _ORDER.index(stage)
        run["stage"] = _ORDER[index + 1] if index + 1 < len(_ORDER) else stage
        run["status"] = "ready" if index + 1 < len(_ORDER) else "complete"

    def _recover(self):
        with self.store.connection(write=True) as conn:
            ids = [row[0] for row in conn.execute("SELECT id FROM runs")]
            for run_id in ids:
                run = self.store.run(conn, run_id)
                if run["status"] != "running":
                    continue
                row = self._stage(run)
                if _process_alive(row.get("owner_pid")):
                    continue
                row.update(status="failed", error="上一次运行中断。可重放此阶段。", finished_at=_now())
                row.pop("owner_pid", None)
                run.update(status="failed", pause_requested=False)
                self._event(run, "interrupted", row["error"])
                self._checkpoint(conn, run, "interrupted")

    def _input_paths(self, run):
        paths = {}
        with self.store.connection() as conn:
            files = [self.store.upload(conn, public["id"]) for public in run["files"] if public["kind"] != "context"]
        from .rna_batch import group
        return group(files,self._disk_path)

    def discard_uploads(self,ids):
        if not ids or len(ids)>192 or not all(_IDENTIFIER.fullmatch(x) for x in ids):
            raise ValueError('请选择有效的上传记录。')
        with self.store.connection(write=True) as conn:
            candidates=self.store.unshared_uploads(conn,'',set(ids))
            removable=[k for k in candidates if conn.execute('SELECT 1 FROM uploads WHERE id=?',(k,)).fetchone()]
            conn.executemany('DELETE FROM uploads WHERE id=?',[(k,) for k in removable])
        for k in removable:
            self._remove_managed_folder("uploads",k)
        return {"removed":len(removable)}

    def _report(self, run, out):
        evidence = self._stage(run, "review")["result"]
        approval = self._stage(run, "review")["approval"]
        archived = {"run_id": run["id"], "title": run["title"], "question": run["question"], "evidence": evidence,
                    "approval": approval, "parameters": self._stage(run, "plan")["result"], "archived_at": _now()}
        out.mkdir(parents=True)
        (out / "bioharness_summary.json").write_text(document(archived) + "\n", encoding="utf-8")
        escaped_evidence = escape(json.dumps(evidence, ensure_ascii=False, indent=2))
        (out / "bioharness_report.html").write_text(
            "<!doctype html><html lang='zh-CN'><meta charset='utf-8'><title>BioHarness 审查归档</title>"
            "<style>body{max-width:70ch;margin:3rem auto;padding:0 1rem;font:16px/1.7 sans-serif;color:#213240}"
            "pre{padding:1rem;background:#f2f5f7;white-space:pre-wrap}</style>"
            f"<h1>{escape(run['title'])}</h1><p>{escape(run['question'])}</p><h2>已复核的质控证据</h2>"
            f"<pre>{escaped_evidence}</pre><h2>复核意见</h2><p>{escape(approval.get('note',''))}</p></html>\n",
            encoding="utf-8",
        )
        return {"status": "PASS", "detail": "已归档质控证据、人工批准和有效参数。"}

    def _execute(self, run, stage, out):
        from . import skills

        if stage == "verify":
            from .attachments import preview

            result = skills.verify_rna(self._input_paths(run), {"python": self.python, "source_root": self.root / "uploads","progress":out.parent/"progress.json"})
            support = [item for item in run['files'] if item['kind'] == 'context']
            if support:
                with self.store.connection() as conn:
                    documents = [self.store.upload(conn, item['id']) for item in support[:10]]
                result['attachments'] = [preview(self._disk_path(item['relative']), item['name']) for item in documents]
                result['attachments_total'] = len(support)
            return result
        if stage == "plan":
            verification = self._stage(run, "verify")["result"]
            return skills.plan_rna(verification, run["options"]["params"])
        if stage == "rna":
            plan = self._stage(run, "plan")["result"]
            return skills.run_rna(self._input_paths(run), plan, out, runner=self.runner, python=self.python)
        if stage == "review":
            return self._review(run)
        return self._report(run, out)

    def _review(self, run):
        row = self._stage(run, "rna")
        info = row["result"] or {}
        audit_entry = next((item for item in row["artifacts"] if item["name"] == "audit.json"), None)
        if audit_entry is None or not self._verify_artifact(audit_entry):
            raise ValueError("缺少可核验的 RNA 审计记录。")
        path = self._disk_path(audit_entry["relative"])
        if path.stat().st_size > 32 * 1024 * 1024:
            raise ValueError("RNA 审计文件超过阅读上限。")
        with path.open(encoding="utf-8-sig") as source:
            audit = json.load(source)
        state = audit.get("status")
        if state not in {"PASS", "WARN"}:
            raise ValueError("RNA 流程未通过产物核验。")
        before, after = audit.get("n_cells_input"), audit.get("n_cells_kept")
        checks = [{"stage": item["stage"], "status": item["status"], "detail": item["detail"]}
                  for item in audit.get("checks", []) if isinstance(item, dict) and
                  all(isinstance(item.get(key), str) for key in ("stage", "status", "detail"))]
        return {
            "status": state, "detail": "请核对实际保留比例、Unknown 与流程检查后批准归档，或修订并重跑。",
            "n_cells_input": before, "n_cells_kept": after, "n_genes_kept": audit.get("n_genes_kept"),
            "n_clusters": audit.get("n_clusters"), "n_unknown": audit.get("n_unknown"),
            "retention_fraction": after / before if type(before) is int and before > 0 and type(after) is int else None,
            "checks": checks, "params": audit.get("params", {}), "input_format": audit.get("input_format"),
            "limitations": info.get("limitations", []),
            **{k:audit[k] for k in ("n_samples","sample_qc","integration","feature_alignment") if k in audit},
        }

    def _discover_artifacts(self, stage, out):
        names = _ARCHIVE_FILES if stage == "rna" else _ANNOTATION_FILES if stage == "annotation" else {
            "bioharness_summary.json": "审查归档 JSON", "bioharness_report.html": "审查归档报告",
        } if stage == "archive" else {}
        result = []
        for name, label in names.items():
            path = out / name
            if not path.is_file() or path.resolve() != path or path.stat().st_size <= 0:
                continue
            result.append({"id": uuid4().hex, "stage": stage, "name": name,
                           "label": f"精细注释 · {label}" if stage == "annotation" else label,
                           "size": path.stat().st_size, "sha256": _sha(path), "valid": True,
                           "relative": path.relative_to(self.root).as_posix()})
        return result

    def advance(self, run_id):
        run = self._begin(run_id)
        stage = run["stage"]
        row = self._stage(run, stage)
        attempt = row["attempt"]
        try:
            out = self._disk_path(Path("runs") / run_id / "attempts" / attempt / "result")
            out.parent.mkdir(parents=True, exist_ok=False)
            result = self._execute(run, stage, out)
            if not isinstance(result, dict):
                raise ValueError("步骤没有返回结构化结果。")
            document(result)
            artifacts = self._discover_artifacts(stage, out)
            state = result.get("status", "PASS")
            if state not in ("PASS", "WARN"):
                error = str(result.get("detail") or "当前步骤被阻断。")[:1600]
            elif stage == "rna" and not {"audit.json", "report.html", "annotated.h5ad"} <= {item["name"] for item in artifacts}:
                error = "RNA 核心产物不完整，结果等待重跑。"
            else:
                error = ""
        except Exception as exc:
            result, artifacts = None, []
            error = f"{type(exc).__name__} · {str(exc)}"[:1600]
        return self._commit_stage(run_id, stage, attempt, result, artifacts, error)

    def _begin(self, run_id):
        with self.store.connection(write=True) as conn:
            run = self.store.run(conn, run_id)
            if run["status"] != "ready":
                raise ValueError("当前任务不在可推进状态。请先处理审批、暂停或错误。")
            row = self._stage(run)
            row.update(status="running", started_at=_now(), finished_at=None, attempt=uuid4().hex, owner_pid=os.getpid())
            run["status"] = "running"
            self._event(run, "start", f"开始{row['title']}。")
            self.store.save_run(conn, run)
            return run

    def _commit_stage(self, run_id, stage, attempt, result, artifacts, error):
        with self.store.connection(write=True) as conn:
            run = self.store.run(conn, run_id)
            row = self._stage(run, stage)
            if run["status"] != "running" or row["attempt"] != attempt:
                raise ValueError("当前结果不对应仍在运行的步骤。")
            row.pop("owner_pid", None)
            row.update(result=result, artifacts=artifacts, error=error, finished_at=_now())
            if error:
                run["status"], row["status"] = "failed", "failed"
            elif row["approval_required"]:
                run["status"], row["status"] = "awaiting_approval", "awaiting_approval"
            else:
                row["status"] = "complete"
                self._move_forward(run, stage)
            if run["pause_requested"] and run["status"] == "ready":
                run["status"] = "paused"
            run["pause_requested"] = False
            event = "failed" if error else "awaiting_approval" if row["approval_required"] else "completed"
            detail = error or (result or {}).get("detail") or f"{row['title']}已完成。"
            self._event(run, event, str(detail), stage)
            self._checkpoint(conn, run, event, stage=stage)
            return self._read(conn, run_id)

    def approve(self, run_id, stage, note="", patch=None):
        note = _text(note, "复核意见", 2000)
        with self.store.connection(write=True) as conn:
            run = self.store.run(conn, run_id)
            if run["status"] != "awaiting_approval" or run["stage"] != stage:
                raise ValueError("请审批当前等待复核的步骤。")
            row = self._stage(run, stage)
            if patch:
                return self._revise(conn, run, "plan", patch, note, "revise")
            row.update(status="complete", approval={"approved_at": _now(), "note": note})
            self._move_forward(run, stage)
            self._event(run, "approve", note or "已确认该阶段的本地证据。", stage)
            self._checkpoint(conn, run, "approve", note, stage)
            return self._read(conn, run_id)

    def _revise(self, conn, run, stage, patch, note, action):
        self._idle(run)
        first = _ORDER.index(stage) if stage in _ORDER else None
        if first is None:
            raise ValueError("请选择有效的修订起点。")
        if patch is not None:
            if isinstance(patch, dict) and set(patch) == {"params"}:
                patch = patch["params"]
            if not isinstance(patch, dict):
                raise ValueError("质控修订必须为参数对象。")
            run["options"]["params"] = _params({**run["options"]["params"], **patch})
            first = min(first, _ORDER.index("plan"))
        incomplete = [index for index, item in enumerate(run["stages"][:first]) if item["status"] != "complete"]
        if incomplete:
            first = min(incomplete)
        for index in range(first, len(_ORDER)):
            key, title = _STAGES[index]
            run["stages"][index] = _new_stage(key, title, run["options"])
        if first <= _ORDER.index("rna"):
            run.pop("annotation", None)
        run.update(stage=_ORDER[first], status="ready", pause_requested=False)
        self._event(run, action, note or ("保留先前版本，从所选阶段重新执行。" if action == "replay"
                                          else "已保留旧版归档并应用增量修订。"))
        self._checkpoint(conn, run, action, note)
        return self._read(conn, run["id"])

    def revise(self, run_id, stage=None, patch=None, note=""):
        note = _text(note, "修订说明", 2000)
        with self.store.connection(write=True) as conn:
            run = self.store.run(conn, run_id)
            return self._revise(conn, run, stage or "plan", patch, note, "revise")

    def replay(self, run_id, stage=None, note=""):
        note = _text(note, "重放说明", 2000)
        with self.store.connection(write=True) as conn:
            run = self.store.run(conn, run_id)
            start = stage or (run["stage"] if run["status"] == "failed" else _ORDER[0])
            return self._revise(conn, run, start, None, note, "replay")

    def rollback(self, run_id, version, note=""):
        note = _text(note, "回退说明", 2000)
        with self.store.connection(write=True) as conn:
            run = self.store.run(conn, run_id)
            self._idle(run)
            old = self.store.snapshot(conn, run_id, version)
            if old["status"] == "running":
                raise ValueError("运行中的步骤不能作为回退目标。")
            restored = {**deepcopy(old), "events": run["events"], "advisories": run.get("advisories", []),
                        "version": run["version"], "pause_requested": False}
            self._event(restored, "rollback", note or f"回退到版本 {version}，保留所有历史归档。")
            self._checkpoint(conn, restored, "rollback", note)
            return self._read(conn, run_id)

    def pause(self, run_id):
        with self.store.connection(write=True) as conn:
            run = self.store.run(conn, run_id)
            if run["status"] == "running" and not run["pause_requested"]:
                run["pause_requested"] = True
                self._event(run, "pause_requested", "当前步骤完成后暂停。")
                self.store.save_run(conn, run)
            elif run["status"] == "ready":
                run["status"] = "paused"
                self._event(run, "pause", "已暂停后续步骤。")
                self._checkpoint(conn, run, "pause")
            elif run["status"] != "paused" and not run["pause_requested"]:
                raise ValueError("当前步骤不需要暂停。")
            return self._read(conn, run_id)

    def resume(self, run_id):
        with self.store.connection(write=True) as conn:
            run = self.store.run(conn, run_id)
            if run["status"] == "running" and run["pause_requested"]:
                run["pause_requested"] = False
                self._event(run, "resume", "已取消阶段边界的暂停请求。")
                self.store.save_run(conn, run)
            elif run["status"] == "paused":
                run["status"] = "ready"
                self._event(run, "resume", "任务可继续推进。")
                self._checkpoint(conn, run, "resume")
            elif run["status"] != "ready":
                raise ValueError("当前任务没有等待恢复。")
            return self._read(conn, run_id)

    def record_advisory(self, run_id, result, *, stage=None, provider=None):
        """Keep optional advice as a trace without changing the scientific decision."""
        if not isinstance(result, dict) or set(result) - {"mode", "source_ids", "policy_version", "reply"}:
            raise ValueError("审阅记录包含不支持的字段。")
        reply = _text(result.get("reply", ""), "审阅意见", 16000, required=True)
        source_ids = result.get("source_ids", [])
        if (not isinstance(source_ids, list) or len(source_ids) > 64 or
                any(not isinstance(item, str) or len(item) > 120 for item in source_ids)):
            raise ValueError("审阅证据编号无效。")
        policy_version = result.get("policy_version")
        if policy_version is not None and type(policy_version) not in {str, int}:
            raise ValueError("审阅策略版本无效。")
        with self.store.connection(write=True) as conn:
            run = self.store.run(conn, run_id)
            selected = self._stage(run, stage)["id"]
            row = {"created_at": _now(), "stage": selected, "version": run["version"],
                   "reply": reply, "source_ids": list(source_ids),
                   "policy_version": policy_version, "mode": _text(result.get("mode", ""), "审阅模式", 80)}
            if provider is not None:
                row["provider"] = _text(provider, "服务名称", 120)
            run.setdefault("advisories", []).append(row)
            self._event(run, "advisory", "意见已作为审阅记录归档。", selected)
            self.store.save_run(conn, run)
            return self._read(conn, run_id)

    def _verify_artifact(self, item):
        try:
            path = self._disk_path(item["relative"])
            return path.is_file() and path.stat().st_size == item["size"] and _sha(path) == item["sha256"]
        except (OSError, ValueError):
            return False

    @staticmethod
    def _artifact_items(run):
        for row in run["stages"]:
            yield from row["artifacts"]
        for archive in (run.get("annotation") or {}).get("archives", []):
            yield from archive["artifacts"]

    def _coarse_annotation_artifacts(self, run):
        rna = self._stage(run, "rna")
        if rna["status"] != "complete" or not (rna.get("result") or {}).get("actual_analysis"):
            return None
        files = {row["name"]: row for row in rna["artifacts"]}
        if not {"annotated.h5ad", "audit.json", "cells.tsv", "ranked_markers.tsv"} <= set(files):
            return None
        return files

    def annotation_source(self, run_id, *, verify=False):
        """Return the current run's verified, managed coarse source for derived work."""
        with self.store.connection() as conn:
            run = self.store.run(conn, run_id)
        files = self._coarse_annotation_artifacts(run)
        if not files:
            return None
        entry = files["annotated.h5ad"]
        folder = self._disk_path(entry["relative"]).parent
        for name in ("annotated.h5ad", "audit.json", "cells.tsv", "ranked_markers.tsv"):
            item = files[name]
            if self._disk_path(item["relative"]).parent != folder:
                raise ValueError("粗分析产物未绑定同一归档。")
            if verify and not self._verify_artifact(item):
                raise ValueError("粗分析产物缺失或已变化。")
        return {"id": entry["id"], "sha256": entry["sha256"], "path": folder}

    def register_annotation(self, run_id, source_id, destination, summary, evidence_sha256, note):
        """Index a separately saved manual annotation and preserve all earlier artifacts."""
        destination = Path(destination).resolve()
        expected = self._disk_path(Path("fine") / source_id / "a")
        if destination.parent != expected or not _IDENTIFIER.fullmatch(destination.name):
            raise ValueError("精细注释须另存到本任务的新归档。")
        items = self._discover_artifacts("annotation", destination)
        names = {item["name"] for item in items}
        if not {"audit.json", "annotated.h5ad", "manual_annotations.tsv", "bioharness_annotation.json"} <= names:
            raise ValueError("精细注释归档缺少可核验文件。")
        with self.store.connection(write=True) as conn:
            run = self.store.run(conn, run_id)
            current = self._coarse_annotation_artifacts(run)
            if not current or current["annotated.h5ad"]["id"] != source_id:
                raise ValueError("当前粗分析版本已切换。请重新核对精细注释。")
            value = run.get("annotation") or {"source_artifact_id": source_id, "archives": []}
            if value["source_artifact_id"] != source_id:
                raise ValueError("精细注释归档与当前粗分析版本不一致。")
            value["archives"].append({"id": destination.name, "created_at": _now(), "evidence_sha256": evidence_sha256,
                                      "summary": summary, "artifacts": items})
            run["annotation"] = value
            self._event(run, "annotation_saved", "已另存人工确认的精细注释。", "annotation")
            self._checkpoint(conn, run, "annotation_saved", note, "annotation")
            return self._read(conn, run_id)

    def artifacts(self, run_id, version=None):
        with self.store.connection() as conn:
            run = self.store.run(conn, run_id) if version is None else self.store.snapshot(conn, run_id, version)
        return [{**self._visible_artifact(item), "valid": self._verify_artifact(item)}
                for item in self._artifact_items(run)]

    @staticmethod
    def _visible_artifact(item):
        return {key: value for key, value in item.items() if key != "relative"}

    def artifact_path(self, run_id, artifact_id):
        with self.store.connection() as conn:
            run = self.store.run(conn, run_id)
            item = next((item for item in self._artifact_items(run) if item["id"] == artifact_id), None)
            for record in reversed(self.store.versions(conn, run_id)) if item is None else ():
                prior = self.store.snapshot(conn, run_id, record["id"])
                item = next((item for item in self._artifact_items(prior) if item["id"] == artifact_id), None)
                if item is not None:
                    break
        if item is None or not self._verify_artifact(item):
            raise KeyError("归档文件缺失或完整性校验未通过。")
        return self._disk_path(item["relative"])
