"""FastAPI entry point for the local BioHarness workbench."""

import asyncio
from concurrent.futures import ThreadPoolExecutor
from contextlib import asynccontextmanager
import json
import logging
import mimetypes
import os
from pathlib import Path, PurePosixPath
import re
import shutil
import subprocess
import threading
from tempfile import TemporaryDirectory
from typing import Literal

from fastapi import FastAPI, HTTPException, Request
from fastapi.exception_handlers import http_exception_handler
from fastapi.exceptions import RequestValidationError
from fastapi.responses import FileResponse, JSONResponse, StreamingResponse
from fastapi.staticfiles import StaticFiles
from pydantic import BaseModel, ConfigDict, Field, SecretStr
from starlette.datastructures import UploadFile
from starlette.middleware.trustedhost import TrustedHostMiddleware

from .annotation_service import AnnotationService
from .engine import Harness, RunDeletionConflict
from .policy import ReviewPolicy
from .review_assistant import DEFAULT_BASE, DEFAULT_MODEL, ReviewError, check_model, respond
from .skills import evidence_catalog
from .workspace_chat import chat_turn
from . import cell_analysis, cohort, pseudobulk
from .local_engines import omics_python, r_env
from .cell_planner import chat_plan
from . import task_plan, windows_model


ROOT = Path(__file__).resolve().parents[1]
APP_VERSION = '0.1.10'
LOGGER = logging.getLogger('bioharness')
MAX_FILES = 192
MAX_FILE_BYTES = 512 * 1024 * 1024
MAX_UPLOAD_BYTES = 1024 * 1024 * 1024
RUN_ACTIONS = {'advance', 'pause', 'resume', 'approve', 'revise', 'rollback', 'replay'}
TOKEN = re.compile(r'[A-Za-z0-9_-]{1,72}\Z')


def state_directory():
    explicit = os.environ.get('BIOHARNESS_STATE')
    if explicit:
        return Path(explicit).expanduser().resolve()
    return (Path(os.environ.get('LOCALAPPDATA', Path.home() / '.local' / 'state')) / 'BioHarness').resolve()


class Payload(BaseModel):
    model_config = ConfigDict(extra='forbid')


class NewRun(Payload):
    title: str = Field(default='', max_length=120)
    question: str = Field(default='', max_length=5000)
    files: list[str] = Field(default_factory=list, max_length=MAX_FILES)
    options: dict = Field(default_factory=dict)


class Action(Payload):
    action: str
    stage: str | None = None
    note: str = Field(default='', max_length=1500)
    patch: dict | None = None
    version: str | int | None = None


class ModelConfig(Payload):
    api_key: SecretStr = Field(default=SecretStr(''))
    base_url: str = Field(default=DEFAULT_BASE, max_length=300)
    model: str = Field(default=DEFAULT_MODEL, max_length=64)


class Ask(ModelConfig):
    question: str = Field(default='审查当前阶段的证据和缺项。', max_length=1500)


class DialogueEntry(Payload):
    role: Literal['user', 'assistant']
    text: str = Field(min_length=1, max_length=1500)


class ChatRequest(Ask):
    history: list[DialogueEntry] = Field(default_factory=list, max_length=8)
    allow_model_plan: bool = False


class AnnotationContext(Payload):
    tissue: str = Field(default='', max_length=160)
    disease: str = Field(default='', max_length=160)
    accession: str = Field(default='', max_length=20)
    samples: list[str] = Field(default_factory=list, max_length=400)
    refresh: bool = False
    min_support: int = Field(default=2, ge=2, le=10, strict=True)
    min_delta: int = Field(default=10, ge=0, le=95, strict=True)
    use_panel: bool = True


class AnnotationDraft(ModelConfig):
    evidence_sha256: str = Field(pattern=r'^[a-f0-9]{64}$')
    clusters: list[str] | None = Field(default=None, min_length=1, max_length=12)


class AnnotationRow(Payload):
    cluster: str = Field(max_length=64)
    cell_type: str = Field(max_length=180)
    cell_subtype: str = Field(default='', max_length=180)
    evidence_ids: list[str] = Field(default_factory=list, max_length=160)
    reference_ids: list[str] = Field(default_factory=list, max_length=96)
    review_note: str = Field(default='', max_length=1500)
    reviewed: bool = False


class AnnotationSave(Payload):
    evidence_sha256: str = Field(pattern=r'^[a-f0-9]{64}$')
    rows: list[AnnotationRow] = Field(min_length=1, max_length=768)
    note: str = Field(default='', max_length=2000)


class Feedback(Payload):
    run_id: str | None = None
    text: str = Field(min_length=1, max_length=3000)
    category: str | None = None


class AnnotationProgress(AnnotationSave):
    revision: str = Field(default='', max_length=32)


class Approval(Payload):
    note: str = Field(default='', max_length=1500)


class Version(Payload):
    version: int = Field(ge=1)


def _name(value):
    name = str(value or '').replace('\\', '/').strip()
    parts = name.split('/')
    if (not name or len(name) > 250 or len(parts) > 16 or any(part in ('', '.', '..') for part in parts)
            or any(char in name for char in ':\x00<>|?*') or any(ord(char) < 32 for char in name)):
        raise HTTPException(400, '附件路径无效。请使用普通文件名和相对文件夹。')
    return '/'.join(parts)


def _kind(name):
    leaf = name.lower()
    if leaf.endswith('.h5'):
        return 'h5'
    if leaf.endswith('.h5ad'):
        return 'h5ad'
    if leaf.endswith('.mtx') or leaf.endswith('.mtx.gz'):
        return 'matrix'
    if leaf.endswith(('barcodes.tsv', 'barcodes.tsv.gz')):
        return 'barcodes'
    if leaf.endswith(('features.tsv', 'features.tsv.gz', 'genes.tsv', 'genes.tsv.gz')):
        return 'features'
    if leaf.endswith(('.txt', '.md', '.csv', '.tsv', '.pdf', '.docx', '.xlsx')):
        return 'context'
    raise HTTPException(415, '请上传 H5、H5AD、10x 三件套或受支持的资料文件。')


def _record_view(run):
    if run is None:
        raise HTTPException(404, '任务不存在。')
    run = dict(run)

    def expose(records):
        result = []
        for row in records or []:
            if not isinstance(row, dict):
                continue
            row = dict(row)
            identifier = row.get('id')
            if isinstance(identifier, str) and TOKEN.fullmatch(identifier):
                row['url'] = f'/api/runs/{run["id"]}/artifact?path={identifier}'
            result.append(row)
        return result

    run['artifacts'] = expose(run.get('artifacts'))
    run['stages'] = [{**row, 'artifacts': expose(row.get('artifacts'))} for row in (run.get('stages') or [])]
    return run


def create_app(data_root=None, engine=None):
    root = Path(data_root or state_directory()).resolve()
    flow = engine or Harness(root)
    annotations = AnnotationService(flow)
    jobs = cell_analysis.CellJobs(flow)
    policy = ReviewPolicy(root)
    pool = ThreadPoolExecutor(max_workers=1, thread_name_prefix='workflow')

    @asynccontextmanager
    async def lifecycle(_app):
        yield
        jobs.close()
        pool.shutdown(wait=True, cancel_futures=True)

    app = FastAPI(title='BioHarness', version=APP_VERSION, lifespan=lifecycle)
    app.add_middleware(TrustedHostMiddleware, allowed_hosts=['localhost', '127.0.0.1', '[::1]', 'testserver'])
    app.state.engine = flow
    cell_analysis.register(app, flow, jobs)
    cohort.register(app, flow, jobs)
    pseudobulk.register(app, flow, jobs)
    task_plan.register(app, flow, jobs)

    def credentials(data):
        if data.api_key.get_secret_value()!=windows_model.SLOT:
            return data
        if data.base_url.strip().rstrip('/') not in (DEFAULT_BASE,DEFAULT_BASE+'/v1'):
            raise HTTPException(400,'本机 DeepSeek 密钥仅可用于官方 DeepSeek 接口。')
        _,key=windows_model.read(root)
        return data.model_copy(update={'api_key':SecretStr(key),'base_url':DEFAULT_BASE})

    @app.get('/api/models/local')
    def local_provider():
        return windows_model.info(root)

    @app.post('/api/models/local')
    def save_provider(data:ModelConfig):
        if data.base_url.strip().rstrip('/') not in (DEFAULT_BASE,DEFAULT_BASE+'/v1'):
            raise HTTPException(400,'仅可将 DeepSeek 官方接口密钥保存在本机。')
        windows_model.save(root,credentials(data).api_key.get_secret_value().strip(),data.model)
        return windows_model.info(root)

    @app.delete('/api/models/local')
    def clear_provider():
        windows_model.path(root).unlink(missing_ok=True)
        return {'saved':False}

    @app.post('/api/runs/{run_id}/tools/{job_id}/review')
    def review_cells(run_id: str, job_id: str, data: ModelConfig):
        return cell_analysis.review_job(jobs.get(run_id,job_id), credentials(data))

    app.state.policy = policy

    @app.exception_handler(RequestValidationError)
    async def invalid(_request, _error):
        return JSONResponse({'detail': '请求格式无效，请核对参数与资料。'}, status_code=422)

    @app.exception_handler(KeyError)
    async def missing(_request, _error):
        return JSONResponse({'detail': '任务、产物或版本不存在。'}, status_code=404)

    @app.exception_handler(ValueError)
    async def conflict(request, error):
        return await http_exception_handler(request, HTTPException(400, str(error)))

    @app.middleware('http')
    async def local_origin(request, call_next):
        if request.method not in {'GET', 'HEAD', 'OPTIONS'}:
            origin = request.headers.get('origin')
            if origin and origin not in {f'{request.url.scheme}://{request.url.netloc}', 'http://localhost:5173',
                                         'http://127.0.0.1:5173'}:
                return JSONResponse({'detail': '请从本地工作台提交此操作。'}, status_code=403)
        response = await call_next(request)
        response.headers['X-Content-Type-Options'] = 'nosniff'
        response.headers['Cache-Control'] = 'no-store'
        return response

    def submit(run_id):
        def execute():
            try:
                current = flow.advance(run_id)
                for _ in range(8):
                    annotations.prepare_requested(current)
                    if current['status'] != 'ready':
                        break
                    current = flow.advance(run_id)
            except (KeyError, ValueError) as exc:
                LOGGER.info('Advance request skipped for %s: %s', run_id, type(exc).__name__)
            except Exception:
                LOGGER.exception('Background run failed for %s', run_id)
        pool.submit(execute)

    @app.get('/api/health')
    def health():
        response = {'status': 'ok', 'application': 'BioHarness', 'version': APP_VERSION,
                    'demo_available': (ROOT / 'examples/pbmc3k_mex').is_dir(), 'model_mode': 'optional',
                    'rna_available': flow.runner.is_file() and flow.python.is_file()}
        state_id = os.environ.get('BIOHARNESS_HOST_STATE_ID', '')
        if re.fullmatch(r'[a-f0-9]{64}', state_id):
            response['host_state_id'] = state_id
        return response

    @app.get('/api/runs')
    def list_runs():
        return {'runs': [_record_view(run) for run in flow.list_runs()]}

    @app.get('/api/runs/{run_id}')
    def get_run(run_id: str):
        return _record_view(flow.get(run_id))

    @app.delete('/api/runs/{run_id}')
    def delete_run(run_id: str):
        try:
            with jobs.lock:
                if any(rid == run_id for rid, _ in jobs.live):
                    raise HTTPException(409, '选群分析仍在计算，请先取消或等计算完成后再删除。')
                return annotations.delete_run(run_id)
        except RunDeletionConflict as error:
            raise HTTPException(409, str(error)) from None

    @app.post('/api/methods/import')
    async def import_paper(request:Request):
        from .method_library import _directory
        from hashlib import sha256
        length=request.headers.get('content-length','')
        if not length.isdigit() or int(length)>13*1024*1024:
            raise HTTPException(413,'单篇 PDF 上限 12 MiB。')
        async with request.form(max_files=1,max_fields=0) as form:
            doc=form.get('file')
            if not isinstance(doc,UploadFile):
                raise HTTPException(422,'请选择一个文献文件。')
            suffix=Path(doc.filename or '').suffix.lower()
            cap=12*1024*1024 if suffix=='.pdf' else 256*1024
            if suffix not in ('.pdf','.txt','.md') or not doc.size or doc.size>cap:
                raise HTTPException(422,'PDF 上限 12 MiB，UTF-8 文本文献上限 256 KiB。')
            raw=await doc.read(cap+1)
            if suffix=='.pdf':
                if not raw.startswith(b'%PDF-'):
                    raise HTTPException(422,'文件缺少 PDF 标头。')
            else:
                try:
                    valid=raw.decode('utf-8-sig').strip() and b'\0' not in raw
                except UnicodeError:
                    valid=False
                if not valid:
                    raise HTTPException(422,'请使用有效 UTF-8 文本。')
        digest=sha256(raw).hexdigest()
        directory=_directory(root)
        directory.mkdir(exist_ok=True,parents=True)
        name='paper-'+digest[:24]+suffix
        dest=directory/name
        if dest.exists() or dest.is_symlink():
            if dest.is_symlink() or not dest.is_file() or dest.stat().st_size!=len(raw) or sha256(dest.read_bytes()).hexdigest()!=digest:
                raise HTTPException(409,'文件标识冲突，请检查本机方法库目录。')
            return {'new':False,'name':name}
        try:
            with dest.open('xb') as f:
                f.write(raw)
        except FileExistsError:
            raise HTTPException(409,'文献已在写入。') from None
        return {'new':True,'name':name}

    probe_lock=threading.Lock()

    @app.post('/api/omics/analysis')
    @app.post('/api/omics/probe')
    async def probe_omics(request: Request):
        compute=request.url.path.endswith('/analysis')
        length=request.headers.get('content-length','')
        if not length.isdigit() or int(length)>MAX_UPLOAD_BYTES:
            raise HTTPException(413,'预检每次至多 1 GiB。')
        if not probe_lock.acquire(blocking=False):
            raise HTTPException(409,'已有多组学预检在运行，请稍后再试。')
        try:
            inbox=root/'inbox'
            inbox.mkdir(parents=True,exist_ok=True)
            async with request.form(max_files=2,max_fields=1) as form:
                options={}
                if compute:
                    raw=form.get('options','')
                    if not isinstance(raw,str) or len(raw.encode())>16384:
                        raise HTTPException(422,'分析参数过长或格式错误。')
                    try:
                        options=json.loads(raw)
                    except (ValueError,RecursionError):
                        raise HTTPException(422,'请检查分析参数。') from None
                    if not isinstance(options,dict) or not isinstance(options.get('engine','native'),str) or options.get('confirmed') is not True:
                        raise HTTPException(422,'请确认配对与分组信息。')
                files=form.getlist('files')
                if not 1<=len(files)<=2 or any(not isinstance(f,UploadFile) or
                      not f.size or f.size>MAX_FILE_BYTES or Path(f.filename or '').suffix.lower()
                      not in {'.h5','.h5ad','.tsv','.txt','.csv'} for f in files):
                    raise HTTPException(422,'请选择 1 至 2 个支持的文件，每份不超过 512 MiB。')
                def analyze():
                    with TemporaryDirectory(dir=inbox,prefix='probe-') as temp:
                        items=[]
                        for i,f in enumerate(files):
                            suffix=Path(f.filename).suffix.lower()
                            path=Path(temp)/(str(i)+suffix)
                            with path.open('xb') as out:
                                shutil.copyfileobj(f.file,out,length=1024*1024)
                            items.append(dict(name=path.name,path=str(path)))
                        if len(items)==2 and files[0].size==files[1].size:
                            from .engine import _sha
                            if _sha(Path(items[0]['path']))==_sha(Path(items[1]['path'])):
                                raise ValueError('两份文件内容完全相同，请检查配对。')
                        try:
                            engine=options.get('engine','native')
                            script='omics_analysis.py' if compute else 'omics_probe.py'
                            environment=dict(os.environ,**r_env({'seurat':'Seurat','msstats':'MSstats'}.get(engine)))
                            python=omics_python(flow.python,engine,root)
                            proc=subprocess.run([str(python),'-B','-X','utf8',str(ROOT/'backend'/script)],
                                input=json.dumps({'files':items,'options':options},ensure_ascii=False).encode(),
                                capture_output=True,timeout=180 if compute else 75,env=environment,
                                creationflags=getattr(subprocess,'CREATE_NO_WINDOW',0))
                            if proc.returncode or not 0<len(proc.stdout)<(12*1024*1024 if compute else 500_000):
                                raise ValueError()
                            result=json.loads(proc.stdout)
                        except subprocess.TimeoutExpired:
                            if compute:
                                raise ValueError('本机分析超过 180 秒，已停止。请缩小输入规模。') from None
                            raise ValueError('预检超过 75 秒，已停止。建议先检查更小的样例。') from None
                        except (ValueError,OSError):
                            if compute:
                                raise ValueError('计算引擎启动失败，请核对安装环境。') from None
                            raise ValueError('预检环境未能读取数据，请检查文件结构和本机运行环境。') from None
                        if not result.get('ok'):
                            raise ValueError(result.get('detail','预检失败。'))
                        return result
                return await asyncio.to_thread(analyze)
        finally:
            probe_lock.release()

    @app.delete('/api/uploads')
    def discard_uploads(data:NewRun):
        return flow.discard_uploads(data.files)

    @app.post('/api/uploads')
    async def upload(request: Request):
        length = request.headers.get('content-length', '')
        if not length.isdigit() or int(length) > MAX_UPLOAD_BYTES:
            raise HTTPException(413, '单次上传需要可核对的大小，最多 1 GiB。')
        temporary = root / 'inbox'
        temporary.mkdir(parents=True, exist_ok=True)
        async with request.form(max_files=MAX_FILES, max_fields=4) as form:
            files = form.getlist('files')
            if not files or any(not isinstance(item, UploadFile) for item in files):
                raise HTTPException(400, '请选择要上传的文件。')
            paths = form.get('paths')
            if paths is None:
                paths = [item.filename for item in files]
            else:
                paths = json.loads(str(paths))
                if not isinstance(paths, list) or len(paths) != len(files) or any(type(path) is not str for path in paths):
                    raise HTTPException(400, '文件夹路径与本次上传文件数量不一致。')
            safe = [_name(path) for path in paths]
            kinds = [_kind(name) for name in safe]
            if len({name.casefold() for name in safe}) != len(safe):
                raise HTTPException(400, '同一次上传存在重复文件路径。')
            if any(item.size is None or not 0 < item.size <= MAX_FILE_BYTES for item in files):
                raise HTTPException(413, '文件为空或超过单文件 512 MiB 限制。')

            def stage_files():
                with TemporaryDirectory(dir=temporary, prefix='upload-') as directory:
                    staged = []
                    try:
                        for index, (item, name, kind) in enumerate(zip(files, safe, kinds, strict=True)):
                            raw = Path(directory) / str(index)
                            with raw.open('xb') as out:
                                shutil.copyfileobj(item.file, out, length=1024 * 1024)
                            staged.append(flow.register_upload(raw, name=PurePosixPath(name).name, kind=kind,
                                                               relative_path=name))
                    except Exception:
                        if staged:
                            flow.discard_uploads([f['id'] for f in staged])
                        raise
                    return staged

            return {'files': await asyncio.to_thread(stage_files)}

    @app.post('/api/runs')
    def new_run(data: NewRun):
        title = data.title.strip() or data.question.strip().split('\n', 1)[0] or '单细胞 RNA 分析'
        run = flow.create(title[:100], data.question, data.files, data.options)
        submit(run['id'])
        return _record_view(run)

    @app.post('/api/runs/demo')
    def demo_run():
        folder = ROOT / 'examples/pbmc3k_mex'
        files = []
        for name in ('matrix.mtx.gz', 'features.tsv.gz', 'barcodes.tsv.gz'):
            source = folder / name
            if not source.is_file():
                raise HTTPException(503, '公开 PBMC 三件套目前未就绪。')
            files.append(flow.register_upload(source, name=name, kind=_kind(name), relative_path=name)['id'])
        run = flow.create('公开 PBMC3k · RNA 验证', '检查单细胞数据，生成参数出处、聚类和质量审查。', files,
                          {'approve_plan': True, 'params': {'annotation_profile': 'pbmc'}})
        submit(run['id'])
        return _record_view(run)

    @app.post('/api/runs/{run_id}/action')
    def action(run_id: str, data: Action):
        operation = data.action
        if operation not in RUN_ACTIONS:
            raise HTTPException(400, '不支持此任务操作。')
        current = flow.get(run_id)
        if not current:
            raise HTTPException(404, '任务不存在。')
        if operation == 'advance':
            if current['status'] != 'ready':
                raise HTTPException(409, '当前任务需要完成正在运行的阶段或等待指定审批。')
            submit(run_id)
            return _record_view(current)
        if operation in ('pause', 'resume'):
            result = getattr(flow, operation)(run_id)
        elif operation == 'approve':
            stage = data.stage or current.get('stage')
            if not isinstance(stage, str):
                raise HTTPException(400, '请选择要确认的阶段。')
            result = flow.approve(run_id, stage, data.note, data.patch)
        elif operation == 'revise':
            result = flow.revise(run_id, data.stage, data.patch, data.note)
        elif operation == 'rollback':
            if data.version is None:
                raise HTTPException(400, '请选择要恢复的版本。')
            result = flow.rollback(run_id, data.version, data.note)
        else:
            result = flow.replay(run_id, data.stage, data.note)
        if operation in ('approve', 'resume', 'replay') and result['status'] == 'ready':
            submit(run_id)
        return _record_view(result)

    @app.get('/api/runs/{run_id}/artifact')
    def get_artifact(run_id: str, path: str):
        if not TOKEN.fullmatch(path):
            raise HTTPException(404, '无法核对归档产物。')
        artifact = flow.artifact_path(run_id, path)
        mime = mimetypes.guess_type(artifact.name)[0] or 'application/octet-stream'
        if mime == 'text/html':
            return FileResponse(artifact, media_type=mime, headers={'Content-Security-Policy': "sandbox; default-src 'none'; style-src 'unsafe-inline'"})
        return FileResponse(artifact, media_type=mime, filename=artifact.name,
                            content_disposition_type='inline' if mime in ('image/png', 'text/plain') else 'attachment')

    @app.get('/api/runs/{run_id}/events')
    def traces(run_id: str, after: int = -1):
        if not flow.get(run_id):
            raise HTTPException(404, '任务不存在。')

        async def stream():
            sent = max(0, after + 1)
            for _ in range(45):
                current = await asyncio.to_thread(flow.get, run_id)
                events = current.get('events') or []
                if len(events) > sent:
                    for index in range(sent, len(events)):
                        yield f'id: {index}\ndata: {json.dumps(events[index], ensure_ascii=False)}\n\n'
                    sent = len(events)
                elif current['status'] in {'complete', 'failed', 'paused', 'awaiting_approval'}:
                    break
                else:
                    yield ': waiting\n\n'
                await asyncio.sleep(1)

        return StreamingResponse(stream(), media_type='text/event-stream')

    def assistant(run_id, data, *, record=False):
        data=credentials(data)
        current = flow.get(run_id)
        if not current:
            raise HTTPException(404, '任务不存在。')
        try:
            output = respond(current, evidence_catalog(), policy.snapshot(), data.question,
                             api_key=data.api_key.get_secret_value(), base_url=data.base_url, model=data.model)
        except ReviewError as error:
            raise HTTPException(422, str(error)) from None
        if record:
            summary = {'mode': output['mode'], 'source_ids': output['source_ids'],
                       'policy_version': output['policy_version'], 'reply': output['reply']}
            flow.record_advisory(run_id, summary, stage='review', provider=data.model if output['mode'] == 'model' else 'local')
        return output

    @app.post('/api/runs/{run_id}/chat')
    def chat(run_id: str, data: ChatRequest):
        data=credentials(data)
        current = flow.get(run_id)
        if not current:
            raise HTTPException(404, '任务不存在。')
        question = data.question.strip()
        if not question:
            raise HTTPException(422, '请输入需要检查的问题。')
        plan = task_plan.chat(flow, current, question, data, jobs) or chat_plan(flow, current, question, data, jobs)
        if plan:
            return plan
        return chat_turn(flow, run_id, current, evidence_catalog(), question,
                         history=[entry.model_dump() for entry in data.history],
                         api_key=data.api_key.get_secret_value(), base_url=data.base_url,
                         model=data.model, allow_model_plan=data.allow_model_plan, annotations=annotations)

    @app.post('/api/runs/{run_id}/review')
    def review(run_id: str, data: Ask):
        return assistant(run_id, data, record=True)

    @app.get('/api/runs/{run_id}/annotation')
    def annotation_status(run_id: str):
        return annotations.get(run_id)

    @app.post('/api/runs/{run_id}/annotation/prepare')
    def annotation_prepare(run_id: str, data: AnnotationContext):
        return annotations.prepare(run_id, **data.model_dump())

    @app.post('/api/runs/{run_id}/annotation/suggest')
    def annotation_suggest(run_id: str, data: AnnotationDraft):
        data=credentials(data)
        return annotations.suggest(run_id, **data.model_dump(exclude={'api_key'}),
                                   api_key=data.api_key.get_secret_value())

    @app.post('/api/runs/{run_id}/annotation/save')
    def annotation_save(run_id: str, data: AnnotationSave):
        return annotations.save(run_id, **data.model_dump())

    @app.post('/api/runs/{run_id}/annotation/progress')
    def annotation_progress(run_id: str, data: AnnotationProgress):
        return annotations.save_progress(run_id, **data.model_dump())

    @app.get('/api/evidence')
    def sources():
        return evidence_catalog()

    @app.post('/api/models/check')
    def model_check(data: ModelConfig):
        data=credentials(data)
        try:
            return check_model(data.base_url, data.model, data.api_key.get_secret_value())
        except ReviewError as error:
            raise HTTPException(422, str(error)) from None

    @app.get('/api/feedback')
    def feedback():
        return policy.list()

    @app.post('/api/feedback')
    def add_feedback(data: Feedback):
        return policy.add(data.text, data.run_id, data.category)

    @app.post('/api/feedback/{issue_id}/approve')
    def approve_feedback(issue_id: str, data: Approval):
        return policy.approve(issue_id, data.note)

    @app.post('/api/policy/rollback')
    def rollback_policy(data: Version):
        return policy.rollback(data.version)

    assets = ROOT / 'frontend' / 'dist'
    if (assets / 'index.html').is_file():
        app.mount('/', StaticFiles(directory=assets, html=True), name='workbench')
    return app
