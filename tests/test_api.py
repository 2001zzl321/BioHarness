"""Run policy, upload, model guard and optional genuine RNA end-to-end checks."""

import io
import json
import os
from pathlib import Path
import time
from urllib.error import HTTPError
from zipfile import ZipFile

from fastapi.testclient import TestClient
import pytest

from backend.app import ROOT, create_app
from backend.attachments import preview
from backend import review_assistant
from backend.review_assistant import ReviewError, _validate, evidence
from backend.skills import evidence_catalog


def test_review_rejects_unknown_references_and_numbers():
    cards = evidence({'stages': [{'id': 'verify', 'title': '输入', 'result': {'n_cells': 2753, 'status': 'PASS'}}]},
                     evidence_catalog())
    ids = {item['id'] for item in cards}
    assert 'paper.scanpy_pbmc3k' in ids and 'gate.verify' in ids
    statement = {'text': '输入有2753个细胞。', 'source_ids': ['run.verify']}
    assert _validate({'findings': [statement], 'missing': []}, cards)
    with pytest.raises(ReviewError):
        _validate({'findings': [{**statement, 'text': '输入有9999个细胞。'}], 'missing': []}, cards)
    with pytest.raises(ReviewError):
        _validate({'findings': [{**statement, 'source_ids': ['paper.invented']}], 'missing': []}, cards)


def test_models_detect_authentication_and_selection_without_returning_credentials(tmp_path, monkeypatch):
    key = 'test-provider-key-123'
    responses = [io.BytesIO(b'{"data":[{"id":"deepseek-flash"}]}'),
                 io.BytesIO(b'{"data":[{"id":"deepseek-flash"}]}'),
                 HTTPError('https://api.deepseek.com/models', 401, key, {}, None)]

    class ModelEndpoint:
        def open(self, request, *, timeout):
            assert request.full_url == 'https://api.deepseek.com/models'
            assert request.get_header('Authorization') == f'Bearer {key}'
            assert timeout == 16
            reply = responses.pop(0)
            if isinstance(reply, HTTPError):
                raise reply
            return reply

    monkeypatch.setattr(review_assistant, 'build_opener', lambda *_: ModelEndpoint())
    with TestClient(create_app(tmp_path)) as client:
        ready = client.post('/api/models/check', json={'api_key': key})
        assert ready.json()['model_available'] is True
        missing = client.post('/api/models/check', json={'api_key': key, 'model': 'missing-model'})
        assert missing.json()['model_available'] is False and missing.json()['authenticated'] is True
        rejected = client.post('/api/models/check', json={'api_key': key})
        assert rejected.status_code == 422 and 'HTTP 401' in rejected.json()['detail']
        unsafe = client.post('/api/models/check', json={'api_key': key, 'base_url': 'http://127.0.0.1'})
        assert unsafe.status_code == 422
        assert all(key not in reply.text for reply in [ready, missing, rejected, unsafe])


def test_feedback_approval_and_restore(tmp_path):
    with TestClient(create_app(tmp_path)) as client:
        added = client.post('/api/feedback', json={'text': '参数阈值需要附论文与标明证据范围。'}).json()
        item = added['items'][0]
        assert item['category'] == 'parameters' and added['policy']['rules'] == {}
        approved = client.post(f"/api/feedback/{item['id']}/approve", json={'note': '确认'}).json()
        assert approved['policy']['version'] == 2
        assert 'parameters' in approved['policy']['rules']
        restored = client.post('/api/policy/rollback', json={'version': 1}).json()
        assert restored['policy']['version'] == 3 and restored['policy']['rules'] == {}


def test_local_attachment_and_unsafe_upload(tmp_path):
    with TestClient(create_app(tmp_path)) as client:
        file = ('files', ('matrix.mtx.gz', io.BytesIO(b'test'), 'application/octet-stream'))
        bad = client.post('/api/uploads', files=[file], data={'paths': '["../matrix.mtx.gz"]'})
        assert bad.status_code == 400
        external = client.post('/api/feedback', headers={'origin': 'https://example.org'}, json={'text': 'test'})
        assert external.status_code == 403
    docx = tmp_path / 'method.docx'
    with ZipFile(docx, 'w') as archive:
        archive.writestr('word/document.xml', '<w:document xmlns:w="urn:test"><w:p><w:t>参考文档</w:t></w:p></w:document>')
    assert preview(docx, 'method.docx')['preview'] == '参考文档'


def until(client, run_id, predicate, timeout=90):
    deadline = time.monotonic() + timeout
    while time.monotonic() < deadline:
        run = client.get(f'/api/runs/{run_id}').json()
        if predicate(run):
            return run
        if run['status'] == 'failed':
            pytest.fail(f"Worker failed: {run['stage']}, {run['stages'][-1].get('error')}")
        time.sleep(0.25)
    pytest.fail('Timed out waiting for task progress')


@pytest.mark.skipif(not os.getenv('BIOHARNESS_RNA_RUNNER'), reason='Requires explicitly configured Cell Workbench RNA runtime')
def test_real_public_rna_and_version(tmp_path):
    with TestClient(create_app(tmp_path)) as client:
        folder = ROOT / 'examples/pbmc3k_mex'
        paths = ['Public library/' + name for name in ('matrix.mtx.gz', 'features.tsv.gz', 'barcodes.tsv.gz')]
        files = [('files', (Path(name).name, (folder / Path(name).name).read_bytes(), 'application/octet-stream')) for name in paths]
        with_context = files + [('files', ('research-notes.md', '这是一份公开示例。'.encode(), 'text/plain'))]
        sent = client.post('/api/uploads', files=with_context, data={'paths': json.dumps(paths + ['notes/research-notes.md'])})
        assert sent.status_code == 200, sent.text
        incoming = sent.json()['files']
        assert len(incoming) == 4 and incoming[0]['relative_path'].startswith('Public library/')
        created = client.post('/api/runs', json={'question': '公开示例，核对质控与归档。',
                              'files': [item['id'] for item in incoming],
                              'options': {'approve_plan': True, 'params': {'annotation_profile': 'pbmc'}}})
        assert created.status_code == 200, created.text
        run_id = created.json()['id']
        action = f'/api/runs/{run_id}/action'
        planned = until(client, run_id, lambda run: run['status'] == 'awaiting_approval' and run['stage'] == 'plan')
        assert planned['stages'][0]['result']['attachments'][0]['preview'] == '这是一份公开示例。'
        assert client.post(action, json={'action': 'approve', 'stage': 'plan'}).status_code == 200
        # Cold Windows scientific starts may take longer than 90 seconds.
        scored = until(client, run_id, lambda run: run['status'] == 'awaiting_approval' and run['stage'] == 'review', timeout=240)
        qc = next(row['result'] for row in scored['stages'] if row['id'] == 'review')
        assert (qc['n_cells_input'], qc['n_cells_kept'], qc['n_clusters'], qc['n_unknown']) == (2753, 2680, 10, 396)
        advice = client.post(f'/api/runs/{run_id}/review', json={'question': '审查可用证据'}).json()
        assert advice['mode'] == 'local' and 'run.review' in advice['source_ids']
        assert client.post(action, json={'action': 'approve', 'stage': 'review'}).status_code == 200
        finished = until(client, run_id, lambda run: run['status'] == 'complete')
        report = next(row for row in finished['artifacts'] if row['name'] == 'bioharness_report.html')
        response = client.get(report['url'])
        assert response.status_code == 200 and 'sandbox' in response.headers['content-security-policy']
        revision = client.post(action, json={'action': 'revise', 'stage': 'plan', 'patch': {'max_mt_pct': 6}, 'note': 'sensitivity'}).json()
        assert revision['stage'] == 'plan' and revision['stages'][0]['status'] == 'complete'
        restored = client.post(action, json={'action': 'rollback', 'version': finished['version']}).json()
        assert restored['status'] == 'complete' and client.get(report['url']).status_code == 200
