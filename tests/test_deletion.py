from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import sqlite3
from threading import Event
from uuid import uuid4

import pytest
from fastapi.testclient import TestClient

from backend.annotation_service import AnnotationService
from backend.app import create_app
from backend.engine import Harness, RunDeletionConflict
from backend.policy import ReviewPolicy


def store_product(root, folder, name):
    product = root / folder / name
    product.parent.mkdir(parents=True, exist_ok=True)
    product.write_text('fixture', encoding='utf-8')
    return product


def test_delete_cleans_run_versions_and_exclusive_input_copies(tmp_path):
    root = tmp_path / 'state'
    flow = Harness(root)
    policy = ReviewPolicy(root)
    original = store_product(tmp_path, 'outside', 'matrix.h5')
    shared = flow.register_upload(original)['id']
    own = flow.register_upload(original)['id']
    run_id = flow.create('目标任务', files=[shared, own])['id']
    other_id = flow.create('共用附件的其他任务', files=[shared])['id']
    old_id, current_id = uuid4().hex, uuid4().hex
    derived = [store_product(root, Path('fine') / identifier, 'preview.json') for identifier in (old_id, current_id)]
    result = store_product(root, Path('runs') / run_id / 'attempts', 'audit.json')
    retained_result = store_product(root, Path('runs') / other_id / 'attempts', 'report.html')
    with flow.store.connection(write=True) as conn:
        run = flow.store.run(conn, run_id)
        for identifier in (old_id, current_id):
            flow._stage(run, 'rna')['artifacts'] = [{'id': identifier, 'name': 'annotated.h5ad'}]
            flow._checkpoint(conn, run, 'test_archive')
    for linked_run in (run_id, other_id, None):
        policy.add('这是不同任务的质控记录。', linked_run)

    with TestClient(create_app(root, engine=flow)) as client:
        url = f'/api/runs/{run_id}'
        assert client.delete(url, headers={'origin': 'https://example.org'}).status_code == 403
        response = client.delete(url)
        assert response.status_code == 200
        assert client.get(url).status_code == 404
        assert client.get(f'/api/runs/{other_id}').status_code == 200
        receipt = response.json()

    assert receipt == {'id': run_id, 'deleted': True, 'removed_uploads': 1, 'shared_uploads': 1,
                       'cleanup_pending': False}
    assert [row['id'] for row in flow.list_runs()] == [other_id]
    assert {row['run_id'] for row in policy.list()['items']} == {other_id, None}
    assert all(not file.exists() for file in [result, *derived])
    assert all(file.is_file() for file in (original, retained_result))
    assert not (root / 'uploads' / own).exists()
    assert (root / 'uploads' / shared).is_dir()
    with flow.store.connection() as conn:
        assert not flow.store.versions(conn, run_id)
        assert not flow.store.pending_deletions(conn)
        with pytest.raises(KeyError):
            flow.store.upload(conn, own)
    with pytest.raises(KeyError):
        policy.add('过期页面正在尝试提交反馈。', run_id)
    assert flow.delete(other_id)['removed_uploads'] == 1
    assert not (root / 'uploads' / shared).exists()


def test_delete_waits_for_active_tasks_and_recovers_interrupted_cleanup(tmp_path, monkeypatch):
    root = tmp_path / 'state'
    flow = Harness(root)
    source = store_product(tmp_path, 'outside', 'matrix.h5')
    upload = flow.register_upload(source)['id']
    run = flow.create('运行中的任务', files=[upload])
    run_id = run['id']
    with ThreadPoolExecutor() as pool:
        held, release = Event(), Event()
        annotation = AnnotationService(flow)

        def prepare():
            with annotation._lock(run_id):
                held.set()
                release.wait(3)

        active = pool.submit(prepare)
        assert held.wait(3)
        try:
            with pytest.raises(RunDeletionConflict):
                annotation.delete_run(run_id)
        finally:
            release.set()
        active.result()

    live = flow._begin(run_id)
    with pytest.raises(RunDeletionConflict):
        flow.delete(run_id)
    flow._commit_stage(run_id, 'verify', flow._stage(live)['attempt'], None, [], 'test stopped')

    def locked(*_):
        raise PermissionError('file held open')

    monkeypatch.setattr(flow, '_remove_managed_folder', locked)
    assert flow.delete(run_id)['cleanup_pending'] is True
    assert flow.list_runs() == [] and (root / 'uploads' / upload).is_dir()
    reopened = Harness(root)
    assert reopened.list_runs() == [] and not (root / 'uploads' / upload).exists()
    assert source.is_file()


def test_delete_serializes_task_linked_feedback_writes(tmp_path, monkeypatch):
    root = tmp_path / 'state'
    flow = Harness(root)
    policy = ReviewPolicy(root)
    source = store_product(tmp_path, 'outside', 'matrix.h5')
    upload = flow.register_upload(source)['id']
    run_id = flow.create('并发删除试验', files=[upload])['id']
    inserting, release = Event(), Event()

    class HeldFeedbackInsert(sqlite3.Connection):
        def execute(self, statement, parameters=()):
            if statement.startswith('INSERT INTO feedback'):
                inserting.set()
                if not release.wait(3):
                    raise TimeoutError('feedback test lock was not released')
            return super().execute(statement, parameters)

    def connect():
        db = sqlite3.connect(policy.path, factory=HeldFeedbackInsert)
        db.row_factory = sqlite3.Row
        return db

    monkeypatch.setattr(policy, 'connect', connect)
    with ThreadPoolExecutor() as pool:
        feedback = pool.submit(policy.add, '正在提交本任务的质控反馈。', run_id)
        assert inserting.wait(3)
        deletion = pool.submit(flow.delete, run_id)
        try:
            with pytest.raises(TimeoutError):
                deletion.result(timeout=0.15)
        finally:
            release.set()
        feedback.result(timeout=5)
        assert deletion.result(timeout=5)['cleanup_pending'] is False
    assert policy.list()['items'] == []
    with pytest.raises(KeyError):
        policy.add('删除之后的旧表单。', run_id)
