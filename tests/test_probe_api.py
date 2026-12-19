"""Temporary multipart input must never become a saved RNA upload or a task."""
from importlib.util import find_spec
import io
import json
import os
from pathlib import Path
import subprocess

from fastapi.testclient import TestClient
import pytest

from backend.app import create_app

ENDPOINT = '/api/omics/probe'
needs_science = pytest.mark.skipif(not os.getenv('BIOHARNESS_PYTHON') and find_spec('h5py') is None,
                                   reason='Requires a scientific Python with h5py')


def upload(name, payload):
    return 'files', (name, payload, 'application/octet-stream')


@pytest.fixture
def client(tmp_path):
    app = create_app(tmp_path)
    with TestClient(app) as http:
        yield http
        assert http.get('/api/runs').json()['runs'] == []
        with app.state.engine.store.connection() as db:
            assert db.execute('SELECT count(*) FROM uploads').fetchone()[0] == 0
        for folder in ('inbox','uploads','runs'):
            assert not list((tmp_path/folder).glob('*'))


@needs_science
def test_probe_protein_api(client):
    data = b'Protein IDs\tLFQ intensity privateA\tLFQ intensity privateB\nprotein42\t42\t0\nprotein99\t10\tNA\n'
    res = client.post(ENDPOINT,files=[upload('private_name.txt',data)])
    assert res.status_code == 200, res.text
    assert res.json()['methods'] == ['proteomics']
    assert 'private' not in res.text and 'protein42' not in res.text
    metrics = {m['label']:m['value'] for m in res.json()['metrics']}
    assert metrics['样本列数']=='2' and metrics['零值占比']==metrics['缺失占比']=='1 / 4（25.0%）'


def test_probe_visium_api_checks_full_barcode(client):
    h5py = pytest.importorskip('h5py')
    with io.BytesIO() as raw:
        with h5py.File(raw,'w') as f:
            f['matrix/shape'] = [1,2]
            f['matrix/indices'] = [0,0]
            f['matrix/data'] = [4,5]
            f['matrix/indptr'] = [0,1,2]
            f['matrix/barcodes'] = [b'BAR1-1',b'BAR2-1']
            f['matrix/features/id'] = [b'gene']
            f['matrix/features/name'] = [b'gene']
            f['matrix/features/feature_type'] = [b'Gene Expression']
        h5 = raw.getvalue()
    coords = b'BAR1-1,1,1,1,20,40\nBAR2-2,1,2,2,30,50\n'
    res = client.post(ENDPOINT,files=[upload('positions.csv',coords),upload('matrix.h5',h5)])
    assert res.status_code==200, res.text
    assert 'BAR1' not in res.text
    assert res.json()['methods']==['spatial']
    assert any(m['label']=='匹配到坐标' and m['value']=='1 / 2（50.0%）' for m in res.json()['metrics'])


@needs_science
def test_probe_corrupt_file(client):
    res = client.post(ENDPOINT,files=[upload('private_name.h5',b'broken-input')])
    assert res.status_code==400 and '预检' in res.json()['detail']
    assert 'private_name' not in res.text and 'broken-input' not in res.text


def test_probe_duplicate_unknown_and_empty(client):
    duplicate = client.post(ENDPOINT,files=[upload('one.h5',b'same'),upload('other.h5',b'same')])
    assert duplicate.status_code==400 and '完全相同' in duplicate.json()['detail']
    assert client.post(ENDPOINT,files=[upload('empty.csv',b'')]).status_code==422
    assert client.post(ENDPOINT,files=[upload('x.pdf',b'unknown')]).status_code==422
    assert client.post(ENDPOINT,headers={'origin':'https://example.org'},
                       files=[upload('input.csv',b'example')]).status_code==403


def test_probe_timeout_cleans_and_unlocks(client,tmp_path,monkeypatch):
    calls = []
    def timeout(command,*,input,timeout,**kwargs):
        item = json.loads(input)['files'][0]
        staged = Path(item['path'])
        assert staged.is_relative_to(tmp_path/'inbox') and staged.read_bytes()==b'example'
        assert item['name']=='0.csv' and 'private_name' not in str(staged)
        calls.append(staged)
        raise subprocess.TimeoutExpired(command,timeout)
    monkeypatch.setattr(subprocess,'run',timeout)
    for _ in range(2):
        res = client.post(ENDPOINT,files=[upload('private_name.csv',b'example')])
        assert res.status_code==400 and '75' in res.json()['detail']
        assert not calls[-1].exists()
    assert len(calls)==2
