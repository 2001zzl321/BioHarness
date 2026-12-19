"""Synthetic multipart checks. Set BIOHARNESS_TEST_OMICS_ENGINES=1 to include specialist workers."""
import hashlib
import importlib.util
import json
import math
import os
from random import Random
import subprocess

from fastapi.testclient import TestClient
import pytest

from backend.app import create_app

URL = '/api/omics/analysis'
SCIENCE = os.environ.get('BIOHARNESS_PYTHON') or importlib.util.find_spec('h5py')
SPECIAL = os.environ.get('BIOHARNESS_TEST_OMICS_ENGINES') == '1'
SPOTS = b'spot1,1,0,0,1,1\nspot2,1,1,0,5,1\nspot3,1,3,0,21,1\nspot4,0,2,0,2,1\n'
WIDE = b'Protein,A,B,C,D,E,F\nP1,1,2,3,6,7,8\nP2,1,2,3,1,2,3\nP3,1,2,3,NA,NA,1\n'


@pytest.fixture()
def api(tmp_path):
    app = create_app(tmp_path)
    with TestClient(app) as client:
        yield client
        assert client.get('/api/runs').json()['runs'] == []
        assert not list((tmp_path/'inbox').glob('*'))
        assert not list((tmp_path/'uploads').glob('*'))


def post(client, data, suffix='csv', **settings):
    return client.post(URL, files=[('files', ('private_source.' + suffix, data))],
                       data={'options': json.dumps(settings)})


def analyze(client, data, suffix='csv', **settings):
    answer = post(client, data, suffix, confirmed=True, **settings)
    assert answer.status_code == 200, answer.text[:512]
    out = answer.json()
    assert out['ok'] and out['sha256'] == [hashlib.sha256(data).hexdigest()]
    assert all(out['options'][key] == val for key, val in settings.items())
    assert 'private_source' not in answer.text
    assert out['rows'] and all(len(row) == len(out['columns']) for row in out['rows'])
    return out


def test_requires_confirmation_and_local_origin(api):
    for invalid in (0, False, 'yes'):
        assert post(api, WIDE, mode='protein', confirmed=invalid).status_code == 422
    assert api.post(URL, headers={'Origin': 'https://example.org'}).status_code == 403


@pytest.mark.skipif(not SCIENCE, reason='Requires the scientific runtime')
def test_welch_and_mismatched_input(api):
    out = analyze(api, WIDE, mode='protein', engine='native', groups='AAABBB', scale='log2')
    assert out['metrics']['未检验蛋白'] == 1
    assert out['rows'][0][:2] == ['P1', 5]
    assert out['rows'][0][3] == pytest.approx(2 * out['rows'][0][2])
    assert post(api, WIDE, mode='spatial', confirmed=True).status_code == 400


@pytest.mark.skipif(not SCIENCE, reason='Requires the scientific runtime')
@pytest.mark.parametrize('engine', ['native', *(['squidpy'] if SPECIAL else [])])
def test_neighborhood(api, engine):
    out = analyze(api, SPOTS, mode='spatial', engine=engine, k=1)
    assert out['metrics']['有向边'] == 3
    assert [row[-1] for row in out['rows']] == [2, 1, 2]
    assert 'spot1' not in json.dumps(out)


@pytest.mark.skipif(not SCIENCE, reason='Requires the scientific runtime')
@pytest.mark.parametrize('engine', ['native', *(['muon', 'seurat', 'totalvi'] if SPECIAL else [])])
def test_joint_projection(api, tmp_path, engine):
    # Use the science interpreter to create a deterministic fixture even when
    # h5py is absent from the web venv.
    path = tmp_path/'cite.h5'
    generate = """
import sys,h5py,numpy as np
x=np.random.default_rng(42).poisson(5,(150,15))
i,j=np.nonzero(x)
with h5py.File(sys.argv[1],'w') as f:
    m=f.create_group('matrix')
    m['shape']=[15,150]
    m['data']=x[i,j]
    m['indices']=j
    m['indptr']=np.r_[0,np.cumsum(np.bincount(i,minlength=150))]
    m['barcodes']=[f'id{k}' for k in range(150)]
    m['features/feature_type']=['Gene Expression']*9+['Antibody Capture']*6
    m['features/name']=[f'n{k}' for k in range(15)]
    m['features/id']=[f'f{k}' for k in range(15)]
"""
    subprocess.run([str(api.app.state.engine.python), '-B', '-c', generate, str(path)],
                   timeout=40, check=True, creationflags=getattr(subprocess, 'CREATE_NO_WINDOW', 0))
    kwargs = dict(epochs=2) if engine == 'totalvi' else dict(k=10)
    out = analyze(api, path.read_bytes(), 'h5', mode='paired', engine=engine, partner='adt', **kwargs)
    assert len(out['rows']) == 150 and out['rows'][0][:2] == [1, 1]
    assert all(math.isfinite(v) for row in out['rows'] for v in row)
    assert out['version'].lower().startswith({'native': 'numpy', 'totalvi': 'scvi-tools'}.get(engine, engine))


@pytest.mark.skipif(not SPECIAL, reason='Requires an R library with MSstats')
def test_msstats_real_worker(api):
    sample = ['ProteinName,PeptideSequence,PrecursorCharge,FragmentIon,ProductCharge,'
              'IsotopeLabelType,Condition,BioReplicate,Run,Intensity']
    rng = Random(42)
    for run in range(8):
        for p in range(5):
            for j in range(3):
                value = 2**(10+p+j+(run >= 4 and p == 0)+rng.gauss(0, .08))
                sample.append(f'P{p},PEP{p}TIDE{j},2,NA,NA,L,{run//4},{run+1},Run{run},{value}')
    out = analyze(api, '\n'.join(sample).encode(), mode='protein', engine='msstats')
    assert out['version'].startswith('MSstats')
    first = out['rows'][0]
    assert first[0] == 'P0' and first[1] == pytest.approx(1, abs=.35) and first[3] < .05

