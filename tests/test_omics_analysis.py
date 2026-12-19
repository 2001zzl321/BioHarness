"""No external service. Optional engine tests use the specialist runtime."""
import json
from pathlib import Path
import sys
import subprocess

import pytest

np=pytest.importorskip('numpy')
h5py=pytest.importorskip('h5py')
pytest.importorskip('scipy')
from backend.omics_analysis import analyze
from backend.omics_probe import probe,Invalid,MSFIELDS
from test_omics_probe import make10x,inputs


def request(mode,*files,**options):
    return {**inputs(*files),'options':dict(mode=mode,confirmed=True,**options)}


def test_native_adt_and_atac_match_by_key(tmp_path):
    ids=[f'obs{i}' for i in range(100)]
    rng=np.random.default_rng(1)
    a=make10x(tmp_path/'a.h5',ids,['Gene Expression']*7,rng.poisson(4,(100,7)))
    b=make10x(tmp_path/'b.h5',ids[::-1],['Antibody Capture']*4,rng.poisson(7,(100,4)))
    result=analyze(request('paired',b,a,partner='adt'))
    assert result['metrics']['RNA 文件序号']==2 and result['rows'][0][:2]==[1,100]
    assert result['rows'][-1][:2]==[100,1]
    assert np.isfinite(np.asarray(result['rows'])).all()
    assert 'obs3' not in json.dumps(result)
    one=make10x(tmp_path/'one.h5',ids,['Gene Expression']*7+['Peaks']*9,rng.poisson(5,(100,16)))
    assert len(analyze(request('paired',one,partner='atac'))['rows'])==100
    with pytest.raises(Invalid):
        analyze(request('paired',one,partner='adt'))
    with pytest.raises(Invalid):
        analyze(request('paired',a,b,partner='adt',weight=101))


def test_protein_and_multiple_correction(tmp_path):
    f=tmp_path/'wide.csv'
    f.write_text('Protein,A,B,C,D,E,F\nP1,1,2,3,6,7,8\nP2,1,2,3,1,2,3\nP3,1,2,3,NA,NA,1\n')
    data=request('protein',f,groups='AAABBB',scale='log2')
    result=analyze(data)
    first,last=result['rows']
    assert first[0]=='P1' and first[1]==5 and first[2]*2==pytest.approx(first[3])
    assert last[2:4]==[1,1]
    assert result['metrics']['未检验蛋白']==1
    with pytest.raises(Invalid):
        analyze(request('protein',f,groups='ABBBBB',scale='raw'))
    data['options']['confirmed']=False
    with pytest.raises(Invalid):
        analyze(data)


def test_spatial_cli(tmp_path):
    positions=tmp_path/'spots.csv'
    positions.write_text('spot1,1,0,0,1,1\nspot2,1,1,0,5,1\nspot3,1,3,0,21,1\nspot4,0,2,0,2,1\n')
    data=request('spatial',positions,k=1)
    assert [r[-1] for r in analyze(data)['rows']]==[2,1,2]
    a=make10x(tmp_path/'a.h5',['spot2','spot3','spot1'],matrix=np.array([[5],[5],[1]]))
    result=analyze(request('spatial',a,positions,k=1))
    assert np.isfinite(result['metrics']['测序深度 Moran I'])
    worker=Path(__file__).resolve().parents[1]/'backend'/'omics_analysis.py'
    p=subprocess.run([sys.executable,'-B',str(worker)],input=json.dumps(data).encode(),capture_output=True,timeout=30,check=True)
    assert json.loads(p.stdout)['ok']
    with pytest.raises(Invalid):
        analyze(request('spatial',positions,k=3))


def test_msstats_preflight(tmp_path):
    path=tmp_path/'peptides.csv'
    path.write_text(','.join(MSFIELDS)+'\n'+''.join(f'P1,ABC,2,NA,NA,L,{i//3},{i},Run{i},123\n' for i in range(6)))
    p=probe(inputs(path))
    assert p['modality'].endswith('MSstats') and 'Run4' not in json.dumps(p)
    with pytest.raises(Invalid):
        analyze(request('protein',path,engine='native'))


def test_muon(tmp_path):
    pytest.importorskip('muon')
    rng=np.random.default_rng(42)
    f=make10x(tmp_path/'cite.h5',[f'id{i}' for i in range(150)],['Gene Expression']*9+['Antibody Capture']*6,rng.poisson(5,(150,15)))
    result=analyze(request('paired',f,engine='muon',partner='adt',k=10))
    assert len(result['rows'])==150 and result['version'].startswith('Muon')

