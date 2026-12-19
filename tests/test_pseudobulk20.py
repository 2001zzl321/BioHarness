"""Deterministic donor-level contrasts with a known planted effect."""
from pathlib import Path
import pytest
import numpy as np
import pandas as pd
import anndata as ad
from scipy import sparse
from backend import pseudobulk as pb, cell_worker as cw
from backend.pseudobulk_worker import aggregate
from backend.local_engines import r_env

def design(two=False,paired=False,engine='welch'):
    return pb.Design(binding='a'*64,groups=['c0','c1'] if two else ['c0'],
                     paired=paired or two,engine=engine,min_cells=10,
                     rows=[dict(sample_id='S'+str(i),donor='D'+str(i%4 if paired else i),
                                arm='both' if two else 'A' if i<4 else 'B') for i in range(8)])

def setup(path,d):
    rng=np.random.default_rng(20)
    n=24
    samples=np.repeat(['S'+str(i) for i in range(8)],n)
    clusters=np.tile(np.repeat(['0','1'],12),8)
    mat=rng.poisson(4,(len(samples),120))
    signal=clusters=='0' if len(d.groups)==2 else np.arange(len(mat))<4*n
    mat[signal,0]+=25
    mat[~signal,1]+=25
    obs=pd.DataFrame(dict(sample_id=samples,cluster=clusters),index=['cell'+str(i) for i in range(len(mat))])
    a=ad.AnnData(sparse.csr_matrix(mat),obs=obs,var=pd.DataFrame(index=['G'+str(i) for i in range(120)]))
    a.layers['counts']=a.X.copy()
    a.write_h5ad(path)
    groups=[dict(clusters=[g[1]],name=g,n_cells=96) for g in d.groups]
    return groups,mat

@pytest.mark.parametrize('two,paired,engine',[(False,False,'welch'),(False,True,'welch'),(True,False,'welch'),
                                              (False,False,'limma'),(False,True,'limma'),(True,False,'limma')])
def test_known_effect(tmp_path,two,paired,engine,monkeypatch):
    if engine=='limma':
        if not pb.limma_version():pytest.skip('limma not installed')
        monkeypatch.setenv('BIOHARNESS_RSCRIPT',r_env('limma')['BIOHARNESS_RSCRIPT'])
    d=design(two,paired,engine)
    src=tmp_path/'counts.h5ad'
    groups,mat=setup(src,d)
    out=tmp_path/'out'
    result=cw.run(dict(design=pb.validate(d,['S'+str(i) for i in range(8)]),groups=groups,source=src,
                       scope='pseudobulk',out=out,limma_version=pb.limma_version(),resources='config/cell_tools'))
    df=pd.read_csv(out/'pseudobulk.csv').set_index('gene')
    assert df.loc['G0','higher']=='A' and df.loc['G1','higher']=='B'
    assert df.loc['G0','ci_low']>0 and df.loc['G1','ci_high']<0
    assert (df.p_adj>=df.p_value-1e-12).all()
    assert result['results'][0]['n_a']==(8 if two else 4)
    raw=pd.read_csv(out/'pseudobulk_counts.csv',index_col=0)
    assert raw.to_numpy().sum()==(mat.sum() if two else mat.reshape(8,24,120)[:,:12,:].sum())
    assert (out/'pseudobulk.png').is_file()

def test_replicates_and_pair_filter(tmp_path):
    d=design(two=True)
    d.rows[0].donor='D1'
    d.rows[7].arm='exclude'
    src=tmp_path/'counts.h5ad'
    groups,mat=setup(src,d)
    raw,genes,lib,audit,na,nb=aggregate(src,groups,pb.validate(d,['S'+str(i) for i in range(8)]),cw)
    assert na==nb==6
    assert list(lib[lib.donor=='d1'].n_cells)==[24,24]
    assert raw.sum()==mat[:7*24].sum()
    assert set(audit.status)=={'included','excluded'}

@pytest.mark.parametrize('case',['duplicate','same','paired','invalid','low','mixed'])
def test_donor_design_rejections(case):
    d=design()
    if case=='duplicate':d.rows[1].sample_id='S0'
    if case=='same':d.rows[-1].donor='d0'
    if case=='paired':d.paired=True
    if case=='invalid':d.rows[3].donor='../x'
    if case=='low':d.rows[0].donor=d.rows[1].donor='D2'
    if case=='mixed':d.rows[2].arm='both'
    with pytest.raises(ValueError):pb.validate(d,['S'+str(i) for i in range(8)])

