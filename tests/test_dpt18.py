"""DPT supports a single selected lineage and a within-lineage root constraint."""
from types import SimpleNamespace
import json

import pytest

from backend import cell_analysis as ca, cell_planner as cp
from backend.app import ChatRequest


CAT = dict(binding='a'*64, source_id='r', revision='v', groups=[
    dict(id='t0', kind='type', source='人工确认', name='Epithelial cell', clusters=['0','3'], n_cells=60),
    dict(id='t1', kind='type', source='人工确认', name='Immune cell', clusters=['1'], n_cells=20),
    dict(id='c0', kind='cluster', source='Leiden', name='簇 0', clusters=['0'], n_cells=30),
    dict(id='c3', kind='cluster', source='Leiden', name='簇 3', clusters=['3'], n_cells=30),
])


def resolve(tools, groups=('t0',), **params):
    return ca.resolve(ca.Request(binding=CAT['binding'], tools=tools, groups=list(groups), params=params), CAT)


@pytest.mark.parametrize('query,root', [
    ('对上皮细胞做拟时序，起点为簇 3',3),
    ('以上皮细胞的簇 0 作为起点跑 DPT',0),
    ('对 Epithelial cells 做拟时序，从第 3 簇出发',3),
    ('上皮细胞拟时序，根细胞来自原始 Leiden 簇 0',0),
    ('给上皮细胞做拟时序',-1),
])
def test_dpt_plan_single_group(monkeypatch,tmp_path,query,root):
    flow=SimpleNamespace(annotation_source=lambda rid:True,root=tmp_path)
    monkeypatch.setattr(cp,'catalogue',lambda *_:CAT)
    reply=cp.chat_plan(flow,{'id':'foo'},query,ChatRequest(question=query),None)
    assert '补选' not in reply['notice']
    plan=reply['actions'][0]['plan']
    assert plan['groups']==['t0'] and plan['tools']==['dpt']
    assert resolve(plan['tools'],plan['groups'],**plan['params'])['params']['dpt_root']==root



@pytest.mark.parametrize('query,groups', [('T 细胞拟时序',['t']),('对 B-细胞做 DPT',['b']),
    ('T 细胞与 B 细胞联合做拟时序',['t','b']),('CD8 T 细胞拟时序',[])])
def test_spaced_lineage_names(query, groups):
    catalog={**CAT,'groups':[dict(id=g,kind='type',name=g.upper()+' cells') for g in ('t','b')]}
    assert cp.draft(query,catalog)['groups']==groups


def test_dpt_plan_edit_keeps_target():
    edited=cp.draft('起点改为簇 0，邻居数 12', CAT, '上皮细胞做拟时序，以簇 3 为根')
    assert edited['groups']==['t0'] and edited['params']=={'dpt_root':0,'n_neighbors':12}
    assert cp.draft('簇 0 做拟时序',CAT)['groups']==['c0']


def test_dpt_guardrails_and_pair_tools():
    assert resolve(['dpt','subcluster'])['params']['dpt_root']==-1
    assert len(resolve(['dpt','de'],['t0','t1'],dpt_root=3)['groups'])==2
    for tool in ['de','ora','lr']:
        with pytest.raises(ValueError,match='需要 A、B'):
            resolve([tool,'dpt'])
    for number in (1,1.5,-2):
        with pytest.raises(ValueError):
            resolve(['dpt'],['t0','t1'],dpt_root=number)
    with pytest.raises(ValueError, match='重叠'):
        resolve(['dpt'],['t0','c3'])
    with pytest.raises(ValueError, match='邻居数'):
        resolve(['dpt'],n_neighbors=60)


def test_root_method_card():
    root=cp.search_methods('拟时序的根细胞如何指定', ['dpt'], limit=1)[0]
    assert root['id']=='dpt.root'
    assert '原始 Leiden 簇' in root['parameters'] and 'iroot' in root['parameter_origin']


def test_dpt_worker_and_disconnected_component(tmp_path):
    ad=pytest.importorskip('anndata')
    pytest.importorskip('scanpy')
    import numpy as np
    import pandas as pd
    from scipy import sparse
    from backend import cell_worker as cw
    rng=np.random.default_rng(99)
    counts=sparse.csr_matrix(rng.poisson(2.0,size=(60,80)),dtype='float32')
    obs=pd.DataFrame({'cluster':['0']*30+['3']*30, 'sample_id':['S1','S2']*30},
                     index=[f'id_{i}' for i in range(60)])
    a=ad.AnnData(counts,obs=obs)
    a.layers['counts']=counts.copy()
    source=tmp_path/'source.h5ad'
    a.write_h5ad(source)
    out=tmp_path/'out'
    result=cw.run(dict(tools=['dpt'],groups=[CAT['groups'][0]],params={'dpt_root':3,'n_neighbors':10},
                       source=source, out=out, resources=tmp_path))
    json.dumps(result,allow_nan=False)
    r=result['results'][0]['trajectory']
    assert r['root_cluster']=='3' and r['root_candidates']==30 and r['valid_cells']==60
    assert any('sample_id' in msg for msg in result['warnings'])
    cells=pd.read_csv(out/'dpt.csv')
    assert cells.root.sum()==1 and cells.loc[cells.root,'source_cluster'].iloc[0]==3
    assert cells.loc[cells.root,'dpt'].iloc[0]==pytest.approx(0)
    assert (out/'dpt.png').stat().st_size>1000
    # Inject two disconnected subgraphs, with the specified root in group A.
    a.obs['group']=['A']*30+['B']*30
    a.obs['source_cluster']=a.obs.cluster
    a.obsm['X_umap']=rng.normal(size=(60,2))
    a.obsm['X_pca']=rng.normal(size=(60,4))
    a.uns['neighbors']=dict(params=dict(n_neighbors=2,method='umap'))
    path=sparse.diags([np.ones(29)]*2,[-1,1],shape=(30,30))
    graph=sparse.block_diag([path,path],format='csr')
    a.obsp['connectivities']=graph
    a.obsp['distances']=graph
    disconnected=[]
    info=cw.pseudotime(tmp_path,a,{'seed':0},disconnected)['trajectory']
    assert info['components']==2 and info['reachable_cells']==30 and info['valid_cells']==30
    assert any('不连通' in msg for msg in disconnected)
    cells=pd.read_csv(tmp_path/'dpt.csv')
    assert cells.loc[cells.group=='B','dpt'].isna().all()
    with pytest.raises(cw.InputError,match='起点'):
        cw.pseudotime(tmp_path,a,{'dpt_root':3,'seed':0},[])
