from backend.cell_planner import draft,methods_answer
from backend.app import ChatRequest
from types import SimpleNamespace
import pytest

def cat():
    return dict(binding='a'*64,groups=[
        dict(id='t1',kind='type',name='Epithelial cell',clusters=['0','2']),
        dict(id='t2',kind='type',name='Fibroblast',clusters=['1']),
        dict(id='t3',kind='type',name='Macrophage',clusters=['3']),
        *[dict(id=f'c{i}',kind='cluster',name=f'簇 {i}',clusters=[str(i)]) for i in range(4)],
        dict(id='z0',kind='derived',name='Epithelial cell · 亚簇 0',subcluster='0',clusters=['0','2'])
    ])


@pytest.mark.parametrize('query,scope,groups',[
 ('构建全体细胞类型互作网络','all',['t1','t2','t3']),
 ('所有簇的配体受体筛查','all',['c0','c1','c2','c3']),
 ('上皮细胞与其他细胞互作','focus',['t1','t2','t3']),
 ('上皮细胞亚簇0和其他细胞的通信','focus',['z0','t2','t3']),
 ('亚簇0和巨噬细胞互作','focus',['z0','t3']),
 ('成纤维细胞、巨噬细胞和上皮细胞通讯','multi',['t2','t3','t1']),
 ('上皮细胞亚簇9和其他细胞类型通讯','focus',[]),
])
def test_network_chinese(query,scope,groups):
    plan=draft(query,cat())
    assert plan['groups']==groups
    assert plan['scope']==scope

def test_thresholds():
    plan=draft('全体互作，检出率 15%，每群至少 20，包含自分泌',cat())
    assert plan['params']==dict(min_pct=.15,lr_min_cells=20,lr_self=1)

def test_method_question(tmp_path):
    q='全体细胞互作的得分怎么理解，有什么参考文献'
    result=methods_answer(SimpleNamespace(root=tmp_path),{},q,ChatRequest(question=q))
    assert result['mode']=='local'
    assert result['actions'][0]['id']=='open-library'
    assert any(c['id']=='lr.atlas' for c in result['method_cards'])
