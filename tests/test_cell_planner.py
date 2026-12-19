import json
from types import SimpleNamespace

import pytest
from pydantic import SecretStr

from backend import cell_analysis as ca, cell_planner as cp
from backend.app import ChatRequest


def group(code, name, clusters, n=100):
    return dict(id=code, name=name, kind='cluster' if code.startswith('c') else 'type',
                clusters=clusters, source='人工确认', n_cells=n)


CAT = {'binding':'3'*64,'revision':'abc','source_id':'def','groups':[
    group('t1','Epithelial cell',['0','2']), group('t2','Fibroblast',['1']),
    group('t3','T cells',['4']), group('t4','B cell',['3']),
    group('c0','簇 0',['0']),group('c1','簇 1',['1']),
]}


@pytest.mark.parametrize('query,expected',[
    ('上皮和成纤维细胞', ['t1','t2']), ('Fibroblasts vs epithelial cells',['t2','t1']),
    ('T 和 B 细胞', ['t3','t4']), ('B细胞与T细胞', ['t4','t3']),
    ('簇0和簇1',['c0','c1']), ('第1簇与第0簇',['c1','c0']), ('簇 0 和 1',['c0','c1']),
    ('CD8 T cells',[]), ('CD4+ T细胞',[]), ('簇 0 和簇 54',[]), ('簇0、簇1、B细胞',[]),
])
def test_select(query,expected):
    assert cp.resolve_groups(query,CAT['groups'])==expected


def test_chat_edits():
    previous='比较上皮细胞与成纤维细胞的功能，最低检出率设置为 15%，log2FC 0.4'
    x=cp.draft('反过来，FDR 设为 1%', CAT, previous)
    assert x['groups']==['t2','t1']
    assert x['params']=={'min_pct':0.15,'log2fc':0.4,'fdr':0.01}
    assert x['tools']==['de','ora']
    assert cp.extract_params('邻居数 1，分辨率 -2，FDR 3')[0]=={}


def test_validate_jobs():
    raw = dict(binding=CAT['binding'],groups=['t1','t2'],tools=['ora'],params={'resolution':1.3,'fdr':0.02})
    spec = ca.resolve(ca.Request(**raw), CAT)
    assert spec['params']=={'min_pct':.1,'log2fc':.5,'fdr':.02}
    assert spec['tools']==['de','ora']
    for patch in [{'groups':['t1','c0']},{'groups':['c0']},{'tools':['shell']},{'params':{'fdr':2}},
                  {'binding':'d'*64},{'params':{'n_neighbors':4.8}},{'params':{'unk':0}}]:
        with pytest.raises(ValueError):
            ca.resolve(ca.Request(**{**raw,**patch}),CAT)
    assert ca.resolve(ca.Request(**{**raw,'groups':['t1'],'tools':['subcluster']}),CAT)['tools']==['subcluster']


def test_model_guards(monkeypatch,tmp_path):
    flow=SimpleNamespace(annotation_source=lambda rid:True,root=tmp_path)
    monkeypatch.setattr(cp,'catalogue',lambda *_:CAT)
    run={'id':'3'*32,'title':'private_dataset'}
    data=ChatRequest(question='上皮细胞和成纤维细胞有什么区别', allow_model_plan=True, api_key='fake_key')
    received=[]
    def fake(base, model, key, messages):
        received.append(json.loads(messages[1]['content']))
        return {'tools':['lr']}
    monkeypatch.setattr(cp.review,'_send',fake)
    reply=cp.chat_plan(flow,run,data.question,data,None)
    assert reply['mode']=='hybrid' and reply['actions'][0]['plan']['tools']==['lr']
    assert received[0]['methods'] and 'private_dataset' not in str(received)
    monkeypatch.setattr(cp.review,'_send',lambda *_:{'tools':['execute']})
    reply=cp.chat_plan(flow,run,data.question,data,None)
    assert reply['mode']=='local' and reply['actions'][0]['plan']['tools']==['de','ora']
    assert '模型' in reply['notice']


def test_review_provenance(monkeypatch):
    job={'groups':CAT['groups'][:2],'status':'completed','tools':['de'],'results':[{
        'title':'差异检验','tool':'de','summary':'选中 12 个基因','rows':[['private_cell']]}],
        'params':{'fdr':0.01},'warnings':['仅探索'],'methods':[]}
    config=SimpleNamespace(base_url='',model='',api_key=SecretStr('local_fake'))
    cards=ca.review_cards(job)
    assert 'private_cell' not in str(cards) and 'Epithelial' not in str(cards)
    for value,source in [('12','invented'),('47','result.de'),('12','result.de')]:
        def send(*args):
            return {'findings':[{'text':f'选中 {value} 个基因','source_ids':[source]}],'missing':[]}
        monkeypatch.setattr(cp.review,'_send',send)
        if value=='12' and source=='result.de':
            assert ca.review_job(job,config)['findings']
        else:
            with pytest.raises(ValueError):
                ca.review_job(job,config)
