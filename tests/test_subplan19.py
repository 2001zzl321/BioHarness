"""Subcluster addresses are local to a specific reclustering, never RNA cluster IDs."""
from types import SimpleNamespace
from threading import RLock
import json

import pytest

from backend import cell_analysis as ca, cell_planner as cp, task_plan as tp
from backend.app import ChatRequest


J='abcd9876000000000000'
K='ef019876000000000000'
L='eeee9876000000000000'


@pytest.fixture
def ctx(tmp_path, monkeypatch):
    def group(gid,name,clusters,kind='type'):
        return dict(id=gid,name=name,clusters=clusters,source='人工确认',kind=kind,n_cells=150)
    groups=[group('t','T cells',['0','1']),group('b','B cells',['2']),
            *[group('c'+i,'簇 '+i,[i],'cluster') for i in ('0','1','2')]]
    catalog=dict(groups=groups,binding='0'*64,revision='r',source_id='x')
    derived=[]
    def add(job=J,parent_ids=('t',),labels='012',date='2026-12-10'):
        parents=[g for g in groups if g['id'] in parent_ids]
        for tag in labels:
            derived.append(dict(id='z'+job+'-'+tag,name=' / '.join(g['name'] for g in parents)+' · 亚簇 '+tag,
                                kind='derived',subset_job=job,subcluster=tag,parent_ids=list(parent_ids),
                                parent_names=[g['name'] for g in parents],n_cells=50,created_at=date,
                                clusters=parents[0]['clusters'],source='重聚类',markers='REDACTED_MARKER'))
    def extend(rid,cat,*_):
        cat['groups'].extend(derived)
        return cat
    rid='1'*32
    run=dict(id=rid,status='complete',title='local-dataset',stage='archive',files=[],question='')
    history=[]
    jobs=SimpleNamespace(extend=extend,lock=RLock(),list=lambda _:history)
    flow=SimpleNamespace(root=tmp_path,_disk_path=lambda rel:tmp_path/rel,annotation_source=lambda _:True,get=lambda _:run)
    monkeypatch.setattr(cp,'catalogue',lambda *_:dict(catalog,groups=groups.copy()))
    monkeypatch.setattr(cp,'search_methods',lambda *args,**kwargs:[])
    def ask(question,prior='',model=False):
        data=ChatRequest(question=question,api_key='private-token',allow_model_plan=model,
                         history=[dict(role='user',text=x) for x in (prior if isinstance(prior,list) else [prior]) if x])
        return tp.chat(flow,run,question,data,jobs) or cp.chat_plan(flow,run,question,data,jobs)
    def draft(*args,**kwargs):
        return ask(*args,**kwargs)['actions'][0]['plan']
    def plan():
        return tp.snapshot(flow,run,jobs,tp._read_plan(flow,rid))['steps'][1:]
    return SimpleNamespace(ask=ask,draft=draft,plan=plan,add=add,history=history,cat=catalog)


def gid(tag,job=J):
    return 'z'+job+'-'+str(tag)


@pytest.mark.parametrize('question',[
    '对 T 细胞的亚簇 0 和亚簇 2 做功能富集',
    'T cells subclusters 0 vs 2 enrichment',
    '对T细胞亚簇0、2做通路富集',
    'T细胞的亚群0与2做功能分析',
    '对T细胞重聚类后的亚簇 0 和 2 做功能富集',
])
def test_siblings_not_rna_clusters(ctx,question):
    ctx.add()
    ctx.add(K,['b'])
    p=ctx.draft(question)
    assert p['subset_mode'] and p['subset_job']==J and p['parent_name']=='T cells'
    assert p['tools']==['de','ora']
    assert p['groups']==[gid(0),gid(2)]
    assert not p['warnings']
    assert ctx.draft('比较原始簇 0 和 2 的功能富集')['groups']==['c0','c2']


def test_subsets_unassigned_and_followup(ctx):
    ctx.add()
    ctx.add(K,['b'])
    q='对T细胞的两个两个亚簇做功能富集，FDR 0.01'
    result=ctx.ask(q)
    draft=result['actions'][0]['plan']
    assert draft['groups']==[] and draft['subset_job']==J and '亚簇' in result['reply']
    assert draft['tools']==['de','ora']
    for selection in ['选 2 和 0','亚簇2和亚簇0','2 vs 0']:
        p=ctx.draft(selection,q)
        assert p['groups']==[gid(2),gid(0)]
        assert p['params']['fdr']==.01 and p['tools']==['de','ora']
    p=ctx.draft('反过来，FDR 0.02','对T细胞的亚簇0和2做富集')
    assert p['groups']==[gid(2),gid(0)] and p['params']['fdr']==.02
    p=ctx.draft('这两个再做差异表达','对T细胞的亚簇0和2做富集')
    assert p['groups']==[gid(0),gid(2)] and p['tools']==['de']


def test_list_subclusters_and_create_if_absent(ctx):
    q='T细胞目前有哪些亚簇？'
    first=ctx.ask(q)
    assert first['actions'][0]['plan']['tools']==['subcluster']
    assert first['actions'][0]['plan']['groups']==['t']
    ctx.add()
    response=ctx.ask(q)
    assert '亚簇 0' in response['reply'] and '50' in response['reply']
    draft=response['actions'][0]['plan']
    assert draft['subset_job']==J and draft['tools']==[] and not draft['groups']


def test_ambiguous_sources_and_explicit_version(ctx):
    ctx.add()
    ctx.add(K,labels='01',date='2026-12-11')
    q='对T细胞的亚簇0和1做功能富集'
    first=ctx.ask(q)
    p=first['actions'][0]['plan']
    assert not p['groups'] and not p.get('subset_job')
    assert J[:8] in first['reply'] and K[:8] in first['reply']
    assert ctx.draft('版本 '+J[:8],q)['groups']==[gid(0),gid(1)]
    assert ctx.draft('用最新版本',q)['groups']==[gid(0,K),gid(1,K)]
    assert not ctx.draft(q+'，版本 ffffffff')['groups']
    assert not ctx.draft('比较T细胞亚簇0和2的富集')['groups']
    assert not ctx.draft('对T细胞亚簇0和1做功能富集，最新版本，排除亚簇1')['groups']


@pytest.mark.parametrize('q',[
    'T细胞的亚簇0和9做富集','T细胞的亚簇0和0做富集','T细胞的亚簇0、1、2做富集',
    'B细胞的亚簇0和1做富集','未知细胞的亚簇0和1做富集','T细胞亚簇0和B细胞亚簇1做富集',
])
def test_no_implicit_rebinding(ctx,q):
    ctx.add()
    assert not ctx.draft(q)['groups']


def test_no_mixed_parent_match(ctx):
    ctx.add(K,['t','b'])
    assert not ctx.draft('T细胞的亚簇0和1做富集')['groups']


def test_dpt_and_network(ctx):
    ctx.add()
    dpt=ctx.draft('对 T 细胞的亚簇 1 做拟时序，以原始簇 0 为起点')
    assert dpt['groups']==[gid(1)] and dpt['params']['dpt_root']==0
    assert ctx.draft('T细胞的亚簇0和B细胞做互作')['groups']==[gid(0),'b']
    assert ctx.draft('T细胞亚簇0和其他类型做互作')['groups']==[gid(0),'b']
    assert ctx.draft('T细胞亚簇0和亚簇1做互作')['groups']==[gid(0),gid(1)]


def test_plan_waits_for_requested_reclustering(ctx):
    ctx.add(K) # unrelated parameter version must not be reused
    ctx.ask('先对T细胞重聚类，分辨率0.9，再比较其中的亚簇0和1做功能富集')
    sub,ora=ctx.plan()
    assert sub['submission']['groups']==['t'] and sub['submission']['params']['resolution']==.9
    assert ora['status']=='pending' and 'submission' not in ora
    job=ca.resolve(ca.Request(**sub['submission']),ctx.cat)
    ctx.history.append(dict(job,id=J,status='completed'))
    ctx.add()
    sub,ora=ctx.plan()
    assert sub['status']=='complete'
    assert ora['submission']['groups']==[gid(0),gid(1)]
    assert ora['submission']['tools']==['de','ora']
    ctx.ask('修改计划，分辨率改为 1.1')
    assert ctx.plan()[1]['status']=='pending'


def test_plan_resolves_existing_only(ctx):
    ctx.add()
    ctx.ask('请规划 T 细胞亚簇 0 和 1 做功能富集，FDR 0.02')
    assert ctx.plan()[0]['submission']['groups']==[gid(0),gid(1)]
    ctx.add(K)
    assert 'submission' not in ctx.plan()[0]
    ctx.ask('请规划 T 细胞两个亚簇的功能富集')
    assert ctx.plan()[0]['status']=='select'


def test_model_cannot_change_parent_or_send_derived_data(ctx,monkeypatch):
    ctx.add()
    ctx.add(K,['b'])
    seen=[]
    def mock(*args):
        seen.append(json.loads(args[-1][-1]['content']))
        return dict(steps=[dict(tool='ora',focus='亚簇0')])
    monkeypatch.setattr(cp.review,'_send',mock)
    ctx.ask('请规划 T细胞的亚簇0和1做富集',model=True)
    assert ctx.plan()[0]['submission']['groups']==[gid(0),gid(1)]
    assert 'REDACTED_MARKER' not in str(seen) and J not in str(seen) and 'local-dataset' not in str(seen)
    monkeypatch.setattr(cp.review,'_send',lambda *_:dict(tools=['lr']))
    draft=ctx.draft('0和1','对T细胞的两个亚簇做功能富集',model=True)
    assert draft['tools']==['de','ora']



@pytest.mark.parametrize('question',[
    '对版本 abcd9876 的亚簇 0 和 1 进行功能富集',
    'T细胞的亚簇0和1富集，版本 abcd9876，FDR 0.01',
    '版本abcd9876的亚簇0和1差异表达',
    '对 T 细胞的版本 abcd9876 的 0 号亚簇和 1 号亚簇做差异分析',
])
def test_quick_submit_only_for_selected_siblings(ctx,question):
    ctx.add()
    ctx.add(K)
    p=ctx.draft(question)
    assert p['quick_submit'] and p['subset_job']==J and p['groups']==[gid(0),gid(1)]


@pytest.mark.parametrize('question',[
    'T细胞两个亚簇富集','T细胞亚簇0和1的富集结果','对T细胞亚簇0和1别做差异分析',
    'T细胞亚簇0和1的功能富集，FDR 2','T细胞亚簇0和1的功能富集，FDR 为高',
    'T细胞亚簇0和1的功能富集，FDR 0.01，FDR 0.1','T细胞亚簇0和1可以做功能富集吗？',
    'T细胞亚簇0和1的通路富集使用 KEGG','T细胞亚簇0和1拟时序',
])
def test_manual_review_for_uncertain_requests(ctx,question):
    ctx.add()
    assert not ctx.draft(question).get('quick_submit')


def test_do_not_convert_derived_dpt_root_or_network_target(ctx):
    ctx.add()
    p=ctx.draft('对T细胞亚簇0和1做拟时序，以亚簇1为起点')
    assert not p['groups'] and 'dpt_root' not in p['params'] and '起点' in p['warnings'][0]
    assert not ctx.draft('T细胞的亚簇0和未知细胞互作')['groups']
    assert not ctx.draft('T细胞的亚簇0和B细胞亚簇1互作')['groups']


def test_subset_details_stay_local(ctx,monkeypatch):
    ctx.add()
    def no_send(*args):
        pytest.fail('lookup should not contact the model')
    monkeypatch.setattr(cp.review,'_send',no_send)
    answer=ctx.ask('查看T细胞亚簇0的标记信息',model=True)
    assert 'REDACTED_MARKER' in answer['reply']


def test_version_and_pair_can_be_clarified_separately(ctx):
    ctx.add()
    ctx.add(K)
    previous=['对T细胞两个亚簇做富集，FDR 0.02','版本 '+J[:8]]
    p=ctx.draft('0和1',previous)
    assert p['groups']==[gid(0),gid(1)] and p['params']['fdr']==.02
    assert p['quick_submit'] and p['tools']==['de','ora']
    previous+=['0和1','反过来']
    p=ctx.draft('将FDR改成0.05',previous)
    assert p['groups']==[gid(1),gid(0)] and p['params']['fdr']==.05
    assert ctx.ask('0和1',[previous[0],'查看UMAP']) is None
