"""Exercise planner decisions locally. Model transport is always replaced."""
from types import SimpleNamespace
from threading import RLock
import json

import pytest
from fastapi import FastAPI
from fastapi.testclient import TestClient

from backend.app import ChatRequest
from backend import task_plan as tp


@pytest.fixture
def env(tmp_path,monkeypatch):
    def group(code,name,clusters,kind='type'):
        return dict(id=code,name=name,kind=kind,source='人工确认',clusters=clusters,n_cells=250)
    rid='f'*32
    run=dict(id=rid,status='complete',stage='archive',title='private_title',
             files=[dict(kind='matrix',name='matrix.mtx',relative_path='patient09/matrix.mtx')])
    run['annotation']=dict(source_artifact_id='rna',archives=[{'id':'v'}])
    cat=dict(binding='1'*64,source_id='rna',revision='v',groups=[
        group('a','Epithelial cell',['0','2']),group('b','T cells',['1']),group('d','B cells',['3']),
        group('c0','簇 0',['0'],'cluster'),group('c1','簇 1',['1'],'cluster'),group('c2','簇 2',['2'],'cluster')])
    monkeypatch.setattr(tp.cp,'catalogue',lambda *_:cat)
    flow=SimpleNamespace(root=tmp_path,_disk_path=lambda rel:tmp_path/rel,
                         get=lambda x:run if x==rid else None,annotation_source=lambda _:{'id':'rna'})
    history=[]
    jobs=SimpleNamespace(lock=RLock(),list=lambda _:history,extend=lambda *_:None)
    app=FastAPI()
    tp.register(app,flow,jobs)
    client=TestClient(app)
    def ask(text,model=False):
        req=ChatRequest(question=text,allow_model_plan=model,api_key='dummy-secret')
        return tp.chat(flow,run,text,req,jobs)
    def plan():
        return client.get('/api/runs/'+rid+'/task-plan').json()['plan']
    def no_send(*args):
        raise AssertionError('unexpected model access')
    monkeypatch.setattr(tp.review,'_send',no_send)
    return SimpleNamespace(run=run,flow=flow,history=history,cat=cat,ask=ask,plan=plan,
                           client=client,path=tmp_path/'runs'/rid/'task-plan.json')


QUERY='请规划上皮细胞亚群重聚类，再做拟时序，以簇 2 为起点，最后用 LIANA+ 做全体细胞类型互作，999 次置换'


def test_plan_native_sequence(env):
    assert env.plan() is None
    answer=env.ask(QUERY)
    assert answer['mode']=='local' and answer['task_plan_id']
    plan=env.plan()
    assert [s['id'] for s in plan['steps']]==['rna','subcluster','dpt','lr']
    sub,dpt,lr=plan['steps'][1:]
    assert sub['submission']['groups']==dpt['submission']['groups']==['a']
    assert dpt['submission']['params']['dpt_root']==2
    assert lr['submission']['params']['lr_engine']==2 and lr['submission']['params']['lr_perms']==999
    assert set(lr['submission']['groups'])=={'a','b','d'}
    assert 'dummy-secret' not in env.path.read_text('utf8')
    assert 'private_title' not in env.path.read_text('utf8')
    env.ask('修改计划，将邻居数改成 18，FDR 改成 0.01')
    assert env.plan()['steps'][2]['submission']['params']['n_neighbors']==18
    assert env.plan()['steps'][3]['submission']['params']['fdr']==.01
    assert env.ask('下一步')['task_plan_id']==env.plan()['id']


def test_plan_confirmed_annotation_and_status(env):
    env.run['annotation']={}
    env.ask('规划精细注释，再对上皮细胞做拟时序')
    assert env.plan()['steps'][1]['status']=='manual'
    assert env.plan()['steps'][2]['status']=='pending'
    env.run['annotation']=dict(source_artifact_id='rna',archives=[{'id':'v'}])
    pending=env.plan()['steps'][2]['submission']
    job=tp.ca.resolve(tp.ca.Request(**pending),env.cat)
    job.update(id='123',status='running')
    env.history.append(job)
    assert env.plan()['steps'][2]['status']=='running'
    job.update(status='completed')
    assert env.plan()['steps'][2]['status']=='complete'
    env.cat.update(binding='7'*64)
    assert env.plan()['steps'][2]['status']=='ready'


def test_specific_groups_and_parameters(env):
    env.ask('先比较 T 和 B 细胞的功能富集，再对上皮细胞重聚类，分辨率0.8')
    plan=env.plan()
    assert plan['steps'][1]['submission']['tools']==['de','ora']
    assert plan['steps'][1]['submission']['groups']==['b','d']
    assert plan['steps'][2]['submission']['groups']==['a']
    assert plan['steps'][2]['submission']['params']['resolution']==.8
    env.ask('为上皮细胞规划拟时序，以簇1为起点')
    assert env.plan()['steps'][1]['status']=='select'
    env.ask('请规划陌生细胞拟时序')
    assert env.plan()['steps'][1]['status']=='select'
    env.ask('请规划拟时序和上皮细胞与其他细胞类型通讯')
    assert env.plan()['steps'][2]['submission']['scope']=='focus'


def test_model_order_and_minimal_context(env,monkeypatch):
    seen=[]
    def send(base,model,key,messages):
        seen.append(json.loads(messages[-1]['content']))
        return {'steps':[dict(tool='dpt',focus='上皮细胞'),dict(tool='subcluster',focus='上皮细胞')]}
    monkeypatch.setattr(tp.review,'_send',send)
    out=env.ask('请规划上皮细胞的亚群分析和拟时序',model=True)
    assert out['mode']=='hybrid' and len(seen)==1
    assert set(seen[0])=={'question','methods','required'}
    assert 'private_title' not in str(seen) and 'patient09' not in str(seen)
    assert [s['id'] for s in env.plan()['steps']]==['rna','dpt','subcluster']


@pytest.mark.parametrize('step',[{'tool':'shell'}, {'tool':'dpt','focus':'一个不存在的群'},
                                 {'tool':'dpt','params':{'n_neighbors':5000}}, {'tool':'de'}])
def test_bad_remote_plan_never_becomes_executable(env,monkeypatch,step):
    monkeypatch.setattr(tp.review,'_send',lambda *_:{'steps':[step]})
    result=env.ask('请为上皮细胞规划拟时序',model=True)
    assert result['mode']=='local' and '核验' in result['notice']
    assert env.plan()['steps'][1]['submission']['tools']==['dpt']


def test_preserve_existing_chat_and_secrets(env):
    for q in ['上皮细胞做拟时序','查本地论文 pseudobulk','查看 UMAP','规划前查本地论文',
              '比较两个细胞类型的功能富集','用LIANA+做全体细胞互作','比较多样本通讯']:
        assert env.ask(q) is None
    assert env.ask('请规划上皮细胞拟时序 dummy-secret',True).get('task_plan_id') is None
    assert env.ask('请规划 patient09 的上皮细胞拟时序',True)['mode']=='local'
    assert env.client.get('/api/runs/unknown/task-plan').status_code==404


def test_multi_library_stats_requires_review(env):
    env.run['files'].append(dict(kind='matrix',name='matrix.mtx'))
    env.ask('请规划 CellChat 所有细胞类型互作')
    assert env.plan()['steps'][1]['status']=='select'
    assert '分层置换' in env.plan()['steps'][1]['detail']
    env.ask('请规划分层置换所有细胞类型互作')
    assert env.plan()['steps'][1]['submission']['params']['lr_engine']==1


def test_failed_input_has_action_and_no_submission(env):
    env.run.update(stage='verify',status='failed')
    env.flow.annotation_source=lambda _:None
    env.ask(QUERY)
    assert env.plan()['steps'][0]['action']['id']=='base'
    assert all(s['status']=='pending' and 'submission' not in s for s in env.plan()['steps'][1:])



def test_intake_question_is_a_local_preview(env):
    env.run.update(question='检查各样本质量并联合聚类，复核上皮细胞注释后再分析拟时序。')
    assert env.plan()['steps'][-1]['submission']['groups']==['a']
    assert not env.path.exists()
    assert env.ask('下一步')['mode']=='local'
    env.ask('修改计划，邻居数改为 20')
    assert env.plan()['steps'][-1]['submission']['params']['n_neighbors']==20
    assert env.path.exists()


def test_keep_chosen_engine_and_root_target(env):
    env.ask('请规划 T 细胞亚群重聚类，以簇 1 为起点再分析拟时序，再用 LIANA+ 做全体通讯')
    assert env.plan()['steps'][2]['submission']['groups']==['b']
    assert env.plan()['steps'][2]['submission']['params']['dpt_root']==1
    env.ask('修改计划，置换次数改成499')
    assert env.plan()['steps'][-1]['submission']['params']['lr_engine']==2
    assert env.plan()['steps'][-1]['submission']['params']['lr_perms']==499


def test_coherent_differential_and_enrichment(env):
    env.ask('规划 T细胞和 B细胞的差异表达，再做功能富集')
    step=env.plan()['steps'][1]
    assert step['submission']['groups']==['b','d']
    assert step['submission']['tools']==['de','ora']


def test_plan_follows_run_deletion(tmp_path):
    from backend.app import create_app
    from backend.engine import Harness
    root=tmp_path/'state'
    flow=Harness(root)
    original=tmp_path/'matrix.h5'
    original.write_bytes(b'synthetic planner fixture')
    upload=flow.register_upload(original)['id']
    run=flow.create('计划删除测试',files=[upload])
    path='/api/runs/'+run['id']
    with TestClient(create_app(root,engine=flow)) as client:
        answer=client.post(path+'/chat',json=dict(question=QUERY))
        assert answer.status_code==200 and answer.json()['task_plan_id']
        assert client.get(path+'/task-plan').json()['plan']['steps'][1]['status']=='pending'
        plan_file=root/'runs'/run['id']/'task-plan.json'
        assert plan_file.is_file()
        assert client.delete(path).status_code==200
        assert not plan_file.exists() and original.is_file()
        assert client.get(path+'/task-plan').status_code==404


def test_extra_model_recommendation_is_not_queued(env,monkeypatch):
    proposal={'steps':[dict(tool='dpt',focus='上皮细胞'),dict(tool='subcluster',focus='上皮细胞')]}
    monkeypatch.setattr(tp.review,'_send',lambda *_:proposal)
    env.ask('请规划针对上皮细胞的拟时序',model=True)
    steps=env.plan()['steps']
    assert 'submission' in steps[1] and 'submission' not in steps[2]
    assert steps[2]['status']=='select'


def test_after_failed_job_needs_manual_confirmation(env):
    env.ask('请规划上皮细胞拟时序')
    submission=env.plan()['steps'][1]['submission']
    job=tp.ca.resolve(tp.ca.Request(**submission),env.cat)
    job.update(id='abc',status='failed')
    env.history.append(job)
    assert 'submission' not in env.plan()['steps'][1]
    assert '未完成' in env.plan()['steps'][1]['detail']
