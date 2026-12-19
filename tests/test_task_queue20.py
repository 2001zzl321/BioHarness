"""End-to-end plan controller with deterministic worker completions and no external traffic."""
from types import SimpleNamespace
import pytest
from backend import task_plan as tp, pseudobulk as pb
from test_task_plan18 import env


@pytest.fixture
def queue(env,monkeypatch):
    jobs=next(c.cell_contents for r in env.client.app.routes if getattr(r,'path','').endswith('/task-plan')
              for c in r.endpoint.__closure__ if hasattr(c.cell_contents,'lock'))
    work=[]
    children=[]
    calls=[]
    jobs.flow=env.flow
    monkeypatch.setattr(pb,'catalogue',lambda *_:env.cat)
    monkeypatch.setattr(tp.cp,'catalogue',lambda *_:dict(env.cat,groups=env.cat['groups'].copy()))
    jobs.extend=lambda rid,cat,*_: cat['groups'].extend(children)
    jobs.pool=SimpleNamespace(submit=lambda fn,*args:work.append(lambda:fn(*args)))
    def submit(rid,req):
        spec=tp.ca.resolve(req,dict(env.cat,groups=env.cat['groups']+children))
        job=dict(spec,status='running',id=f'{len(calls)+1:020d}')
        calls.append(req)
        env.history.insert(0,job)
        return job
    jobs.submit=submit
    def finish(status='completed',tags='01'):
        j=env.history[0]
        j['status']=status
        if status=='completed' and 'subcluster' in j['tools']:
            parent=j['groups'][0]
            for tag in tags:
                children.append(dict(id='z'+j['id']+'-'+tag,subcluster=tag,name='亚簇 '+tag,parent_ids=[parent['id']],
                            subset_job=j['id'],parent_names=[parent['name']],clusters=parent['clusters'],kind='derived',n_cells=125))
        work.pop(0)()
    def command(action='start',ticket=None):
        return env.client.post('/api/runs/'+env.run['id']+'/task-plan/control',
                         json=dict(action=action,ticket=ticket or env.plan()['sequence']['ticket']))
    env.calls=calls
    env.finish=finish
    env.command=command
    return env


CHAIN='先对 T 细胞重聚类，分辨率0.8，再对亚簇1和0做功能富集，FDR 0.01'
TWO='先对 T 细胞重聚类，然后对上皮细胞做拟时序'


def test_conditional_queue_resolves_exact_new_ids_and_preserves_direction(queue):
    queue.ask(CHAIN)
    plan=queue.plan()
    assert plan['sequence']['count']==2
    assert plan['steps'][-1]['conditional']['tags']==['1','0']
    assert not queue.calls
    assert queue.command().status_code==200
    assert len(queue.calls)==1
    assert queue.command().status_code==409
    queue.finish()
    assert len(queue.calls)==2
    assert queue.calls[1].groups==['z00000000000000000001-1','z00000000000000000001-0']
    assert queue.calls[1].params['fdr']==.01
    queue.finish()
    assert queue.plan()['sequence']['count']==0
    assert all(s['status']=='complete' for s in queue.plan()['steps'])


@pytest.mark.parametrize('case',['pause','binding','plan','fail','missing','approval'])
def test_interruption_never_submits_followups(queue,case):
    queue.ask(CHAIN)
    assert queue.command().status_code==200
    if case=='pause':
        assert queue.command('pause').status_code==200
    if case=='binding':
        queue.cat.update(binding='3'*64)
    if case=='plan':
        queue.ask(TWO)
    if case=='approval':
        queue.run.update(status='awaiting_approval',stage='review')
    queue.finish('failed' if case=='fail' else 'completed',tags='0' if case=='missing' else '01')
    assert len(queue.calls)==1
    assert not queue.plan()['sequence']['running']
    if case=='pause':
        assert queue.plan()['sequence']['count']==1
        assert queue.command().status_code==200
        assert queue.calls[-1].tools==['de','ora']
        queue.finish()


def test_only_original_approved_steps_allowed(queue):
    queue.ask(TWO)
    ticket=queue.plan()['sequence']['ticket']
    queue.ask('修改计划，分辨率改成 0.9')
    assert queue.command(ticket=ticket).status_code==409
    assert not queue.calls
    assert queue.command().status_code==200
    queue.finish()
    assert queue.calls[1].tools==['dpt']
    queue.finish()
    assert queue.plan()['sequence']['count']==0


@pytest.mark.parametrize('prompt,groups,ora',[
    ('做 T 细胞的多样本差异表达',['b'],False),
    ('对上皮细胞按供体比较差异基因，再做功能富集',['a'],True),
    ('比较 T 和 B 细胞配对差异分析，做功能富集',['b','d'],True),
    ('对 T 细胞做 pseudobulk',['b'],False),
    ('按样本做差异分析',[],False),
])
def test_donor_analysis_requires_explicit_design(queue,prompt,groups,ora):
    assert queue.ask(prompt)['task_plan_id']
    plan=queue.plan()
    assert [s['id'] for s in plan['steps']]==['rna','pseudobulk']
    step=plan['steps'][1]
    assert step['status']=='manual' and step['action']['id']=='pseudobulk'
    spec=step['action']['plan']
    assert spec['groups']==groups and spec['ora']==ora
    assert not plan['sequence']['ticket']


def test_design_after_reclustering(queue):
    queue.ask('先对 T 细胞重聚类，再对亚簇 0 和 1 做多供体差异表达与富集，FDR 0.02')
    assert queue.plan()['sequence']['count']==1
    assert queue.command().status_code==200
    queue.finish()
    row=queue.plan()['steps'][-1]
    assert row['id']=='pseudobulk' and row['status']=='manual'
    spec=row['action']['plan']
    assert spec['groups']==['z00000000000000000001-0','z00000000000000000001-1']
    assert spec['ora'] and spec['params']=={'fdr':.02}
    assert len(queue.calls)==1


def test_model_cannot_redirect_donor_analysis_to_cell_level(queue,monkeypatch):
    monkeypatch.setattr(tp.review,'_send',lambda *_:dict(steps=[dict(tool='de')]))
    assert queue.ask('做 T 细胞的多样本差异表达',model=True)['mode']=='local'
    assert queue.plan()['steps'][1]['id']=='pseudobulk'


@pytest.mark.parametrize('focus,expected',[('T 细胞','hybrid'),('B 细胞','local')])
def test_donor_model_enrichment_never_starts_cell_level_ora(queue,monkeypatch,focus,expected):
    monkeypatch.setattr(tp.review,'_send',lambda *_:dict(steps=[
        dict(tool='pseudobulk',focus='T 细胞'),dict(tool='ora',focus=focus)]))
    reply=queue.ask('对 T 细胞进行多供体差异表达和功能富集',model=True)
    assert reply['mode']==expected
    step=queue.plan()['steps'][-1]
    assert step['id']=='pseudobulk' and step['status']=='manual'
    assert step['action']['plan']['ora'] and not queue.plan()['sequence']['ticket']
