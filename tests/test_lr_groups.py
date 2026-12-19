"""Network selection boundaries and provenance of reused subclusters."""
from types import SimpleNamespace

import pytest
from pydantic import ValidationError

from backend.cell_analysis import CellJobs, Request, resolve


def group(key, clusters, count, kind='type'):
    return dict(id=key, name=key.upper(), n_cells=count, clusters=clusters, kind=kind, source='人工确认')


@pytest.fixture()
def cat():
    return dict(binding='a'*64, source_id='0'*32, revision='2'*32, groups=[
        group('ta', ['1','3'], 53), group('tb',['4'],32), group('tc',['5'],10), group('td',['6'],7),
        group('c1',['1'],13,'cluster'), group('c3',['3'],40,'cluster'), group('c4',['4'],32,'cluster'),
        group('c5',['5'],10,'cluster'), group('c6',['6'],7,'cluster'),
    ])


def request_for(cat, groups, scope='multi', **options):
    return Request(**dict({'binding':cat['binding'], 'groups':groups, 'scope':scope, 'tools':['lr']}, **options))


def test_scope_and_parameter_validation(cat):
    selection = ['tc','tb','ta','td']
    spec = resolve(request_for(cat, selection, 'all'), cat)
    assert spec['params']=={'lr_min_cells':10,'lr_top':10,'lr_self':0,'min_pct':.1}
    assert spec == resolve(request_for(cat,selection[::-1], 'all'),cat)
    focus = resolve(request_for(cat, selection, 'focus'),cat)
    assert focus['groups'][0]['id']=='tc'
    assert focus == resolve(request_for(cat, ['tc','ta','td','tb'], 'focus'),cat)
    pair = resolve(request_for(cat, ['tb','ta'], 'pair'), cat)
    assert pair['params']=={'min_pct':.1}
    assert [g['id'] for g in pair['groups']]==['tb','ta']
    for data in [
        dict(groups=['ta','tb'], scope='all'),                     # incomplete
        dict(groups=['c1','c3','tb','tc','td'], scope='all'),      # mixed levels
        dict(groups=['ta','ta']), dict(groups=['ta','c3']),         # overlaps
        dict(groups=['tb','tc'],tools=['de','lr']),
        dict(groups=['ta']), dict(groups=['tb','tnone']),
        dict(groups=['td','ta','tb'],scope='focus'),               # focus too small
        dict(groups=['ta','td']), dict(groups=['ta','tb'],binding='d'*64),
        dict(groups=selection,scope='pair'),
    ]:
        with pytest.raises(ValueError):
            resolve(request_for(cat,**data), cat)
    for key,value in [('lr_min_cells',2), ('lr_top',11), ('lr_self',.5), ('lr_top',2.5)]:
        with pytest.raises(ValueError):
            resolve(request_for(cat,selection,params={key:value}),cat)
    with pytest.raises(ValidationError):
        request_for(cat,selection,subset_file='not-accepted')
    with pytest.raises(ValidationError):
        request_for(cat,selection,'other')


def test_network_capacity_after_threshold(cat):
    cat['groups'] = [group(f't{i}',[str(i)],10) for i in range(41)]
    req = request_for(cat,[g['id'] for g in cat['groups']],'all')
    with pytest.raises(ValueError):
        resolve(req,cat)
    cat['groups'][0]['n_cells']=9
    assert resolve(req,cat)['scope']=='all'


def test_extend_links_derived_groups_to_matching_parents_only(tmp_path,cat,monkeypatch):
    rid='c'*32
    jid='d'*20
    other='e'*20
    jobs=CellJobs(SimpleNamespace())
    path=tmp_path/'summary.csv'
    path.write_text('subcluster,n_cells,A,B,detection_markers\n0,23,23,0,G1\n'
                    '1,12,12,0,G2\n2,50,18,32,G3\n', encoding='utf-8-sig')
    assignments=tmp_path/'subclusters.csv'
    with assignments.open('w',encoding='utf8') as f:
        f.write('cell_id,source_cluster,subcluster,group\n')
        for i in range(85):
            tag='0' if i<23 else '1' if i<35 else '2'
            side='A' if i<53 else 'B'
            cluster='4' if side=='B' else '1' if i%2 else '3'
            f.write(f'cell{i},{cluster},{tag},{side}\n')
    called=[]
    def mock_file(run_id,job_id,name):
        assert run_id==rid
        if name=='subclusters.csv':
            return assignments
        assert name=='subcluster_summary.csv'
        called.append(job_id)
        if job_id==other:
            raise KeyError('unavailable')
        return path
    monkeypatch.setattr(jobs,'file',mock_file)
    job=dict(id=jid,status='completed',tools=['subcluster'],binding=cat['binding'],
             groups=cat['groups'][:2],created_at='2026-01-01')
    history=[job,dict(job,id=other),dict(job,binding='b'*64),dict(job,tools=['lr']),dict(job,status='failed')]
    try:
        jobs.extend(rid,cat,history=history)
    finally:
        jobs.close()
    assert called==[jid,other] and cat['unavailable']==[other]
    derived=[g for g in cat['groups'] if g['kind']=='derived']
    assert len(derived)==3 and derived[0]['n_cells']==23
    assert derived[0]['clusters']==['1','3'] and derived[2]['clusters']==['1','3','4']
    assert all(g['subset_job']==jid and 'subset_file' not in g for g in derived)
    first, second, mixed = [g['id'] for g in derived]
    assert resolve(request_for(cat,[first,second,'tb'],'focus'),cat)['groups'][0]['id']==first
    assert resolve(request_for(cat,[mixed,'tc']),cat)['scope']=='multi'
    for scope, selection in [('pair',[first,'tb']),('multi',[first,'ta']),('multi',[mixed,'tb']),
                             ('multi',[first,first]),('all',[first,second,mixed])]:
        with pytest.raises(ValueError):
            resolve(request_for(cat,selection,scope),cat)
