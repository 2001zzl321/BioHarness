"""Check per-version integrity, original-cluster attribution and nested group selection."""
from pathlib import Path

import pytest
from backend import subsets
from backend.cell_analysis import Request, resolve
from backend.engine import _sha


def parent(key='t1'):
    return dict(id=key, name='T cells', clusters=['0','1','2'], n_cells=7,
                source='人工确认', kind='type')


def make_batch(tmp_path):
    summary=tmp_path/'summary.csv'
    assignments=tmp_path/'map.csv'
    summary.write_text('subcluster,n_cells,A,B,detection_markers\n0,3,3,0,ABC\n1,4,4,0,XYZ\n',encoding='utf-8-sig')
    assignments.write_text('cell_id,source_cluster,subcluster,group,sample_id\n'
            'x0,0,0,A,S1\nx1,1,0,A,S1\nx2,1,0,A,S2\n'
            'x3,1,1,A,S2\nx4,2,1,A,S2\nx5,2,1,A,S2\nx6,2,1,A,S2\n',encoding='utf-8-sig')
    job=dict(id='a'*20,groups=[parent()],params={'resolution':.55},created_at='2026-12-15')
    return job,summary,assignments


def read_batch(batch):
    return subsets.descendants(*batch,_sha(batch[-1]))


def test_per_version_statistics_and_depth(tmp_path):
    job,summary,mapping=batch=make_batch(tmp_path)
    x,y=read_batch(batch)
    assert x['clusters']==['0','1'] and x['source_counts']=={'0':1,'1':2}
    assert x['n_samples']==2 and x['sample_top_fraction']==pytest.approx(2/3)
    assert y['n_samples']==1 and y['sample_top_fraction']==1
    assert x['parent_names']==['T cells'] and x['parent_ids']==['t1']
    assert x['subset_path']==['a'*20]
    version=subsets.describe([parent(),x,y])[0]
    assert version['n_cells']==7 and [g['n'] for g in version['children']]==[3,4]
    summary.write_text('subcluster,n_cells,A,B,detection_markers\n0,3,3,0,G\n')
    mapping.write_text('cell_id,source_cluster,subcluster,group\nx0,0,0,A\nx1,1,0,A\nx2,1,0,A\n')
    job.update(id='b'*20,groups=[x])
    child,=read_batch(batch)
    assert child['parent_ids']==[x['id']] and child['subset_path']==['a'*20,'b'*20]
    assert child['n_samples']==0 and child['sample_top_fraction'] is None


@pytest.mark.parametrize('old,new',[
    ('x0,0,0,A','x1,0,0,A'), ('x0,0,0,A','x0,0,0,B'),
    ('x2,1,0,A','x2,1,1,A'), ('x0,0,0,A','x0,9,0,A'),
])
def test_invalid_row_never_reuses_cached_aggregates(tmp_path,old,new):
    job,summary,mapping=batch=make_batch(tmp_path)
    assert len(read_batch(batch))==2
    mapping.write_text(mapping.read_text(encoding='utf-8-sig').replace(old,new))
    with pytest.raises(ValueError):
        read_batch(batch)


def test_version_separation_and_source_root(tmp_path):
    job,_,_=batch=make_batch(tmp_path)
    x,y=read_batch(batch)
    job.update(id='b'*20)
    alt=read_batch(batch)
    cat=dict(groups=[parent(),x,y,*alt],binding='b'*64,source_id='r',revision='v')
    def select(groups):
        return resolve(Request(binding=cat['binding'],groups=[g['id'] for g in groups],tools=['ora']), cat)
    assert select([y,x])['tools']==['de','ora']
    assert select([y,x])['groups']==[y,x]
    for pair in ([x,x],[x,parent()],[x,alt[1]]):
        with pytest.raises(ValueError):
            select(pair)

