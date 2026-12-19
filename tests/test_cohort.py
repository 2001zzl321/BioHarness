"""Exercise donor statistics and end-to-end retrieval from synthetic archived runs."""
import json
from hashlib import sha256
from uuid import uuid4

import pytest
from fastapi.testclient import TestClient

from backend.app import create_app
from backend.cell_planner import catalogue
from backend.cohort import compare

PAIR = ('T', 'B')
REVERSE = ('B', 'T')


def samples(n, paired=False):
    return {(condition, str(i) if paired else condition+str(i)):
            {PAIR: (0 if condition == 'A' else 10), REVERSE: 7}
            for condition in 'AB' for i in range(n)}


@pytest.mark.parametrize('paired,n,trials,p', [
    (False, 3, 20, 2/20), (True, 3, 8, 2/8),
    (False, 5, 252, 2/252), (True, 7, 128, 2/128),
])
def test_exact_two_sided_permutation_and_bh(paired,n,trials,p):
    result = compare(samples(n,paired), paired, .05)
    effect, null = result['rows']
    assert result['trials'] == trials and result['seed'] is None
    assert effect['delta'] == 10 and effect['p'] == result['minimum_p'] == p
    assert effect['q'] == 2*p and effect['passed'] == (2*p <= .05)
    assert null['delta'] == 0 and null['p'] == null['q'] == 1
    assert result['passed'] == (2*p <= .05)
    assert ('最小 P' in result['method']) == (p>.05)


def test_unbalanced_independent_donors():
    data = samples(4)
    del data['A','A1']
    result = compare(data,False,.05)
    assert result['n_a']==3 and result['n_b']==4
    assert result['rows'][0]['p'] == 1/35


@pytest.mark.parametrize('paired', [True, False])
def test_sampled_permutations_reproducible_positive_p(paired):
    data = samples(14,paired)
    result = compare(data,paired,.05)
    assert result == compare(dict(reversed(list(data.items()))),paired,.05)
    assert result['seed']==42 and result['trials']==4095
    assert 1/4096 <= result['rows'][0]['p'] < .05
    assert result['rows'][1]['q']==1


def test_insufficient_donors_keep_measured_zero_omit_untested():
    data = samples(2)
    del data['B','B0'][REVERSE]
    result = compare(data,False,.05)
    assert result['omitted']==1 and len(result['rows'])==1
    assert result['trials']==0 and result['minimum_p'] is None
    item=result['rows'][0]
    assert item['p'] is item['q'] is None and item['values']==[0,0,10,10]
    assert not item['passed']


@pytest.mark.parametrize('data,paired,reason',[
    (samples(2,True),False,'配对'), (samples(3),True,'配对'),
    ({('A','x'):{PAIR:1}},False,'条件'),
    ({('A','x'):{PAIR:1},('B','y'):{REVERSE:1}},False,'方向'),
    ({('A','x'):{PAIR:1},('B','y'):{PAIR:float('nan')}},False,'无效')
])
def test_reject_invalid_comparison(data,paired,reason):
    with pytest.raises(ValueError,match=reason):
        compare(data,paired,.05)


@pytest.fixture
def client(tmp_path):
    app = create_app(tmp_path/'data')
    with TestClient(app) as http:
        yield http


def make_run(client, key, condition, *, matrix=None, archive=None, merged=False,
             min_pct=.1, count=3, reverse_order=False, fault=None):
    """Real Harness/CellJobs paths, Store records, SHA-verified receipts, no RNA computation."""
    flow=client.app.state.engine
    matrixfile=flow.root.parent/(key+'.h5')
    matrixfile.write_text(matrix or 'matrix-'+key)
    upload=flow.register_upload(matrixfile)
    rid=flow.create(key,files=[upload['id']])['id']
    base=flow.root/'runs'/rid
    folder=base/'attempts'/uuid4().hex/'result'
    folder.mkdir(parents=True)
    (folder/'annotated.h5ad').write_text(archive or 'source-'+key)
    (folder/'audit.json').write_text('{}')
    (folder/'ranked_markers.tsv').write_text('gene\n')
    (folder/'cells.tsv').write_text('cell_id\tsample_id\nc1\tS1\nc2\t'+('S2' if merged else 'S1')+'\n')
    (folder/'clusters.tsv').write_text('cluster\tn_cells\tcell_type\n0\t12\tT\n1\t13\tB\n2\t4\tC\n')
    with flow.store.connection(write=True) as conn:
        run=flow.store.run(conn,rid)
        stage=flow._stage(run,'rna')
        stage.update(status='complete',result={'actual_analysis':True},
                     artifacts=flow._discover_artifacts('rna',folder))
        run.update(status='complete')
        flow._checkpoint(conn,run,'test_cohort')
    cat=catalogue(flow,flow.get(rid))
    groups=[g for g in cat['groups'] if g['kind']=='type']
    if reverse_order:
        groups.reverse()
    jid=uuid4().hex[:20]
    spec=dict(id=jid,run_id=rid,binding=cat['binding'],groups=groups,
              scope='all',tools=['lr'],created_at='2026-12-13',
              params=dict(min_pct=min_pct,lr_min_cells=10,lr_self=0,lr_top=10),
              references={'lrc2p.csv':'0'*64})
    nodes=[dict(id=i,name=g['name']) for i,g in enumerate(g for g in groups if g['n_cells']>=10)]
    a,b=(1,0) if reverse_order else (0,1)
    edges=[dict(source=a,target=b,count=count,score=count*.5),dict(source=b,target=a,count=0,score=0.)]
    result=dict(network=dict(nodes=nodes,edges=edges))
    receipt=dict(**spec,source_sha256=flow.annotation_source(rid)['sha256'],report={'results':[result]})
    if fault:
        fault(receipt)
    wd=base/'tools'/jid
    (wd/'out').mkdir(parents=True)
    payload=json.dumps(receipt).encode()
    (wd/'out'/'analysis.json').write_bytes(payload)
    files=[dict(name='analysis.json',sha256=sha256(payload).hexdigest())]
    (wd/'job.json').write_text(json.dumps(dict(**spec,status='completed',files=files)),encoding='utf8')
    return dict(job=jid,run=rid,donor=key,condition=condition)


def submit(client,*rows,**kwargs):
    return client.post('/api/cohort',json={'entries':list(rows),'confirmed':True,**kwargs})


def test_api_legacy_quick_graphs_align_by_name(client):
    left=make_run(client,'D1','A',count=3)
    right=make_run(client,'D2','B',count=9,reverse_order=True)
    listings=client.get('/api/cohort').json()['choices']
    assert {item['run'] for item in listings}=={left['run'],right['run']}
    for metric,change in [('score',3),('count',6)]:
        response=submit(client,left,right,metric=metric)
        assert response.status_code==200,response.text
        result=response.json()
        assert result['n_a']==result['n_b']==1
        assert result['rows'][0]['source']=='T' and result['rows'][0]['delta']==change
        assert result['rows'][1]['delta']==0
        assert not result['trials']
        assert len(result['provenance'])==2
        assert 'cell_id' not in response.text and 'matrix-' not in response.text
    assert submit(client,left,right,confirmed=False).status_code==400
    assert submit(client,left,right,fdr=0).status_code==422
    assert submit(client,left,right,metric='arbitrary').status_code==422
    assert submit(client,left,{**right,'donor':'other name'}).status_code==422
    assert submit(client,left,{**right,'donor':'d1'}).status_code==400
    assert submit(client,left,{**right,'donor':'d1'},paired=True).status_code==200
    assert submit(client,left,{**left,'condition':'B','donor':'D3'}).status_code==400
    path=client.app.state.engine.root/'runs'/left['run']/'tools'/left['job']/'out'/'analysis.json'
    path.write_bytes(b'{}')
    assert submit(client,left,right).status_code==404


@pytest.mark.parametrize('option,reason',[
    ({'matrix':'matrix-X'},'同一矩阵'),({'archive':'source-X'},'同一 RNA'),
    ({'merged':True},'多个样本'),({'min_pct':.12},'检出率'),
    ({'fault':lambda d:d.update(run_id='a'*32)},'凭据'),
    ({'fault':lambda d:d['report']['results'][0].update(statistics={'sample_count':2})},'合并归档'),
    ({'fault':lambda d:d['report']['results'][0]['network']['edges'][0].update(source=-1)},'编号'),
    ({'fault':lambda d:d['report']['results'][0]['network']['edges'][0].update(source=1,target=0)},'重复'),
    ({'fault':lambda d:d['report']['results'][0]['network']['nodes'][0].update(name='B')},'节点'),
])
def test_api_prevents_pseudoreplication_and_malformed_archives(client,option,reason):
    response=submit(client,make_run(client,'X','A'),make_run(client,'Y','B',**option))
    assert response.status_code==400,response.text
    assert reason in response.json()['detail']
