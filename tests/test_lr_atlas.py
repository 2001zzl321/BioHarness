"""Data-independent tests for the multi-group LR worker and archive alignment."""
import csv
import hashlib
import json

import pytest

ad = pytest.importorskip('anndata')
np = pytest.importorskip('numpy')
pd = pytest.importorskip('pandas')
pytest.importorskip('matplotlib')
from scipy import sparse
from backend import cell_worker as worker


def make_request(tmp_path, *, dense=False, scope='all'):
    # First group has two columns for the same symbol expressed by *one* cell.
    counts = np.array([[1,1,0,0,8], [0,0,0,0,10], [0,0,0,0,10]] +
                      [[0,0,4,2,4]]*3 + [[0,0,0,2,8]]*3, dtype=np.float32)
    obs = pd.DataFrame({'cluster':np.repeat(['0','1','2'],3)},index=['+cell']+[f'x{i}' for i in range(1,9)])
    var = pd.DataFrame({'gene_symbol':['lig','LIG','R1','R2','HOUSE']},index=list('abcde'))
    data = ad.AnnData(sparse.csr_matrix(counts), obs=obs, var=var)
    data.layers['counts'] = counts if dense else data.X.copy()
    source = tmp_path/'rna.h5ad'
    data.write_h5ad(source)
    pairs = b'ligand,receptor\nLIG,R1\nLIG,R2\n'
    (tmp_path/'lrc2p.csv').write_bytes(pairs)
    (tmp_path/'provenance.json').write_text(json.dumps({'lrc2p.csv':{'sha256':hashlib.sha256(pairs).hexdigest()}}))
    return dict(source=source,out=tmp_path/'out',resources=tmp_path,scope=scope,tools=['lr'],
                groups=[dict(name=name,clusters=[str(i)],n_cells=3)
                        for i,name in enumerate(['=unsafe','接收群','第三群'])],
                params={'lr_min_cells':3,'min_pct':1/3,'lr_top':1})


@pytest.mark.parametrize('dense',[False,True])
def test_directional_pair_export_and_counts(tmp_path,dense):
    req = make_request(tmp_path,dense=dense)
    result = worker.run(req)
    assert result['ok']
    item = result['results'][0]
    assert item['tool']=='lr'
    assert '=unsafe' not in item['summary']+str(result['warnings'])
    edges = {(e['source'],e['target']):e for e in item['network']['edges']}
    assert len(edges)==6
    assert edges[0,1]['count']==2 and edges[1,0]['count']==0 and edges[0,2]['count']==1
    assert len(edges[0,1]['top'])==1 and edges[0,1]['top'][0][:2]==['LIG','R1']
    assert edges[0,1]['score']==pytest.approx(np.sqrt(2000/3 * 4000)+np.sqrt(2000/3 * 2000))
    with (req['out']/'lr.csv').open(encoding='utf-8-sig') as stream:
        records=list(csv.DictReader(stream))
    assert len(records)==3
    assert float(records[0]['ligand_pct'])==pytest.approx(1/3)
    assert float(records[0]['ligand_mean'])==pytest.approx(2000/3)
    assert (req['out']/'lr_nodes.csv').read_text(encoding='utf-8-sig').splitlines()[1].startswith("0,'=unsafe")
    assert len((req['out']/'lr_edges.csv').read_text().splitlines())==7
    assert (req['out']/'lr.png').read_bytes().startswith(b'\x89PNG')


def test_focus_self_and_empty_hits(tmp_path):
    req=make_request(tmp_path,scope='focus')
    req['params'].update(min_pct=.34,lr_self=1)
    item=worker.run(req)['results'][0]
    assert item['rows']==[]
    edges=item['network']['edges']
    assert {(e['source'],e['target']) for e in edges}=={(0,0),(0,1),(1,0),(0,2),(2,0)}
    assert all(not e['top'] and not e['score'] and not e['count'] for e in edges)


def test_subcluster_cell_alignment_overlap_and_parent_checks(tmp_path):
    obs=pd.DataFrame({'cluster':['5']*6+['3']*4},index=['@a',' +b','c','d','e','f','g','h','i','j'])
    table=pd.DataFrame({'cell_id':obs.index[:6],'subcluster':['2','3']*3,'source_cluster':['5']*6})
    worker.write_table(tmp_path,'subclusters',table.iloc[::-1])
    first=dict(name='Part 2',clusters=['5'],n_cells=3,subcluster='2',subset_file=tmp_path/'subclusters.csv')
    second=dict(first,name='Part 3',subcluster='3')
    other=dict(name='Other',clusters=['3'],n_cells=4)
    nodes,labels=worker._atlas_membership(obs,[first,other,second],'focus',3,[])
    assert [n['n_cells'] for n in nodes]==[3,4,3]
    assert labels.tolist()==[0,2,0,2,0,2,1,1,1,1]
    for conflict in [dict(name='Parent',clusters=['5']),first]:
        with pytest.raises(worker.InputError,match='重复'):
            worker._atlas_membership(obs,[first,conflict],'multi',3,[])
    with pytest.raises(worker.InputError,match='父群'):
        worker._atlas_membership(obs,[dict(first,clusters=['3']),other],'multi',3,[])
    with pytest.raises(worker.InputError,match='实际细胞数'):
        worker._atlas_membership(obs,[dict(first,n_cells=4),other],'multi',3,[])
    table.loc[0,'cell_id']='missing'
    worker.write_table(tmp_path,'subclusters',table)
    with pytest.raises(worker.InputError,match='原始簇'):
        worker._atlas_membership(obs,[first,other],'multi',3,[])


def test_group_size_filter_and_limit():
    obs=pd.DataFrame({'cluster':['tiny']+['b']*3+['c']*4+['d']},index=list('abcdefghi'))
    groups=[dict(name=i,clusters=[i]) for i in ['tiny','b','c']]
    warnings=[]
    nodes,labels=worker._atlas_membership(obs,groups,'multi',3,warnings)
    assert [(x['id'],x['original_index']) for x in nodes]==[(0,1),(1,2)]
    assert labels.tolist()==[-1,0,0,0,1,1,1,1,-1] and 'tiny' not in str(warnings)
    with pytest.raises(worker.InputError,match='焦点'):
        worker._atlas_membership(obs,groups,'focus',3,[])
    with pytest.raises(worker.InputError,match='剩余'):
        worker._atlas_membership(obs,groups,'all',4,[])
    groups=[dict(name=str(i),clusters=[str(i)]) for i in range(41)]
    obs=pd.DataFrame({'cluster':np.repeat([g['name'] for g in groups],3)})
    with pytest.raises(worker.InputError,match='40'):
        worker._atlas_membership(obs,groups,'all',3,[])


@pytest.mark.parametrize('name,value', [('lr_min_cells',2),('lr_top',11),('lr_self',.5),('min_pct',1.1)])
def test_invalid_network_thresholds(name,value):
    with pytest.raises(worker.InputError):
        worker.validate_params({name:value})
