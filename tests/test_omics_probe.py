"""Small assay fixtures validate coverage, pairing, privacy and input guards."""
import json
from pathlib import Path
import subprocess
import sys

import pytest

h5py = pytest.importorskip('h5py')
np = pytest.importorskip('numpy')
from backend.omics_probe import Invalid, SPOTS, probe


def inputs(*files):
    return {'files':[{'path':str(f.resolve()), 'name':f.name} for f in files]}


def metrics(result):
    assert result['ok']
    assert all(check['status'] in ('pass','warn','block') for check in result['checks'])
    return {m['label']:m['value'] for m in result['metrics']}


def make10x(path, barcodes=('AAA-1','BBB-1','CCC-1'), tags=('Gene Expression',), matrix=None):
    if matrix is None:
        matrix = np.ones((len(barcodes),len(tags)),dtype=int)
    cols,rows = np.nonzero(matrix)
    with h5py.File(path,'w') as f:
        m = f.create_group('matrix')
        m['shape'] = [len(tags),len(barcodes)]
        m['data'] = matrix[cols,rows]
        m['indices'] = rows
        m['indptr'] = np.r_[0,np.cumsum(np.bincount(cols,minlength=len(barcodes)))]
        m['barcodes'] = list(barcodes)
        feat = m.create_group('features')
        feat['feature_type'] = list(tags)
        feat['id'] = [f'f{i}' for i in range(len(tags))]
        feat['name'] = [f'n{i}' for i in range(len(tags))]
    return path


def test_multiome_adt_and_empty_columns(tmp_path):
    h5 = make10x(tmp_path/'mix.h5', tags=['Gene Expression','Peaks','Antibody Capture','Custom'],
                 matrix=np.array([[3,0,2,0],[1,4,2,1],[0,0,0,0]]))
    out = probe(inputs(h5))
    m = metrics(out)
    assert m['各模态均有信号']=='1 / 3（33.3%）'
    assert m['其他特征']=='1'
    assert set(out['methods'])=={'multiome','cite','qc'}
    assert 'AAA-1' not in json.dumps(out)


def test_chunk_boundary(tmp_path):
    # Make one large column spanning two blocks plus an empty column.
    h5 = make10x(tmp_path/'mix.h5',tags=['Gene Expression','Peaks'])
    with h5py.File(h5,'r+') as f:
        m = f['matrix']
        for k in ('data','indices','indptr'):
            del m[k]
        step = 512*1024
        m['data'] = np.ones(step+3,dtype=np.int8)
        m['indptr'] = [0,0,step+1,step+3]
        m['indices'] = np.r_[np.zeros(step,dtype=np.int8),1,1,0]
    assert metrics(probe(inputs(h5)))['各模态均有信号']=='2 / 3（66.7%）'


def test_cross_library_exact_barcode_names_only(tmp_path):
    a = make10x(tmp_path/'rna.h5')
    b = make10x(tmp_path/'atac.h5',barcodes=['CCC-1','AAA-2','DEF-1'],tags=['Peaks'])
    result = probe(inputs(a,b))
    assert metrics(result)['同名条码']=='1'
    assert 'multiome' in result['methods']
    assert any(c['status']=='warn' and '样本' in c['title'] for c in result['checks'])
    with pytest.raises(Invalid):
        probe(inputs(a,a))


def test_duplicate_and_link_rejected(tmp_path):
    a = make10x(tmp_path/'dup.h5',barcodes=['same','same'])
    with pytest.raises(Invalid,match='重复条码'):
        probe(inputs(a))
    b = make10x(tmp_path/'linked.h5')
    with h5py.File(b,'r+') as f:
        del f['matrix/barcodes']
        f['matrix/barcodes'] = h5py.ExternalLink('missing.h5','/outside')
    with pytest.raises(Invalid,match='链接'):
        probe(inputs(b))


def test_visium_legacy_and_shuffled_header(tmp_path):
    matrix = make10x(tmp_path/'filtered.h5')
    positions = tmp_path/'tissue_positions_list.csv'
    positions.write_text('AAA-1,1,1,0,10,12\nBBB-1,0,1,2,18,20\nCCC-2,1,2,1,15,30\n',encoding='utf8')
    result = probe(inputs(positions,matrix))
    assert metrics(result)['匹配到坐标']=='2 / 3（66.7%）'
    assert metrics(result)['组织内匹配']=='1 / 2（50.0%）'
    positions.write_text(','.join(reversed(SPOTS))+'\n12,10,1,2,1,AAA-2\n',encoding='utf-8-sig')
    result = probe(inputs(matrix,positions))
    assert any(c['status']=='block' for c in result['checks'])
    assert 'AAA-2' not in json.dumps(result)
    assert metrics(probe(inputs(positions)))['空间点数']=='1'


def test_spatial_h5ad(tmp_path):
    p = tmp_path/'spatial.h5ad'
    with h5py.File(p,'w') as f:
        f['X'] = np.zeros((3,2))
        f['obs/_index'] = ['spot1','spot2','spot3']
        f['var/_index'] = ['feature1','feature2']
        f['obsm/spatial'] = np.array([[0,1],[np.nan,55],[2,3]])
    out = probe(inputs(p))
    assert 'spatial' in out['methods']
    assert metrics(out)['有效坐标']=='2 / 3（66.7%）'
    with h5py.File(p,'r+') as f:
        del f['obsm/spatial']
        f['obsm/spatial'] = np.ones((2,2))
    with pytest.raises(Invalid,match='spatial'):
        probe(inputs(p))


def test_proteomics_maxquant(tmp_path):
    f = tmp_path/'proteinGroups.txt'
    f.write_text('Protein IDs\tIntensity 1\tLFQ intensity private_A\tLFQ intensity private_B\tReverse\n'
                 'secret_A\t10\t0\t4\t\nsecret_B\t5\tNA\t3\t\nsecret_D\t1\t2\t3\t+\n',encoding='utf8')
    r = probe(inputs(f))
    m = metrics(r)
    assert m['样本列数']=='2' and m['可用行数']=='2'
    assert m['零值占比']==m['缺失占比']=='1 / 4（25.0%）'
    assert 'secret_' not in json.dumps(r) and 'private_' not in json.dumps(r)
    f.write_text('Protein\tA\tB\nP1\t100\tnan\nP2\t200\tbad\n',encoding='utf8')
    assert any(c['status']=='block' for c in probe(inputs(f))['checks'])


def test_worker_stdin_and_error_redaction(tmp_path):
    p = tmp_path/'patient_name.csv'
    p.write_text('Protein,A,B\nID1,1,2\nID2,3,4\n',encoding='utf8')
    script = Path(__file__).resolve().parents[1]/'backend'/'omics_probe.py'
    def request():
        proc = subprocess.run([sys.executable,'-B','-X','utf8',str(script)],timeout=30,check=True,
                              input=json.dumps(inputs(p)).encode(),capture_output=True)
        assert p.name.encode() not in proc.stdout
        return json.loads(proc.stdout)
    assert request()['methods']==['proteomics']
    p.write_text('X,Y,Z\n1,2,3\n',encoding='utf8')
    assert request()['ok'] is False
