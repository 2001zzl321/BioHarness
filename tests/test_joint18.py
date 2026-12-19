"""Local regression checks for the v0.1.8 multiple-library RNA input path."""
import csv
import gzip
import hashlib
import io
import json
from pathlib import Path
import sys

import pytest

from backend import batch_probe, rna_batch, skills
from backend.engine import Harness


def upload(root, rel, kind, data):
    path = root / rel
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_bytes(data)
    return dict(relative=rel, relative_path=rel, kind=kind, name=path.name,
                size=len(data), sha256=hashlib.sha256(data).hexdigest())


def mex(root, folder, *, prefix='', genes=6, cells=2, weight=1, shift=0, gz=True):
    # Deliberately share barcodes across libraries, as often occurs with 10x data.
    counts = f'%%MatrixMarket matrix coordinate integer general\n{genes} {cells} {genes*cells}\n'
    counts += ''.join(f'{g} {c} {weight if g == 1 else 1}\n'
                      for c in range(1, cells+1) for g in range(1, genes+1))
    features = ''.join(f'g{g+shift}\t{"MT-A" if g == 0 else "G"+str(g)}\tGene Expression\n'
                       for g in range(genes))
    barcodes = ''.join(f'private-cell-{c}-1\n' for c in range(cells))
    parts = [('matrix', 'matrix.mtx', counts), ('barcodes', 'barcodes.tsv', barcodes),
             ('features', 'features.tsv', features)]
    return [upload(root, f'{folder}/{prefix}{name}' + ('.gz' if gz else ''), role,
                   gzip.compress(data.encode(), mtime=0) if gz else data.encode())
            for role, name, data in parts]


def test_joint_geo_preflight_and_staging(tmp_path):
    pytest.importorskip('scipy')
    files = (mex(tmp_path, 'GSE/3C7D1L', genes=201, cells=10, weight=20, shift=1, gz=False)
             + mex(tmp_path, 'GSE/3B3E9L', genes=201, cells=10))
    items = rna_batch.group(files, tmp_path.joinpath)
    progress = tmp_path / 'progress.json'
    receipt = skills.verify_rna(items, dict(source_root=tmp_path, python=sys.executable, progress=progress))
    assert receipt['status'] == 'WARN', receipt
    assert receipt['format'] == '10x_joint' and not receipt['actual_analysis']
    assert (receipt['n_samples'], receipt['n_cells'], receipt['n_features']) == (2, 20, 200)
    assert receipt['n_stored_values'] == 4020
    assert [(s['sample_id'], s['median_genes'], s['preset_pass']) for s in receipt['samples']] == [
        ('3B3E9L', 201, 10), ('3C7D1L', 201, 0)]
    assert [s['median_mt'] for s in receipt['samples']] == [0.5, 9.09]
    assert 'private-cell' not in json.dumps(receipt)
    event = json.loads(progress.read_text(encoding='utf8'))
    assert (event['index'], event['count'], event['name']) == (2, 2, '3C7D1L')
    plan = skills.plan_rna(receipt)
    assert plan['status'] == 'WARN', plan
    assert plan['accepted_input']['samples'] == receipt['samples']
    stage = tmp_path / 'stage'
    stage.mkdir()
    sheet = rna_batch.stage_joint(items, receipt['files'], plan['accepted_input'], stage, sys.executable, progress)
    with sheet.open(encoding='utf8', newline='') as stream:
        rows = list(csv.DictReader(stream))
    assert [r['sample_id'] for r in rows] == ['3B3E9L', '3C7D1L']
    for row, item in zip(rows, items):
        source = item['paths']['matrix']
        assert (Path(row['counts_path']) / source.name).read_bytes() == source.read_bytes()
    items[0]['paths']['barcodes'].write_bytes(b'changed')
    refused = skills.run_rna(items, plan, tmp_path / 'out', runner=None)
    assert refused['status'] == 'BLOCK' and 'differ' in refused['detail']


def test_harness_directory_uploads_do_not_interleave_or_disappear(tmp_path):
    pytest.importorskip('scipy')
    flow = Harness(tmp_path / 'state', python=sys.executable)
    a = mex(tmp_path, 'P1', genes=201, cells=10)
    b = mex(tmp_path, 'P2', genes=201, cells=10, weight=2)
    ids = [flow.register_upload(tmp_path / f['relative'], name=f['name'], kind=f['kind'],
                                relative_path=f['relative_path'])['id']
           for pair in zip(a, b) for f in pair]
    run = flow.create('joint', files=ids, options={'approve_plan': True})
    assert flow.discard_uploads(ids)['removed'] == 0
    verified = flow.advance(run['id'])
    receipt = next(s for s in verified['stages'] if s['id'] == 'verify')['result']
    assert [s['sample_id'] for s in receipt['samples']] == ['P1', 'P2']
    assert flow.advance(run['id'])['status'] == 'awaiting_approval'


def test_prefix_and_nested_cellranger_grouping_and_single_compatibility(tmp_path):
    files = mex(tmp_path, 'GSE/A/outs/filtered_feature_bc_matrix')
    assert set(rna_batch.group(files, tmp_path.joinpath)) == {'matrix', 'features', 'barcodes'}
    for name in ('B_', 'C.-'):
        files += mex(tmp_path, 'GSE', prefix=name)
    files += [upload(tmp_path, 'D/filtered_feature_bc_matrix.h5', 'h5', b'placeholder')]
    assert [s['sample_id'] for s in rna_batch.group(files, tmp_path.joinpath)] == list('ABCD')


def test_missing_duplicate_conflicting_and_changed_uploads(tmp_path):
    a, b = mex(tmp_path, 'A'), mex(tmp_path, 'B')
    for files, reason in [
        (a + b[:-1], 'B 缺少 features.tsv'),
        (a + b + [b[0]], 'B 重复提供 matrix'),
        (a + mex(tmp_path, 'nested/a'), '样本名 a 重复'),
        (a + [upload(tmp_path, 'A.h5', 'h5', b'h5')], '样本名 A 重复'),
        (a + [upload(tmp_path, 'B.h5ad', 'h5ad', b'ad')], 'H5AD'),
        (mex(tmp_path, '=malformed'), '样本名'),
    ]:
        with pytest.raises(ValueError, match=reason):
            rna_batch.group(files, tmp_path.joinpath)
    (tmp_path / b[0]['relative']).write_bytes(b'x' * b[0]['size'])
    with pytest.raises(ValueError, match='B .*变化'):
        rna_batch.group(a + b, tmp_path.joinpath)


def test_duplicate_content_including_compression_change(tmp_path):
    a = mex(tmp_path, 'A')
    items = rna_batch.group(a + mex(tmp_path, 'B'), tmp_path.joinpath)
    receipt = skills.verify_rna(items)
    assert receipt['status'] == 'BLOCK' and '同一计数矩阵' in receipt['detail']
    pytest.importorskip('scipy')
    items = rna_batch.group(a + mex(tmp_path, 'C', gz=False), tmp_path.joinpath)
    with pytest.raises(ValueError, match='样本 C .*与 A 的计数矩阵相同'):
        batch_probe.batch(items)


@pytest.mark.parametrize('failure,reason', [
    ('barcodes', 'duplicate'), ('incomplete', 'lengths'), ('negative', '非负整数'),
    ('coordinates', '重复的基因'), ('intersection', '共同基因'), ('namespace', '标识体系')])
def test_per_library_failures_name_problem_sample(tmp_path, failure, reason):
    pytest.importorskip('scipy')
    files = mex(tmp_path, 'A') + mex(tmp_path, 'B', weight=2, gz=False, shift=2 if failure == 'intersection' else 0)
    items = rna_batch.group(files, tmp_path.joinpath)
    paths = items[1]['paths']
    if failure in ('barcodes', 'incomplete'):
        paths['barcodes'].write_bytes(b'bc\n' * (2 if failure == 'barcodes' else 1))
    if failure in ('negative', 'coordinates'):
        m = paths['matrix']
        m.write_bytes(m.read_bytes().replace(b'1 1 2\n', b'1 1 -1\n' if failure == 'negative' else b'2 1 2\n'))
    if failure == 'namespace':
        f = paths['features']
        f.write_bytes(f.read_bytes().replace(b'g', b'ENSG'))
    with pytest.raises(ValueError, match=f'样本 B .*{reason}'):
        batch_probe.batch(items)


def test_mixed_mex_h5_only_intersects_rna_features(tmp_path):
    pytest.importorskip('scipy')
    h5py = pytest.importorskip('h5py')
    payload = io.BytesIO()
    with h5py.File(payload, 'w') as h5:
        matrix = h5.create_group('matrix')
        matrix['shape'] = [6, 2]
        matrix['data'] = [1, 8, 2]
        matrix['indices'] = [0, 5, 1]
        matrix['indptr'] = [0, 2, 3]
        matrix['barcodes'] = [b'cell1', b'cell2']
        labels = matrix.create_group('features')
        labels['id'] = [f'g{i}'.encode() for i in range(6)]
        labels['name'] = [f'G{i}'.encode() for i in range(6)]
        labels['genome'] = [b'GRCh38'] * 6
        labels['feature_type'] = [b'Gene Expression'] * 5 + [b'Peaks']
    files = mex(tmp_path, 'A') + [upload(tmp_path, 'B.h5', 'h5', payload.getvalue())]
    result = batch_probe.batch(rna_batch.group(files, tmp_path.joinpath))
    a, b = result['samples']
    assert (a['format'], b['format'], result['n_features']) == ('MEX', 'H5', 5)
    assert b['rna_projection'] == 'gene_expression_only'
    assert b['n_stored_values'] == 2 and b['n_stored_values_total'] == 3
    assert b['preset_pass']==0 and b['median_genes']==1 and b['median_mt'] is None
    assert len(b['qc_grid'])==20


def test_h5_mex_duplicate_different_container_and_order(tmp_path):
    pytest.importorskip('scipy')
    h5py=pytest.importorskip('h5py')
    payload=io.BytesIO()
    with h5py.File(payload,'w') as h5:
        m=h5.create_group('matrix')
        m['shape']=[7,2]
        m['data']=[3,1,1,1,1,1,1]*2
        m['indices']=list(reversed(range(7)))*2
        m['indptr']=[0,7,14]
        m['barcodes']=[b'cell1',b'cell2']
        labels=m.create_group('features')
        labels['id']=[f'g{i}'.encode() for i in range(7)]
        labels['name']=[f'G{i}'.encode() for i in range(7)]
        labels['genome']=[b'GRCh38']*7
        labels['feature_type']=[b'Gene Expression']*6+[b'Peaks']
    files=mex(tmp_path,'A')+[upload(tmp_path,'B.h5','h5',payload.getvalue())]
    with pytest.raises(ValueError, match='计数矩阵相同'):
        batch_probe.batch(rna_batch.group(files,tmp_path.joinpath))


def test_grid_strict_cutoffs_and_missing_mt():
    np=pytest.importorskip('numpy')
    sparse=pytest.importorskip('scipy.sparse')
    raw=np.ones((3,2500),dtype=np.int32)
    raw[0,199:]=0
    raw[1,210:]=0
    raw[1,0]=11   # exactly 5 percent
    x=sparse.csr_matrix(raw)
    info,digest=batch_probe.profile([x],[0])
    other,split_digest=batch_probe.profile([x[:1],x[1:]],[])
    assert digest==split_digest
    assert info['preset_pass']==0 and other['preset_pass']==1
    assert info['qc_grid']['2500/10']==1 and info['qc_grid']['4000/10']==2


def test_group_size_limit(tmp_path):
    files = [upload(tmp_path, f'S{i}.h5', 'h5', bytes([i])) for i in range(49)]
    assert len(rna_batch.group(files[:48], tmp_path.joinpath)) == 48
    with pytest.raises(ValueError, match='48'):
        rna_batch.group(files, tmp_path.joinpath)


@pytest.mark.parametrize('limit', ['n_cells', 'n_stored_values'])
def test_aggregate_limits_without_allocating_large_inputs(limit, monkeypatch):
    items = [dict(sample_id=f'S{i}', paths={'matrix': str(i)}) for i in range(10)]
    size = dict(n_cells=20_000, n_stored_values=30_000_000, genome=None)
    monkeypatch.setattr(batch_probe, 'inspect', lambda paths: (size, set('abcde'), str(paths['matrix'])))
    assert len(batch_probe.batch(items)['samples']) == 10
    size[limit] += 1
    with pytest.raises(ValueError, match='样本 S9 .*合计超过'):
        batch_probe.batch(items)


def test_shared_raw_barcodes_must_have_unique_joint_cell_ids(tmp_path):
    expected = dict(n_samples=2, n_features=5, samples=[dict(sample_id=s, n_cells=2) for s in 'AB'])
    audit = dict(n_genes_input=5, n_cells_kept=2, integration={'batch_corrected': False}, feature_alignment={},
                 sample_qc=[dict(sample_id=s, n_cells_input=2, n_cells_kept=1) for s in 'AB'])
    for name in ('sample_qc.tsv', 'feature_alignment.tsv'):
        (tmp_path / name).touch()
    cells = tmp_path / 'cells.tsv'
    header = 'sample_id\tbarcode_raw\tcell_id\nA\tbc\tA:bc\n'
    cells.write_text(header + 'B\tbc\tB:bc\n', encoding='utf8')
    review = {}
    rna_batch.check_result(tmp_path, expected, audit, review)
    assert review['sample_qc'] == audit['sample_qc']
    for line, reason in [('B\tbc\tA:bc\n', '细胞身份重复'), ('A\tbc\tB:bc\n', '样本归属')]:
        cells.write_text(header + line, encoding='utf8')
        with pytest.raises(ValueError, match=reason):
            rna_batch.check_result(tmp_path, expected, audit, {})
