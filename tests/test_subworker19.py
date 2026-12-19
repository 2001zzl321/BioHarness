"""Subclusters must select archived cells, even when their source Leiden IDs match."""
import hashlib
import json

import pytest

ad = pytest.importorskip('anndata')
np = pytest.importorskip('numpy')
pd = pytest.importorskip('pandas')
pytest.importorskip('matplotlib')
from scipy import sparse
from backend import cell_worker as worker


@pytest.fixture
def archive(tmp_path):
    rng = np.random.default_rng(19)
    # Both selected subclusters span the *same* two RNA clusters. A third,
    # unselected sibling has a conspicuous signal that must not enter the test.
    tags = np.repeat(['2', '0', '1', 'outside'], [24, 32, 20, 8])
    clusters = np.where(tags == 'outside', '9', np.tile(['5', '7'], 42))
    ids = [f'cell-{i}' for i in range(len(tags))]
    ids[0], ids[24] = '@zero', '+first'
    obs = pd.DataFrame({'cluster': clusters, 'sample_id': np.tile(['S1', 'S2', 'S3'], 28)}, index=ids)
    a_genes = [f'XA{i}' for i in range(12)]
    b_genes = [f'XB{i}' for i in range(12)]
    genes = a_genes + b_genes + [f'X{i}' for i in range(48)] + ['UNSELECTED']
    counts = np.zeros((len(tags), len(genes)), dtype='float32')
    counts[tags == '2', :12] = 10
    counts[tags == '0', 12:24] = 10
    counts[:, 24:-1] = rng.poisson(2, size=(len(tags), 48)) + 1
    counts[np.isin(tags, ['1', 'outside']), -1] = 500
    data = ad.AnnData(sparse.csr_matrix(counts), obs=obs, var=pd.DataFrame(index=genes))
    data.layers['counts'] = data.X.copy()
    source = tmp_path / 'rna.h5ad'
    data.write_h5ad(source)
    assignments = pd.DataFrame({'cell_id': ids, 'subcluster': tags, 'source_cluster': clusters})
    assignments = assignments.loc[tags != 'outside'].sample(frac=1, random_state=42)
    worker.write_table(tmp_path, 'subclusters', assignments)
    # A miniature, synthetic resource isolates direction, background and hits.
    gmt = ('Test A\tR-HSA-TESTA\t' + '\t'.join(a_genes) + '\n'
           'Test B\tR-HSA-TESTB\t' + '\t'.join(b_genes) + '\n').encode()
    name = 'ReactomePathways.gmt'
    (tmp_path / name).write_bytes(gmt)
    (tmp_path / 'provenance.json').write_text(json.dumps({name: {'sha256': hashlib.sha256(gmt).hexdigest()}}))
    groups = [dict(name='T cell / ' + tag, clusters=['5', '7'], n_cells=n,
                   subcluster=tag, subset_file=str(tmp_path / 'subclusters.csv'))
              for tag, n in [('2', 24), ('0', 32)]]
    request = dict(source=source, out=tmp_path / 'out', resources=tmp_path,
                   groups=groups, scope='pair', tools=['de', 'ora'], params={'log2fc': 2})
    return request, assignments, obs


@pytest.mark.parametrize('reverse', [False, True])
def test_sibling_de_and_enrichment_follow_selected_cell_ids(archive, reverse):
    request, assignments, obs = archive
    if reverse:
        request['groups'].reverse()
    _, genes, selected = worker.load_counts(request['source'], request['groups'])
    assert 'UNSELECTED' not in genes
    assert list(selected.index) == list(obs.index[:56])
    for label, group in zip('AB', request['groups']):
        expected = assignments.loc[assignments.subcluster == group['subcluster'], 'cell_id']
        subset = selected[selected.group == label]
        assert len(subset) == group['n_cells']
        assert set(subset.index) == set(expected)
        assert list(subset.sample_id) == list(obs.loc[subset.index, 'sample_id'])
        assert list(subset.source_cluster) == list(obs.loc[subset.index, 'cluster'])

    result = worker.run(request)
    assert [item['tool'] for item in result['results']] == ['de', 'ora']
    json.dumps(result, allow_nan=False)
    receipt = pd.read_csv(request['out'] / 'selection_counts.csv', dtype={'source_cluster': str})
    assert set(receipt) == {'group', 'selected_group', 'source_cluster', 'sample_id', 'n_cells'}
    assert receipt.groupby('group').n_cells.sum().to_dict() == {
        label: group['n_cells'] for label, group in zip('AB', request['groups'])
    }
    for label, group in zip('AB', request['groups']):
        rows = receipt[receipt.group == label]
        assert set(rows.selected_group) == {group['name']}
        expected = selected[selected.group == label].groupby(['source_cluster', 'sample_id']).size()
        assert rows.set_index(['source_cluster', 'sample_id']).n_cells.to_dict() == expected.to_dict()
    de = pd.read_csv(request['out'] / 'de.csv', index_col='gene')
    ora = pd.read_csv(request['out'] / 'ora.csv')
    assert len(de) == 72 and 'UNSELECTED' not in de.index
    assert set(ora.universe_n) == {len(de)}
    for label, gene_set in zip('AB', 'BA' if reverse else 'AB'):
        markers = {f'X{gene_set}{i}' for i in range(12)}
        assert set(de.index[de.higher == label]) == markers
        hit = ora[(ora.higher == label) & (ora.p_adj <= 0.05)]
        assert hit.pathway.tolist() == ['Test ' + gene_set]
        assert hit.hits.item() == hit.query_n.item() == 12
        assert set(hit.hit_genes.item().split(';')) == markers
    for tool in ('de', 'ora'):
        assert (request['out'] / (tool + '.png')).read_bytes().startswith(b'\x89PNG')


@pytest.mark.parametrize('sample_mode', ['disjoint', 'absent'])
def test_sample_provenance_is_reported_only_when_known(archive, sample_mode):
    request, _, _ = archive
    a = ad.read_h5ad(request['source'])
    if sample_mode == 'disjoint':
        a.obs['sample_id'] = ['S1'] * 24 + ['S2'] * (a.n_obs - 24)
    else:
        del a.obs['sample_id']
    source = request['resources'] / 'other.h5ad'
    a.write_h5ad(source)
    request.update(source=source, tools=['de'])
    result = worker.run(request)
    receipt = pd.read_csv(request['out'] / 'selection_counts.csv')
    assert receipt.groupby('group').n_cells.sum().to_dict() == {'A': 24, 'B': 32}
    if sample_mode == 'disjoint':
        assert set(receipt.sample_id) == {'S1', 'S2'}
        assert any('没有共同样本' in msg for msg in result['warnings'])
    else:
        assert 'sample_id' not in receipt
        assert not any('没有共同样本' in msg for msg in result['warnings'])


def test_recluster_single_child_and_reuse_its_own_export(archive):
    pytest.importorskip('scanpy')
    pytest.importorskip('igraph')
    request, _, obs = archive
    child = request['groups'][0]
    request.update(groups=[child], tools=['subcluster'], params={'n_neighbors': 6})
    result = worker.run(request)
    assert result['results'][0]['tool'] == 'subcluster'
    path = request['out'] / 'subclusters.csv'
    cells = pd.read_csv(path, dtype=str)
    summary = pd.read_csv(request['out'] / 'subcluster_summary.csv', dtype={'subcluster': str})
    assert len(cells) == summary.n_cells.sum() == summary.A.sum() == 24
    assert summary.B.sum() == 0
    receipt = pd.read_csv(request['out'] / 'selection_counts.csv')
    assert set(receipt.group) == {'A'} and receipt.n_cells.sum() == 24
    assert set(receipt.selected_group) == {child['name']}
    assert list(cells.cell_id) == ["'@zero", *obs.index[1:24]]
    assert list(cells.source_cluster) == list(obs.cluster[:24])
    assert list(cells.sample_id) == list(obs.sample_id[:24])
    for row in summary.itertuples():
        assert row.n_cells == (cells.subcluster == row.subcluster).sum()
    # No assumption about which numeric labels Leiden assigns to these cells.
    largest = summary.loc[summary.n_cells.idxmax()]
    grandchild = dict(child, subcluster=largest.subcluster, n_cells=int(largest.n_cells), subset_file=str(path))
    _, _, selected = worker.load_counts(request['source'], [grandchild])
    expected = cells.loc[cells.subcluster == largest.subcluster, 'cell_id'].replace({"'@zero": '@zero'})
    assert set(selected.index) == set(expected)


@pytest.mark.parametrize('problem', [
    'overlap_parent', 'same_child', 'wrong_size', 'wrong_parent', 'wrong_source_cluster',
    'duplicate_id', 'unknown_id', 'missing_map', 'missing_tag', 'unknown_tag', 'too_small',
])
def test_reject_unsafe_selections_before_any_statistics(archive, problem):
    request, table, _ = archive
    a, b = request['groups']
    if problem == 'overlap_parent':
        request['groups'][1] = dict(name='T cell', clusters=['5', '7'], n_cells=76)
    elif problem == 'same_child':
        request['groups'][1] = dict(a)
    elif problem == 'wrong_size':
        a['n_cells'] += 1
    elif problem == 'wrong_parent':
        a['clusters'] = ['9']
    elif problem == 'wrong_source_cluster':
        table.loc[0, 'source_cluster'] = '7'
    elif problem == 'duplicate_id':
        table.loc[0, 'cell_id'] = table.loc[1, 'cell_id']
    elif problem == 'unknown_id':
        table.loc[0, 'cell_id'] = 'missing'
    elif problem == 'missing_map':
        del a['subset_file']
    elif problem == 'missing_tag':
        del a['subcluster']
    elif problem == 'unknown_tag':
        b['subcluster'] = '999'
    elif problem == 'too_small':
        table.loc[[0, 1], 'subcluster'] = '8'
        a.update(subcluster='8', n_cells=2)
    worker.write_table(request['resources'], 'subclusters', table)
    with pytest.raises(worker.InputError):
        worker.run(request)
    assert not (request['out'] / 'selection_counts.csv').exists()
    assert not (request['out'] / 'de.csv').exists()
    assert not (request['out'] / 'ora.csv').exists()
