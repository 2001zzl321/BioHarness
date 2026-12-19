"""Guard the distinction between a measured lineage, a state and an uncertain hit."""
from types import SimpleNamespace
import json

from backend import annotation_tools as tools
from backend.annotation_service import AnnotationService


def _hit(label, *genes):
    return {'cell_type': label, 'genes': list(genes), 'local_ids': list(genes), 'reference_ids': []}


def _check(label, deltas):
    return [{'cell_type': label, 'polarity': 'positive', 'gene': f'{label}-{i}', 'delta': value,
             'gene_available': value is not None} for i, value in enumerate(deltas)]


def _row():
    return {'cluster': '0', 'summary_id': 'S1', 'n_cells': 50,
            'composition': [{'field': 'sample_id', 'value': 'libraryX', 'n_cells': 50}],
            'contrasts': _check('B cell', [0., -.2, .05, .01, None])
                     + _check('Epithelial cell', [.4, .2, .1, None]),
            'local_review': {'min_support': 2, 'min_delta': 10, 'tissue': 'Breast',
                             'suggestions': [_hit('B cell', 'SOX4', 'STMN1')],
                             'panel_suggestions': [_hit('Epithelial cell', 'EPCAM', 'KRT8', 'KRT18')]}}


def test_measurement_gaps_do_not_favour_a_lineage():
    row = _row()
    advice = tools.preliminary(row)
    assert advice['status'] == 'discordant'
    assert advice['trace']['focus'] == 'Epithelial cell'
    assert advice['trace']['panels'][0]['tested'] == 4
    assert advice['trace']['panels'][1]['tested'] == 3
    assert advice['cell_type'] == 'Unknown'
    assert advice['local_ids'] == ['S1']
    assert not advice['trace'].get('sample_warning')
    row['contrasts'] = row['contrasts'][5:]
    assert tools.preliminary(row)['status'] == 'conflict'


def test_tissue_state_hierarchy_requires_a_measured_parent_and_shared_genes():
    row = _row()
    review = row['local_review']
    review['suggestions'] = [_hit('Tip cell', 'ANGPT2', 'CLDN5', 'CD93'),
                             _hit('Endothelial cell', 'ANGPT2', 'CLDN5')]
    review['panel_suggestions'] = [_hit('Endothelial cell', 'VWF', 'PECAM1')]
    assert tools.preliminary(row)['status'] == 'conflict'
    row['contrasts'] += _check('Endothelial cell', [.1, .2])
    advice = tools.preliminary(row)
    assert advice['status'] == 'hierarchy'
    assert advice['trace']['focus'] == 'Endothelial cell'
    assert advice['cell_type'] == 'Unknown' and not advice['cell_subtype']
    review['tissue'] = 'Other'
    assert tools.preliminary(row)['status'] == 'conflict'
    review['tissue'] = 'Breast'
    review['suggestions'].pop()
    assert tools.preliminary(row)['status'] == 'conflict'


def test_a_tie_cannot_be_resolved_by_the_other_list_alone():
    row = _row()
    row['local_review']['suggestions'].append(_hit('NK', 'A', 'B'))
    assert tools.preliminary(row)['status'] == 'ambiguous'


def test_single_sample_clusters_in_a_joint_run_need_review():
    row = _row()
    row['local_review']['suggestions'] = []
    assert tools.preliminary(row)['status'] == 'candidate'
    other = _row()
    other['composition'][0]['value'] = 'libraryY'
    tools.interpret_rows([row, other])
    assert row['preliminary']['status'] == 'sample_bias'
    assert 'libraryX' not in json.dumps(row['preliminary'])
    assert row['preliminary']['trace']['sample']['fraction'] == 1


def test_old_preview_is_read_only_and_existing_draft_is_preserved(tmp_path, monkeypatch):
    row = _row()
    row['preliminary'] = {'status': 'conflict'}
    row['model_draft'] = {'status': 'WARN'}
    data = {'tool_version': '2', 'clusters': [row], 'evidence_sha256': '1234'}
    path = tmp_path / 'preview.json'
    before = json.dumps(data).encode()
    path.write_bytes(before)
    svc = AnnotationService(SimpleNamespace(root=tmp_path, runner=tmp_path/'unneeded',
                                           python=path, get=lambda rid: {}))
    svc.desktop = tmp_path
    monkeypatch.setattr(svc, '_active', lambda rid: ({'id': 'abc'}, tmp_path))
    monkeypatch.setattr(svc, '_catalogue', lambda: {})
    record = svc.get('a'*32)
    assert path.read_bytes() == before
    assert record['evidence_sha256'] == '1234'
    assert record['clusters'][0]['preliminary']['status'] == 'discordant'
    assert record['clusters'][0]['model_draft'] == {'status': 'WARN'}

