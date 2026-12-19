from types import SimpleNamespace

import pytest

from backend import annotation_worker, annotation_tools
from backend.annotation_service import AnnotationService


def test_public_sample_alias_resolves_only_unique_rna(monkeypatch, tmp_path):
    samples = [
        {'accession': 'GSM1', 'title': 'Tumor_3B3E9L_ATAC', 'assay': ['ATAC-seq']},
        {'accession': 'GSM2', 'title': 'Tumor_3B3E9L_RNA', 'assay': ['RNA-Seq']},
    ]
    service = AnnotationService(SimpleNamespace(root=tmp_path, runner=tmp_path / 'runner.py'))
    monkeypatch.setattr(service, '_require', lambda _: ({'id': 's', 'path': tmp_path}, tmp_path))
    class Probe(Exception):
        pass
    def probe(action, **params):
        assert params['samples'] == ['3B3E9L']
        raise Probe
    monkeypatch.setattr(service, '_call', probe)
    with pytest.raises(Probe):
        service.prepare('a' * 32, tissue='Breast', accession='GSE243526', samples=['3B3E9L'])
    assert annotation_worker.resolve_samples(samples, ['3B3E9L']) == ['GSM2']
    for query in ['GSM1', 'GSM9', '3B3E']:
        with pytest.raises(ValueError):
            annotation_worker.resolve_samples(samples, [query])
    samples.append(dict(samples[1], accession='GSM3'))
    with pytest.raises(ValueError):
        annotation_worker.resolve_samples(samples, ['3B3E9L'])


def test_candidate_cutoff_and_conflict():
    cluster = {'summary_id': 's1', 'local_review': {
        'min_support': 3, 'suggestions': [{'cell_type': 'A', 'genes': ['X', 'Y']}]}}
    assert annotation_tools.preliminary(cluster)['status'] == 'weak'
    cluster['local_review'].update(min_support=2, panel_suggestions=[{'cell_type': 'B', 'genes': ['U', 'V']}])
    assert annotation_tools.preliminary(cluster)['status'] == 'conflict'
    cluster['local_review']['suggestions'] = []
    assert annotation_tools.preliminary(cluster)['cell_type'] == 'B'
    assert annotation_tools.preliminary({'summary_id':'s1'})['status'] == 'no_context'
