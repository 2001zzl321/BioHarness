"""Regression coverage for the task-scoped chat and its provider boundary."""

import json

from backend import review_assistant
from backend.annotation_tools import preliminary, tissue_from_text
from backend.skills import evidence_catalog
from backend.workspace_chat import chat_turn


RUN_ID = 'a' * 32
UMAP = 'b' * 32
FINE_UMAP = 'c' * 32
AUDIT = 'd' * 32
CLUSTERS = 'e' * 32
MARKERS = 'f' * 32


def test_tissue_names_in_natural_language():
    tissues = ['Blood', 'Peripheral blood', 'Pancreas']
    assert tissue_from_text('use peripheral BLOOD', tissues) == {'Peripheral blood'}
    assert tissue_from_text('外周血', tissues) == {'Peripheral blood'}
    assert tissue_from_text('Peripheral blood and Pancreas', tissues) == {'Peripheral blood', 'Pancreas'}
    assert tissue_from_text('unknown', tissues) == set()


def test_preliminary_requires_two_genes_and_a_unique_leader():
    cluster = {'summary_id': 'C1', 'local_review': {'suggestions': [
        {'cell_type': 'T cell', 'genes': ['CD3D', 'CD3E']},
        {'cell_type': 'B cell', 'genes': ['CD79A']},
    ]}}
    assert preliminary(cluster)['cell_type'] == 'T cell'
    cluster['local_review']['suggestions'][0]['genes'].pop()
    assert preliminary(cluster)['cell_type'] == 'Unknown'
    for candidate in cluster['local_review']['suggestions']:
        candidate['genes'].append('B2M')
    assert preliminary(cluster)['status'] == 'ambiguous'


def _attachment(identifier, name):
    return {'id': identifier, 'name': name}


def _run():
    return {'id': RUN_ID, 'title': r'Private case at C:\Users\example\source.h5', 'stage': 'archive',
            'status': 'complete', 'files': [{'name': 'source.h5'}],
            'stages': [{'id': 'verify', 'status': 'complete'},
                       {'id': 'plan', 'status': 'complete', 'result': {'annotation_profile': 'exploratory', 'qc': {'max_genes': 2500}}},
                       {'id': 'rna', 'status': 'complete', 'artifacts': [_attachment(UMAP, 'umap.png'),
                        _attachment(AUDIT, 'audit.json'), _attachment(CLUSTERS, 'clusters.tsv'), _attachment(MARKERS, 'ranked_markers.tsv')]},
                       {'id': 'review', 'status': 'complete', 'result': {'n_cells_input': 1000, 'n_cells_kept': 200,
                        'n_clusters': 2, 'n_unknown': 200, 'params': {'max_genes': 2500}}},
                       {'id': 'archive', 'status': 'complete'}]}


class _CheckedRunArtifacts:
    def __init__(self, tmp_path):
        self.paths = {key: tmp_path / key for key in (UMAP, FINE_UMAP, AUDIT, CLUSTERS, MARKERS)}
        self.paths[CLUSTERS].write_text('cluster\tn_cells\n1\t50\n2\t150\n', encoding='utf-8')
        self.paths[MARKERS].write_text('group\tnames\n1\tCD3D\n2\tMS4A1\n2\tCD79A\n', encoding='utf-8')
        self.paths[AUDIT].write_text(json.dumps({'qc_flags': {'qc_high_genes': 701, 'qc_high_mt': 102},
                                              'original_path': 'never share audit metadata'}), encoding='utf-8')

    def artifact_path(self, run_id, artifact_id):
        assert run_id == RUN_ID
        return self.paths[artifact_id]


def test_user_can_open_verified_umap_and_current_annotation_without_provider(tmp_path, monkeypatch):
    def unexpected(*_args, **_kwargs):
        raise AssertionError('The request only needs local figures and counts.')

    monkeypatch.setattr(review_assistant, '_send', unexpected)
    flow = _CheckedRunArtifacts(tmp_path)
    run = _run()
    run['annotation'] = {'archives': [{'summary': {'n_cells': 200, 'n_unknown': 5, 'n_clusters': 2},
                                       'artifacts': [_attachment(FINE_UMAP, 'umap.png')]}]}
    answer = chat_turn(flow, RUN_ID, run, evidence_catalog(), '我想查看注释结果，能不能给我看umap图', api_key='example-key')
    assert '5 个标为 Unknown（2.50%）' in answer['reply']
    assert [step['id'] for step in answer['steps']] == ['route', 'plot', 'annotation']
    assert [card['kind'] for card in answer['artifacts']] == ['image', 'image']
    assert [card['url'] for card in answer['artifacts']] == [f'/api/runs/{RUN_ID}/artifact?path={key}' for key in (UMAP, FINE_UMAP)]
    assert answer['mode'] == 'local'


def test_discussion_uses_local_history_and_sends_only_selected_numeric_evidence(tmp_path, monkeypatch):
    def provider(_base, _model, _key, messages):
        data = json.loads(messages[1]['content'])
        assert set(data) == {'focus', 'explanation_requested', 'evidence'}
        assert data['focus'] == ['markers', 'qc']
        assert any(card['id'] == 'chat.qc' and '701' in card['detail'] for card in data['evidence'])
        evidence = messages[1]['content']
        for sensitive in ('Private case', 'source.h5', 'SENSITIVE', RUN_ID, 'MS4A1', 'CD3D', 'never share'):
            assert sensitive not in evidence
        return {'findings': [{'text': '达到基因数上限的条件触发了 701 次，请优先核对该分布。', 'source_ids': ['chat.qc']},
                             {'text': '声称有 999999 个细胞。', 'source_ids': ['chat.qc']}]}

    monkeypatch.setattr(review_assistant, '_send', provider)
    history = [{'role': 'user', 'text': 'SENSITIVE，看第 1 簇的 marker'}]
    answer = chat_turn(_CheckedRunArtifacts(tmp_path), RUN_ID, _run(), evidence_catalog(),
                       '这个簇能解释吗，另外为什么保留率低？', history=history, api_key='example-key')
    assert answer['mode'] == 'hybrid'
    assert 'CD3D' in answer['reply'] and 'MS4A1' not in answer['reply']
    assert '701' in answer['reply'] and '20.00%' in answer['reply'] and '999999' not in answer['reply']
    assert {item['id'] for item in answer['steps']} == {'route', 'markers', 'qc', 'model'}


def test_invalid_model_and_missing_plot_still_show_actions_and_qc(tmp_path, monkeypatch):
    def uncertain(*_args, **_kwargs):
        return {'unrecognized': 'unstructured provider response'}

    monkeypatch.setattr(review_assistant, '_send', uncertain)
    flow = _CheckedRunArtifacts(tmp_path)
    del flow.paths[UMAP]
    answer = chat_turn(flow, RUN_ID, _run(), evidence_catalog(), '请看 UMAP，并解释为什么质控过滤多', api_key='example-key')
    assert answer['mode'] == 'local'
    assert not answer['artifacts']
    assert '已显示可核对的本地结果' in answer['notice']
    assert '800' in answer['reply']
    assert 'show-evidence' in {item['id'] for item in answer['actions']}


def test_opt_in_model_routes_ambiguous_request_to_verified_local_tool(tmp_path, monkeypatch):
    def provider(_base, _model, _key, messages):
        assert json.loads(messages[1]['content']) == {'question': '想找一张用颜色区分群落的照片'}
        return {'tools': ['plot', 'annotation'], 'cluster': 27}

    monkeypatch.setattr(review_assistant, '_send', provider)
    flow = _CheckedRunArtifacts(tmp_path)
    run = _run()
    options = [flow, RUN_ID, run, evidence_catalog(), '想找一张用颜色区分群落的照片']
    local = chat_turn(*options, api_key='example-key')
    assert not local['artifacts']
    assisted = chat_turn(*options, api_key='example-key', allow_model_plan=True)
    assert [step['id'] for step in assisted['steps']] == ['semantic', 'route', 'plot', 'annotation']
    assert assisted['artifacts'][0]['id'] == UMAP
    assert '27' not in assisted['reply']


def test_semantic_planner_blocks_sensitive_questions_and_generated_tools(tmp_path, monkeypatch):
    def provider(_base, _model, _key, messages):
        assert json.loads(messages[1]['content']) == {'question': '画面中间为什么散开'}
        return {'tools': ['shell', 'plot'], 'cluster': None}

    monkeypatch.setattr(review_assistant, '_send', provider)
    options = [_CheckedRunArtifacts(tmp_path), RUN_ID, _run(), evidence_catalog()]
    for question in (r'帮我读懂 C:\Users\example\source.h5', '帮我看 GSE22808257', '画面中间为什么散开'):
        answer = chat_turn(*options, question, api_key='example-key', allow_model_plan=True)
        assert answer['steps'][0]['id'] == 'semantic' and answer['steps'][0]['status'] == 'warning'
        assert not answer['artifacts']
