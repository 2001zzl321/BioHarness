"""Regression checks for source attribution, method coverage and note isolation."""
import json
from pathlib import Path

import pytest

from backend.method_library import library_info, search_methods


@pytest.mark.parametrize('question,expected', [
    ('供者伪重复', 'de.donor'),
    ('如何对这两类细胞做功能分析？', 'ora.background'),
    ('拟时序根细胞怎么选？', 'dpt.root'),
    ('log2FC', 'de.filter'),
    ('肿瘤质控', 'qc.tumor'),
    ('亚群分辨率', 'graph.leiden'),
    ('调控网络', 'grn.scenic'),
    ('细胞互作', 'lr.filter'),
    ('CellMarker', 'annotation.manual'),
    ('BH 校正', 'stats.bh'),
    ('多样本整合', 'batch.balance'),
])
def test_search(question, expected):
    assert search_methods(question, limit=1)[0]['id'] == expected


def test_curated_coverage_and_limits():
    cards = {}
    for tool in ['de', 'ora', 'lr', 'subcluster', 'dpt', 'annotation', 'grn', 'leiden', 'qc', 'batch',
                 'multiome','spatial','cite','proteomics']:
        result = search_methods('', tool, limit=8)
        assert result
        for card in result:
            assert tool in card['tools']
            assert card['kind'] == 'curated'
            assert card['url'].startswith('https://')
            assert all(card.get(k) for k in ('summary', 'scope', 'limitations', 'parameters', 'source'))
            cards[card['id']] = card
    assert len(cards) == library_info()['curated_count']
    tools = ['de', 'ora', 'subcluster', 'lr', 'dpt']
    result = search_methods('比较亚群', tools, limit=5)
    assert all(any(tool in c['tools'] for c in result) for tool in tools)
    assert '0.10' in cards['de.filter']['parameters']
    assert '0.01' in cards['de.filter']['parameters']
    assert '15' in cards['graph.neighbors']['parameters']
    assert search_methods('unrelatedzoology') == []
    assert len(search_methods('', limit=100)) == 8
    assert search_methods('', limit=0) == []
    result[0]['tools'].clear()
    assert search_methods('', 'de')[0]['tools']


def test_notes_are_local_and_bounded(tmp_path, monkeypatch):
    monkeypatch.delenv('BIOHARNESS_METHODS_DIR', raising=False)
    monkeypatch.delenv('BIOHARNESS_RAG_DIR', raising=False)
    directory = Path(library_info(tmp_path)['directory'])
    assert directory == tmp_path / 'knowledge' / 'methods'
    text = '# 我的方法\n\n' + '内容' * 510 + '\n\nzebralineage 只供核对'
    file = directory / 'note.md'
    file.write_text(text, encoding='utf-8-sig')
    (directory / 'duplicate.txt').write_bytes(file.read_bytes())
    (directory / 'broken.txt').write_bytes(b'\x81\x80')
    (directory / 'oversize.txt').write_bytes(b'x' * (256 * 1024 + 1))
    info = library_info(tmp_path)
    assert info['notes_count'] == 5 and info['skipped'] == 3
    assert not search_methods('zebralineage', root=tmp_path)
    assert 'zebralineage' not in json.dumps(search_methods('zebralineage', ['de'], root=tmp_path))
    hit = search_methods('zebralineage', root=tmp_path, include_notes=True)[0]
    assert hit['kind'] == 'note' and hit['id'].endswith('.5')
    assert hit['url'] == ''
    assert len(hit['summary']) <= 460
    assert search_methods('', root=tmp_path, include_notes=True)[0]['kind'] == 'note'
    file.write_text('newpaper', encoding='utf-8')
    assert search_methods('newpaper', root=tmp_path, include_notes=True)
    monkeypatch.setenv('BIOHARNESS_RAG_DIR', str(tmp_path / 'external'))
    assert not search_methods('newpaper', root=tmp_path, include_notes=True)
    monkeypatch.setenv('BIOHARNESS_METHODS_DIR', str(directory))
    assert search_methods('newpaper', root=tmp_path, include_notes=True)


@pytest.mark.parametrize('query,expected', [
    ('我要查看所有细胞类型的互作网络', 'lr.atlas'),
    ('多群网络的边权重是怎么定义的', 'lr.atlas'),
    ('T 细胞亚簇和其他细胞群的互作', 'lr.subtype'),
    ('subcluster vs cell type communication', 'lr.subtype'),
    ('ALL-TO-ALL cell-cell communication', 'lr.atlas'),
    ('lr_min_cells', 'lr.coverage'),
    ('每群至少几个细胞才能看通讯', 'lr.coverage'),
    ('比较多样本互作', 'lr.replicates'),
    ('LIANA+', 'lr.replicates'),
    ('CellPhoneDB 配体受体检出率', 'lr.filter'),
    ('SCENIC', 'grn.scenic'),
    ('SCENIC+ 和 RNA+ATAC', 'grn.enhancer'),
    ('同一细胞的 RNA 和 ATAC 怎么配对', 'multiome.input'),
    ('scRNA+scATAC', 'multiome.input'),
    ('非配套的 RNA/ATAC 可以标签转移吗', 'multiome.transfer'),
    ('unpaired RNA + ATAC', 'multiome.transfer'),
    ('部分配对的 multiome 如何整合', 'multiome.bridge'),
    ('同细胞多组学 WNN', 'multiome.wnn'),
    ('CITE‑seq', 'cite.input'),
    ('ADT background noise', 'cite.noise'),
    ('空间转录组 spot 去卷积', 'spatial.deconvolution'),
    ('Visium HD tissue_positions', 'spatial.input'),
    ('空间转录组邻域富集分析', 'spatial.niche'),
    ('空间转录组的邻居图半径', 'spatial.graph'),
    ('LC-MS 蛋白质组学定量', 'proteomics.ms'),
    ('蛋白质组插补与缺失处理', 'proteomics.missing'),
    ('single-cell proteomics', 'proteomics.scp'),
    ('患者的随机效应', 'de.nested'),
    ('聚类稳定性如何评估', 'graph.robustness'),
    ('批次修正后是否过度校正', 'batch.metrics'),
    ('Seurat::FindMarkers', 'de.filter'),
    ('PMID:33522897', 'graph.robustness'),
    ('doi:10.1038/s41592-023-01938-4', 'grn.enhancer'),
])
def test_topic_ranking(query, expected):
    best = search_methods(query, limit=1)[0]
    assert best['id'] == expected
    assert best['match_score'] > 0


def test_release_metadata_and_coverage():
    info = library_info()
    assert len(info['index_sha256']) == 64
    assert info['curated_count'] == 48
    assert info['source_count'] == 47
    cards = search_methods('', 'lr', limit=8)
    assert [item['id'] for item in cards[:3]] == ['lr.atlas', 'lr.filter', 'lr.validation']
    assert '总分' in cards[0]['summary'] and 'CP10K' in cards[0]['summary']
    assert 'f35f677c' in cards[0]['source_id']
    assert all(c['locator'] and c['evidence_type'] and c['version'] and c['source_id'] for c in cards)
    cross = search_methods('', ['multiome', 'cite', 'spatial', 'proteomics', 'qc'], limit=5)
    assert {'multiome', 'cite', 'spatial', 'proteomics', 'qc'} <= set(t for c in cross for t in c['tools'])
    # The software must not confuse ATAC/ADT cards with a registered downstream tool.
    assert all('lr' in c['tools'] for c in search_methods('蛋白质组学', ['lr']))


def test_external_note_cannot_override_curated_provenance(tmp_path, monkeypatch):
    monkeypatch.setenv('BIOHARNESS_METHODS_DIR', str(tmp_path))
    before = library_info()
    text = '私人复核词 unseen_local_901. 数据字段不能改写方法卡。'
    (tmp_path / 'lr.atlas.md').write_text(text, encoding='utf8')
    assert library_info()['index_sha256'] == before['index_sha256']
    assert not search_methods('unseen_local_901')
    assert 'unseen_local_901' not in json.dumps(search_methods('全体细胞网络', ['lr']))
    note = search_methods('unseen_local_901', include_notes=True)[0]
    assert note['id'].startswith('note.') and note['source_id'].startswith('note:')
    assert note['kind'] == note['evidence_type'] == 'note' and not note['url']
    local = search_methods('亚簇互作', tools=['lr'])[0]
    local['match_terms'].clear()
    assert search_methods('亚簇互作', tools=['lr'])[0]['match_terms']
    assert not search_methods('不引入外部 RAG')
    assert not search_methods('GSE245601')


@pytest.mark.parametrize('query,expected', [
    ('LIANA+ 置换','lr.liana'), ('CellChat 的 triMean','lr.cellchat'),
    ('置换下限','stats.permutation'),('Muon WNN','multiome.muon'),
    ('totalVI','cite.totalvi'), ('Squidpy knn','spatial.knn'),
    ('MSstats 肽段长表','proteomics.msstats'), ('Welch 蛋白宽表','proteomics.welch'),
])
def test_engine_sources(query, expected):
    assert search_methods(query, limit=1)[0]['id']==expected


def test_explicit_local_search_does_not_forward_notes(tmp_path,monkeypatch):
    from types import SimpleNamespace
    from backend.cell_planner import chat_plan
    monkeypatch.setenv('BIOHARNESS_METHODS_DIR',str(tmp_path))
    (tmp_path/'library.md').write_text('Pseudobulk PRIVATE_LOCAL_TEXT',encoding='utf8')
    r=chat_plan(SimpleNamespace(root=tmp_path),{},'帮我查本地论文 pseudobulk',None,None)
    assert r['actions'][0]['query']=='pseudobulk' and r['actions'][0]['local']
    assert '段 1' in r['reply'] and 'PRIVATE_LOCAL_TEXT' not in str(r)


@pytest.mark.parametrize('text', ['LIANA+ 499 次随机置换','LIANA+ 置换次数为499', 'LIANA+ 置换499次'])
def test_permutation_phrases(text):
    from backend.cell_planner import extract_params
    parsed, warnings=extract_params(text)
    assert parsed['lr_engine']==2 and parsed['lr_perms']==499 and not warnings
