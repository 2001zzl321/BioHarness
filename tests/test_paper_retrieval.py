"""Regression tests for PDF text, local privacy, bilingual match and bibliography."""
import hashlib
import io
from pathlib import Path

import pytest

from backend.method_library import library_info, search_methods
from backend.paper_index import citation


def _make_pdf(body, encrypted=False):
    from pypdf import PdfWriter
    from pypdf.generic import DecodedStreamObject, DictionaryObject, NameObject
    writer = PdfWriter()
    writer.add_blank_page(width=800, height=800)
    page = writer.add_blank_page(width=800, height=800)
    font = DictionaryObject({NameObject(k): NameObject(v) for k,v in
                             {'/Type':'/Font','/Subtype':'/Type1','/BaseFont':'/Helvetica'}.items()})
    page[NameObject('/Resources')] = DictionaryObject({
        NameObject('/Font'): DictionaryObject({NameObject('/F1'): writer._add_object(font)})})
    stream = DecodedStreamObject()
    stream.set_data(('BT /F1 12 Tf 12 500 Td ('+body+') Tj ET').encode())
    page[NameObject('/Contents')] = writer._add_object(stream)
    if encrypted:
        writer.encrypt('example')
    raw = io.BytesIO()
    writer.write(raw)
    return raw.getvalue()


def test_paper_evidence(tmp_path,monkeypatch):
    monkeypatch.setenv('BIOHARNESS_METHODS_DIR', str(tmp_path))
    text = 'pmid:39223377 RareLocalMethod example'
    data = _make_pdf(text)
    f = tmp_path/'test.pdf'
    f.write_bytes(data)
    (tmp_path/'lock.pdf').write_bytes(_make_pdf(text, encrypted=True))
    (tmp_path/'wrong.pdf').write_bytes(b'not a PDF')
    assert not library_info(include_notes=False)['notes_count']
    assert not search_methods('RareLocalMethod')
    info = library_info()
    assert info['skipped'] == 2 and info['notes_count'] == 1
    r = search_methods('RareLocalMethod',include_notes=True)[0]
    assert r['kind'] == 'note' and r['page'] == 2 and text in r['summary']
    assert r['source_id'] == 'note:'+hashlib.sha256(data).hexdigest()
    assert r['citation']['status'] == 'mentioned'
    assert r['citation']['doi'] == '10.1038/s41556-024-01469-w'
    f.write_bytes(_make_pdf('AnotherLocalExample'))
    assert not search_methods('RareLocalMethod',include_notes=True)
    assert search_methods('AnotherLocalExample',include_notes=True)


def test_cross_language(tmp_path,monkeypatch):
    monkeypatch.setenv('BIOHARNESS_METHODS_DIR', str(tmp_path))
    (tmp_path/'private.md').write_text('Mixed effects',encoding='utf8')
    result=search_methods('患者的随机效应',include_notes=True)
    notes=[r for r in result if r['kind']=='note']
    assert notes and notes[0]['semantic_terms']
    assert not notes[0]['match_terms']


def test_oa_study_note(tmp_path,monkeypatch):
    monkeypatch.setenv('BIOHARNESS_METHODS_DIR', str(tmp_path))
    note=Path(__file__).resolve().parents[1]/'docs'/'LIANA论文示例.md'
    (tmp_path/note.name).write_bytes(note.read_bytes())
    rows=search_methods('pseudobulk', include_notes=True)
    hit=next(r for r in rows if r['kind']=='note' and 'pseudobulk' in r['summary'])
    assert hit['citation']['pmcid']=='PMC11392821'
    assert hit['citation']['header'] and hit['citation']['status']=='mentioned'
    assert library_info()['paper_count']==21


@pytest.mark.parametrize('q',['10.1038/s41556-024-01469-w','PMID: 39223377','PMC11392821','39223377'])
def test_bibliography(q):
    card = search_methods(q, limit=1)[0]
    assert card['id']=='lr.replicates'
    assert card['citation']['status']=='catalogue'
    assert card['parameter_origin']
    card['citation']['title']='overwritten'
    assert search_methods(q)[0]['citation']['title']!='overwritten'


def test_multi_source_warning():
    assert citation('PMID: 39223377 DOI 10.1038/s41592-023-01909-9')['status']=='ambiguous'
    assert citation('doi:10.1234/unknown')['status']=='unknown'
    assert citation('I am a reference')['status']=='absent'
    assert citation('PMID:39223377 PMC11392821')['status']=='mentioned'
