"""Bounded local attachment previews passed to the workbench, separate from RNA counts."""

import csv
from io import StringIO
from pathlib import Path
from xml.etree import ElementTree
from zipfile import BadZipFile, ZipFile


TEXT_BYTES = 192_000
XML_BYTES = 1_000_000
PREVIEW_CHARS = 8_000


def _text(path):
    with path.open('rb') as handle:
        raw = handle.read(TEXT_BYTES + 1)
    if b'\0' in raw:
        raise ValueError('文本资料包含二进制内容。')
    try:
        decoded = raw[:TEXT_BYTES].decode('utf-8-sig', errors='strict')
    except UnicodeDecodeError:
        decoded = raw[:TEXT_BYTES].decode('gb18030', errors='replace')
    return decoded, len(raw) > TEXT_BYTES


def _xml(archive, name):
    info = archive.getinfo(name)
    if info.file_size > XML_BYTES:
        raise ValueError('文档 XML 超过预览范围。')
    data = archive.read(info)
    if b'<!DOCTYPE' in data.upper() or b'<!ENTITY' in data.upper():
        raise ValueError('文档包含外部 XML 声明。')
    return ElementTree.fromstring(data)


def _word(path):
    with ZipFile(path) as archive:
        root = _xml(archive, 'word/document.xml')
        return '\n'.join(''.join(node.itertext()) for node in root.iter() if node.tag.endswith('}p'))


def _workbook(path):
    with ZipFile(path) as archive:
        workbook = _xml(archive, 'xl/workbook.xml')
        names = [item.get('name', '') for item in workbook.iter() if item.tag.endswith('}sheet')]
    return '工作表 · ' + '、'.join(names[:40]), len(names)


def preview(path: Path, name: str):
    suffix = Path(name).suffix.lower()
    record = {'name': name, 'status': 'PASS', 'format': suffix.lstrip('.')}
    try:
        if suffix in {'.txt', '.md', '.csv', '.tsv'}:
            text, truncated = _text(path)
            if suffix in {'.csv', '.tsv'}:
                header = next(csv.reader(StringIO(text), delimiter='\t' if suffix == '.tsv' else ','), [])
                record['columns'] = [title[:90] for title in header[:40]]
            record['truncated'] = truncated or len(text) > PREVIEW_CHARS
            record['preview'] = text[:PREVIEW_CHARS]
        elif suffix == '.docx':
            text = _word(path)
            record.update(preview=text[:PREVIEW_CHARS], truncated=len(text) > PREVIEW_CHARS)
        elif suffix == '.xlsx':
            text, sheets = _workbook(path)
            record.update(preview=text[:PREVIEW_CHARS], sheets=sheets, truncated=sheets > 40,
                          detail='已识别工作表。表内数值仍可在原文件核对。')
        elif suffix == '.pdf':
            with path.open('rb') as handle:
                if handle.read(5) != b'%PDF-':
                    raise ValueError('文件与 PDF 格式不一致。')
            record.update(status='INFO', detail='已识别 PDF。此版保留附件供查阅。')
        else:
            record.update(status='INFO', detail='此类附件已保留。')
    except (OSError, ValueError, KeyError, RuntimeError, BadZipFile, ElementTree.ParseError, csv.Error):
        record.update(status='WARN', detail='无法提取有限预览。可核对文件格式或打开原始资料。')
    return record
