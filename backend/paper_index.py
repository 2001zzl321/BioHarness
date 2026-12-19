"""Bounded, read-only document extraction and source identity checks."""
import hashlib
import json
import os
import re
import subprocess
import sys
import threading
import time
from collections import Counter, OrderedDict
from functools import lru_cache
from itertools import islice
from pathlib import Path

BIB = Path(__file__).resolve().parents[1] / 'config' / 'methods' / 'bibliography.json'
_DOI = re.compile(r'(?<![\w.])10\.\d{4,9}/[-._;()/:a-z0-9]+', re.I)
_PMID = re.compile(r'\b(?:PMID\s*:?\s*|pubmed\.ncbi\.nlm\.nih\.gov/)([1-9]\d{5,8})\b', re.I)
_PMC = re.compile(r'\bPMC[1-9]\d{4,8}\b', re.I)
_PDF_LOCK = threading.Lock()
_PDF_CACHE = OrderedDict()
_PDF_LIMIT = 12 * 1024 * 1024
_TEXT_LIMIT = 256 * 1024
_ISSUES = {
    'encrypted': 'PDF 已加密', 'no_text': 'PDF 无可提取文字，请先用 OCR 转为文本',
    'invalid': '无法读取文档或编码有误', 'unavailable': '未安装 pypdf',
    'duplicate': '重复文档', 'oversize': '文件过大或超出总量',
    'timeout': '提取超时', 'limit': '达到本轮检索上限', 'partial': '仅收录部分内容'
}


@lru_cache(maxsize=1)
def bibliography():
    entries = json.loads(BIB.read_text(encoding='utf-8'))
    by_id = {}
    for index, paper in enumerate(entries):
        if not _DOI.fullmatch(paper['doi']) or not paper['pmid'].isdigit():
            raise ValueError('文献索引的 DOI 或 PMID 格式有误。')
        for identifier in ['doi:'+paper['doi'], 'pmid:'+paper['pmid'], paper['pmcid']]:
            if identifier and identifier.lower() in by_id:
                raise ValueError('文献索引编号重复。')
            if identifier:
                by_id[identifier.lower()] = index
    return entries, by_id


def identifiers(text):
    for match in _DOI.finditer(text):
        value = match[0].lower().rstrip('.,;:')
        if value.count(')') > value.count('('):
            value = value.rstrip(')')
        yield 'doi:'+value
    for match in _PMID.finditer(text):
        yield 'pmid:'+match[1]
    for match in _PMC.finditer(text):
        yield match[0].lower()


def citation(text, *, curated=False):
    papers, by_id = bibliography()
    ids = list(dict.fromkeys(identifiers(text)))
    matches = {by_id[k] for k in ids if k in by_id}
    if len(matches) > 1 or (len(ids) > 1 and any(k not in by_id for k in ids)):
        return dict(status='ambiguous')
    if matches:
        return dict(status='catalogue' if curated else 'mentioned', **papers[matches.pop()])
    return dict(status='unknown' if ids else 'absent')


def _pdf(data, digest, deadline):
    # The API calls this from a sync handler in the server's worker pool.
    if not _PDF_LOCK.acquire(timeout=max(0, deadline-time.monotonic())):
        return {'error': 'timeout'}
    try:
        if digest in _PDF_CACHE:
            _PDF_CACHE.move_to_end(digest)
            return _PDF_CACHE[digest]
        seconds = min(7, deadline-time.monotonic())
        if seconds <= 0:
            return {'error': 'timeout'}
        try:
            result = subprocess.run(
                [sys.executable, '-I', '-B', '-X', 'utf8', str(Path(__file__).with_name('paper_pdf.py'))],
                input=data, stdout=subprocess.PIPE, stderr=subprocess.DEVNULL, timeout=seconds,
                creationflags=getattr(subprocess, 'CREATE_NO_WINDOW', 0), check=True)
            output = json.loads(result.stdout)
        except subprocess.TimeoutExpired:
            return {'error': 'timeout'}
        except (ValueError, OSError, subprocess.CalledProcessError):
            return {'error': 'invalid'}
        _PDF_CACHE[digest] = output
        while len(_PDF_CACHE) > 8:
            _PDF_CACHE.popitem(last=False)
        return output
    finally:
        _PDF_LOCK.release()


def read_notes(directory, chunks):
    rows, issues = [], Counter()
    if directory is None:
        return rows, {}
    try:
        directory.mkdir(parents=True, exist_ok=True)
        with os.scandir(directory) as entries:
            files = sorted((Path(f.path) for f in islice(entries, 512)
                            if f.name.lower().endswith(('.txt', '.md', '.pdf'))
                            and f.is_file(follow_symlinks=False)), key=lambda f: f.name)
    except OSError:
        return rows, {_ISSUES['invalid']: 1}
    seen = set()
    budget, pdfs = 36 * 1024 * 1024, 0
    deadline = time.monotonic() + 12
    for i, path in enumerate(files):
        if i >= 64 or budget <= 0 or len(rows) >= 2048 or time.monotonic() > deadline:
            issues['limit'] += len(files)-i
            break
        is_pdf = path.suffix.lower() == '.pdf'
        if is_pdf and pdfs >= 8:
            issues['limit'] += 1
            continue
        limit = min(budget, _PDF_LIMIT if is_pdf else _TEXT_LIMIT)
        try:
            if path.is_symlink() or not path.is_file() or path.stat().st_size > limit:
                issues['oversize'] += 1
                continue
            with path.open('rb') as stream:
                data = stream.read(limit+1)
            budget -= len(data)
            if len(data) > limit:
                issues['oversize'] += 1
                continue
            digest = hashlib.sha256(data).hexdigest()
            if digest in seen:
                issues['duplicate'] += 1
                continue
            seen.add(digest)
            if is_pdf:
                pdfs += 1
                result = _pdf(data, digest, deadline)
                if result.get('error'):
                    issues[result['error']] += 1
                    continue
                pages, partial = result['pages'], result['partial']
            else:
                text = data.decode('utf-8-sig')
                if not text.strip() or '\x00' in text:
                    issues['invalid'] += 1
                    continue
                pages, partial = [(None, text)], False
        except (OSError, UnicodeError):
            issues['invalid'] += 1
            continue
        header_ref = citation(pages[0][1][:1500])
        number = 0
        for page, text in pages:
            for chunk in chunks(text):
                if len(rows) >= 2048:
                    partial = True
                    break
                number += 1
                locator = (f'第 {page} 页 · ' if page else '') + f'段 {number}'
                ref = citation(chunk)
                if ref['status'] == 'absent' and header_ref['status'] != 'absent':
                    ref = dict(header_ref, header=True)
                rows.append(dict(id=f'note.{digest[:16]}.{number}', title=f'{path.stem[:75]} · {locator}',
                                 source='本地 PDF · 仅本机' if is_pdf else '本地笔记 · 仅本机',
                                 kind='note', year='', url='', tools=[], page=page, citation=ref,
                                 source_id='note:'+digest, evidence_type='note', version=digest[:16], locator=locator,
                                 summary=chunk, scope='仅供本机查阅', parameters='本地材料的数字不会自动写入分析。',
                                 limitations='分段、引文及版面顺序可能有误。请回到原文核对。'))
            if len(rows) >= 2048:
                break
        if partial:
            issues['partial'] += 1
    return rows, {_ISSUES[k]: v for k, v in issues.items()}
