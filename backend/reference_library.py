"""Provision the pinned, queryable CellMarker snapshot outside the application."""

from hashlib import file_digest
import json
import os
from pathlib import Path
import shutil
from tempfile import NamedTemporaryFile


INDEX_NAME = 'cellmarker3_human_v1.sqlite3'
INDEX_SHA256 = 'ca6f75f429b330cee2376faa7b917335e6bd68135855631daecc2417933a838e'


def checksum(path):
    with path.open('rb') as stream:
        return file_digest(stream, 'sha256').hexdigest()


def shared_index(root, seed):
    directory = Path(os.environ.get('BIOHARNESS_RAG_DIR') or root / 'knowledge') / 'cellmarker3-human-v1'
    target = directory / INDEX_NAME
    if target.is_file() and checksum(target) == INDEX_SHA256:
        return target.resolve()
    if not seed or not seed.is_file():
        return None
    directory.mkdir(parents=True, exist_ok=True)
    metadata = seed.with_name('provenance.json')
    if json.loads(metadata.read_text(encoding='utf-8'))['index_sha256'] != INDEX_SHA256:
        raise ValueError('CellMarker 数据包与参考版本不符。')
    for source, destination in ((metadata, directory / 'provenance.json'), (seed, target)):
        with NamedTemporaryFile(dir=directory, delete=False) as tmp:
            temporary = Path(tmp.name)
        try:
            shutil.copyfile(source, temporary)
            if destination == target and checksum(temporary) != INDEX_SHA256:
                raise ValueError('CellMarker 参考索引校验失败。')
            os.replace(temporary, destination)
        finally:
            temporary.unlink(missing_ok=True)
    return target.resolve()
