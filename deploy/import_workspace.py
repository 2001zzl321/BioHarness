"""Create an independent local app workspace from quiescent, read-only BioHarness archives."""
from contextlib import closing
from hashlib import file_digest
from pathlib import Path
import argparse
import json
import os
import shutil
import sqlite3
from uuid import uuid4


def sha(p):
    with p.open('rb') as f:
        return file_digest(f, 'sha256').hexdigest()


def connection(p):
    return sqlite3.connect(p.as_uri()+'?mode=ro',uri=True,timeout=10)


def snapshot(root):
    with closing(connection(root/'bioharness.sqlite3')) as db:
        db.execute('BEGIN')
        if db.execute('SELECT 1 FROM pending_deletions').fetchone():
            raise ValueError('Pending deletion in earlier workspace.')
        rows={k:db.execute('SELECT * FROM '+k+' ORDER BY 1,2').fetchall() for k in ('runs','versions','uploads')}
        for rid, _, entry in rows['runs']:
            if json.loads(entry)['status'] in ('ready','running'):
                raise ValueError('Analysis is active. Retry when idle.')
            for job in (root/'runs'/rid/'tools').glob('*/job.json'):
                if json.loads(job.read_text(encoding='utf-8'))['status'] in ('running','queued'):
                    raise ValueError('Downstream job is active.')
        return rows


def import_local(primary, additional):
    dst=primary.parent/'BioHarnessStudio'
    if dst.exists() or primary.name!='BioHarness' or primary==additional:
        raise ValueError('The new workspace must be empty and separate from its sources.')
    staging=dst.with_name('BioHarnessStudio-import-'+uuid4().hex[:10])
    roots=[primary,additional]
    tables=[snapshot(root) for root in roots]
    with closing(connection(primary/'bioharness.sqlite3')) as source:
        staging.mkdir()
        with closing(sqlite3.connect(staging/'bioharness.sqlite3')) as new:
            source.backup(new)
            new.execute('PRAGMA foreign_keys=ON')
            with new:
                for name,rows in tables[1].items():
                    if rows:
                        new.executemany('INSERT INTO '+name+' VALUES ('+','.join(['?']*len(rows[0]))+')',rows)
            if new.execute('PRAGMA foreign_key_check').fetchall() or new.execute('PRAGMA integrity_check').fetchone()[0]!='ok':
                raise ValueError('New archive database verification failed.')
    if (primary/'policies.sqlite3').is_file():
        with closing(connection(primary/'policies.sqlite3')) as source, closing(sqlite3.connect(staging/'policies.sqlite3')) as new:
            source.backup(new)
    copied=0
    for src,records in zip(roots,tables):
        targets=[src/'runs'/r[0] for r in records['runs']]+[src/'uploads'/r[0] for r in records['uploads']]
        targets.extend(src/d for d in ('fine','geo_context','knowledge'))
        for folder in targets:
            if not folder.is_dir():
                continue
            for item in folder.rglob('*'):
                if not item.is_file():
                    continue
                if item.is_symlink() or item.resolve()!=item or not item.is_relative_to(src):
                    raise ValueError('Unexpected link in app state.')
                out=staging/item.relative_to(src)
                if not out.resolve().is_relative_to(staging):
                    raise ValueError('Invalid destination path.')
                out.parent.mkdir(parents=True,exist_ok=True)
                if not out.exists():
                    shutil.copy2(item,out)
                    copied+=1
                if sha(item)!=sha(out):
                    raise ValueError('File changed during migration or name collision.')
        for _,entry in records['uploads']:
            file=json.loads(entry)
            path=(staging/file['relative']).resolve()
            if not path.is_relative_to(staging/'uploads') or sha(path)!=file['sha256']:
                raise ValueError('Upload checksum mismatch.')
        if records!=snapshot(src):
            raise ValueError('Source changed during import, do not switch.')
    actual=snapshot(staging)
    for k in actual:
        if sorted(actual[k])!=sorted(tables[0][k]+tables[1][k]):
            raise ValueError('Database copy mismatch.')
    if dst.exists():
        raise FileExistsError(dst)
    os.rename(staging,dst)
    print(json.dumps(dict(tasks=len(actual['runs']),versions=len(actual['versions']),files=copied,
                          uploads=len(actual['uploads']),tool_records=len(list((dst/'runs').glob('*/tools/*/job.json'))))))


if __name__=='__main__':
    parser=argparse.ArgumentParser()
    parser.add_argument('--primary',type=Path,required=True)
    parser.add_argument('--additional',type=Path,required=True)
    args=parser.parse_args()
    import_local(args.primary.resolve(strict=True),args.additional.resolve(strict=True))
