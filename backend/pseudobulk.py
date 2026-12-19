"""Donor-aware expression contrasts on an immutable RNA snapshot."""
from collections import Counter, defaultdict
import csv
from functools import lru_cache
import os
from pathlib import Path
import re
import subprocess
from typing import Literal

from pydantic import BaseModel, ConfigDict, Field

from . import subsets
from .cell_planner import catalogue, digest
from .engine import _sha
from .local_engines import r_env


class Sample(BaseModel):
    model_config = ConfigDict(extra='forbid', strict=True)
    sample_id: str = Field(min_length=1,max_length=256)
    donor: str = Field(default='',max_length=64)
    arm: Literal['A','B','both','exclude']


class Design(BaseModel):
    model_config = ConfigDict(extra='forbid', strict=True, allow_inf_nan=False)
    binding: str = Field(pattern=r'^[0-9a-f]{64}$')
    groups: list[str] = Field(min_length=1,max_length=2)
    paired: bool
    engine: Literal['welch','limma']
    rows: list[Sample] = Field(min_length=1,max_length=512)
    min_cells: int = Field(default=20,ge=3,le=5000)
    min_cpm: float = Field(default=1.,ge=.01,le=100)
    fdr: float = Field(default=.05,ge=.001,le=.25)
    log2fc: float = Field(default=.5,ge=0,le=5)
    ora: bool = False


@lru_cache(maxsize=4)
def _probe(executable):
    if not executable:
        return ''
    try:
        r=subprocess.run([executable,'--vanilla','-e',
            "suppressPackageStartupMessages(library(limma)); cat(as.character(packageVersion('limma')))"],
            capture_output=True,timeout=10,creationflags=getattr(subprocess,'CREATE_NO_WINDOW',0))
        version=r.stdout.decode('ascii',errors='ignore').strip()
        return version if not r.returncode and re.fullmatch(r'[0-9.]+',version) else ''
    except (OSError,subprocess.TimeoutExpired):
        return ''


def limma_version():
    return _probe(r_env('limma').get('BIOHARNESS_RSCRIPT'))


@lru_cache(maxsize=16)
def _sample_counts(path,checksum):
    counts=defaultdict(Counter)
    with path.open(encoding='utf-8-sig',newline='') as f:
        for row in csv.DictReader(f,delimiter='\t'):
            sid=row.get('sample_id','')
            if not sid or not row.get('cluster'):
                raise ValueError('归档缺少样本或原始簇编号，请从多样本输入重新分析。')
            counts[sid][row['cluster']]+=1
    return counts


def samples(flow,run,cat,jobs):
    stage=next(s for s in run['stages'] if any(a['id']==cat['source_id'] for a in s.get('artifacts',[])))
    table=next((a for a in stage['artifacts'] if a['name']=='cells.tsv'),None)
    if not table:
        raise ValueError('当前 RNA 归档缺少细胞样本对应表。')
    path=flow.artifact_path(run['id'],table['id'])
    counts=_sample_counts(path,table['sha256'])
    out={sid:dict(sample_id=sid,n_cells=sum(c.values()),clusters=dict(c),subs={}) for sid,c in counts.items()}
    by_job={}
    for group in cat['groups']:
        jid=group.get('subset_job')
        if not jid:
            continue
        if jid not in by_job:
            f=jobs.file(run['id'],jid,'subclusters.csv')
            by_job[jid]=subsets._statistics(f,_sha(f))[1]
        values=by_job[jid][str(group['subcluster'])]
        for sid,row in out.items():
            key=re.sub(r'^(\s*[+=@-])',r"'\1",sid)
            row['subs'][group['id']]=values.get(key,0)
    return list(out.values())


def validate(data, available):
    if set(available)!={r.sample_id for r in data.rows} or len(available)!=len(data.rows):
        raise ValueError('请列出此版本全部样本，每个样本只出现一次。不参与的样本请标为排除。')
    dual=len(data.groups)==2
    if dual and not data.paired:
        raise ValueError('比较两群时应在同一供体内配对。')
    sets={'A':set(),'B':set()}
    rows=[]
    for row in sorted(data.rows,key=lambda x:x.sample_id):
        item=row.model_dump()
        donor=row.donor.strip().casefold()
        if row.arm=='exclude':
            item['donor']=''
        else:
            if not re.fullmatch(r'[^\W_][\w.-]{0,63}',donor):
                raise ValueError('请提供供体代号，以字母或数字开头，可用中文、点、短横线和下划线。')
            if (row.arm=='both')!=dual:
                raise ValueError('单群条件比较请指定 A/B。两细胞群配对请选择共同样本。')
            item['donor']=donor
            for arm in ('AB' if dual else row.arm):
                sets[arm].add(donor)
        rows.append(item)
    if data.paired and sets['A']!=sets['B']:
        raise ValueError('配对设计需要每位供体同时具备 A 和 B。请补齐或排除不完整配对。')
    if not data.paired and sets['A'] & sets['B']:
        raise ValueError('独立组出现相同供体。请改用配对设计或核对供体代号。')
    if min(map(len,sets.values()))<3:
        raise ValueError('本工具要求每组至少 3 个独立供体，配对时至少 3 对。技术重复不增加供体数。')
    return dict(data.model_dump(),rows=rows)


def resolve_design(jobs,run,cat,data):
    from .cell_analysis import Request, resolve
    # Reuse version, hierarchy and non-overlap checks without requiring a second group.
    if data.binding!=cat['binding']:
        raise ValueError('RNA 或注释版本已改变，请重新选择样本和细胞群。')
    if len(data.groups)==2:
        groups=resolve(Request(binding=data.binding,groups=data.groups,tools=['de']),cat)['groups']
    else:
        groups=[g for g in cat['groups'] if g['id']==data.groups[0]]
        if len(groups)!=1:
            raise ValueError('所选细胞群不属于此版本。')
    design=validate(data,[s['sample_id'] for s in samples(jobs.flow,run,cat,jobs)])
    version=limma_version() if data.engine=='limma' else ''
    if data.engine=='limma' and not version:
        raise ValueError('本机未检测到可用的 R/limma。请安装或明确选择探索性检验。')
    return dict(binding=data.binding,source_id=cat['source_id'],revision=cat['revision'],
                groups=groups,scope='pseudobulk',tools=['pseudobulk']+(['ora'] if data.ora else []),
                design=design,params=dict(fdr=data.fdr,log2fc=data.log2fc),limma_version=version,
                statistics_sha256=digest([_sha(Path(__file__).with_name(f)) for f in
                    ['pseudobulk.py','pseudobulk_worker.py','pseudobulk_limma.R']]))


def plan_status(jobs,run,group_ids,ora=False,params=None,selected=None):
    if not group_ids:
        return None
    cat=catalogue(jobs.flow,run)
    rid=run['id']
    matches=[j for j in jobs.list(rid) if j.get('scope')=='pseudobulk'
             and j['binding']==cat['binding'] and [g['id'] for g in j['groups']]==list(group_ids)
             and (not ora or j['design']['ora']) and all(j['design'].get(k)==v
             for k,v in (params or {}).items() if k in ('fdr','log2fc','min_cells','min_cpm','paired'))]
    if not matches:
        return None
    active=[j for j in matches if j['status'] in ('queued','running')]
    if selected and not active:
        matches=[j for j in matches if j['id']==selected]
        if not matches:
            return None
    if len(matches)>1 and not active:
        options=[dict(id=j['id'],detail=('配对' if j['design']['paired'] else '独立')+
            f" · {j['design']['engine']} · FDR {j['design']['fdr']:g} · {j['id'][:8]}")
            for j in matches if j['status']=='completed']
        return dict(status='ambiguous',id=None,options=options,
            detail='当前有多份样本设计。请先在结果记录核对供体分组，再指定计划使用的结果。')
    job=jobs.get(rid,(active or matches)[0]['id'])
    detail=job['detail']
    if job['status']=='completed':
        if not job.get('results') or not any(f['name']=='pseudobulk.csv' for f in job.get('files',[])):
            return None
        try:
            import json
            receipt=json.loads(jobs.file(rid,job['id'],'analysis.json').read_text('utf-8-sig'))
            if any(receipt.get(k)!=job.get(k) for k in ('id','run_id','design','groups','binding','tools')) or not receipt.get('report',{}).get('ok'):
                return None
            for f in job['files']:
                jobs.file(rid,job['id'],f['name'])
            for g in job['groups']:
                if g.get('subset_job') and _sha(jobs.file(rid,g['subset_job'],'subclusters.csv'))!=g['subset_sha256']:
                    return None
        except (ValueError,KeyError,OSError):
            return None
        detail=' '.join(r['summary'] for r in receipt['report']['results'])
    return dict(id=job['id'],status='running' if job['status']=='queued' else job['status'],detail=detail)


def register(app,flow,jobs):
    base='/api/runs/{run_id}/pseudobulk'

    @app.get(base)
    def options(run_id: str):
        run=flow.get(run_id)
        if not run:
            raise KeyError(run_id)
        cat=catalogue(flow,run)
        history=jobs.list(run_id)
        jobs.extend(run_id,cat,history)
        version=limma_version()
        from .geo_donors import suggest
        rows=samples(flow,run,cat,jobs)
        hints=suggest(flow.root,run.get('title',''),[s['sample_id'] for s in rows])
        return dict(binding=cat['binding'],groups=cat['groups'],samples=rows,donor_hints=hints,
                    engines=['limma','welch'] if version else ['welch'],limma_version=version,
                    jobs=[j for j in history if j.get('scope')=='pseudobulk' and j['binding']==cat['binding']])

    @app.post(base)
    def submit(run_id: str,data: Design):
        return jobs.submit(run_id,data)

