"""Compare common named directions over independent runs. No cell-level replication."""
import csv
import json
from itertools import combinations, product
from math import comb, isfinite
from random import Random
from statistics import fmean
from pydantic import BaseModel, ConfigDict, Field
from typing import Literal
from .cell_planner import catalogue


class Record(BaseModel):
    model_config = ConfigDict(extra='forbid', strict=True)
    run: str = Field(pattern=r'^[a-f0-9]{32}$')
    job: str = Field(pattern=r'^[a-f0-9]{20}$')
    donor: str = Field(pattern=r'^[A-Za-z0-9_-]{1,32}$')
    condition: Literal['A','B']


class Design(BaseModel):
    model_config = ConfigDict(extra='forbid', strict=True, allow_inf_nan=False)
    entries: list[Record] = Field(min_length=2,max_length=40)
    paired: bool = False
    confirmed: bool
    metric: Literal['count','score'] = 'score'
    fdr: float = Field(default=.05,ge=.000001,le=1)


def _eligible(job):
    return (job.get('scope') in ('all','focus','multi') and job['status']=='completed'
            and job['tools']==['lr'] and job['groups'] and
            all(g['kind']=='type' for g in job['groups']))


def _source(run):
    matrices=sorted(f['sha256'] for f in run['files'] if f['kind'] in ('h5','matrix','h5ad'))
    if len(matrices)!=1:
        raise ValueError('比较要求每项任务只有一份独立样本的原始矩阵。')
    return matrices[0]


def _signature(job):
    p=job['params']
    return (p['min_pct'],p['lr_min_cells'],p['lr_self'],job['references']['lrc2p.csv'])


def _validate_sample(flow,run,receipt):
    """Quick networks lack the statistics block. Check their source independently."""
    files=flow._coarse_annotation_artifacts(run)
    if not files or files['annotated.h5ad']['sha256']!=receipt['source_sha256']:
        raise ValueError('网络凭据与当前 RNA 归档不匹配。')
    path=flow.artifact_path(run['id'],files['cells.tsv']['id'])
    first=None
    with path.open(encoding='utf-8-sig',newline='') as handle:
        reader=csv.reader(handle,delimiter='\t')
        header=next(reader,[])
        if header.count('sample_id')!=1:
            raise ValueError('缺少唯一的 sample_id 列，无法核验单样本归档。')
        idx=header.index('sample_id')
        for row in reader:
            name=row[idx].strip() if idx<len(row) else ''
            if not name or (first is not None and name!=first):
                raise ValueError('样本编号缺失或检测到多个样本，每份网络只允许一个样本。')
            first=name
    if first is None:
        raise ValueError('当前 RNA 归档的细胞表为空。')


def _values(result,job,metric):
    """Align by name. Refuse malformed edge indices rather than relabel or overwrite."""
    graph=result['network']
    expected=[g['name'].strip() for g in job['groups'] if g['n_cells']>=job['params']['lr_min_cells']]
    names=[node['name'].strip() for node in graph['nodes']]
    if (names!=expected or not 2<=len(names)<=40 or not all(names) or len(names)!=len(set(names))
            or any(n['id']!=i for i,n in enumerate(graph['nodes']))):
        raise ValueError('网络节点与选群信息不一致或名称重复。')
    values={}
    for edge in graph['edges']:
        s,t=edge['source'],edge['target']
        if any(type(i) is not int or not 0<=i<len(names) for i in (s,t)):
            raise ValueError('网络方向编号无效。')
        direction=(names[s],names[t])
        v=edge[metric]
        if direction in values or type(v) not in (int,float) or not isfinite(v) or v<0 or (metric=='count' and type(v) is not int):
            raise ValueError('网络方向重复或数值无效。')
        values[direction]=v
    return values


def collect(flow,jobs,design):
    seen=set()
    samples={}
    provenance=[]
    sig=None
    for rec in design.entries:
        run=flow.get(rec.run)
        if not run:
            raise ValueError('来源任务已移除。')
        job=jobs.get(rec.run,rec.job)
        if not _eligible(job) or catalogue(flow,run)['binding']!=job['binding']:
            raise ValueError('请使用当前版本、按已命名细胞类型生成的互作网络。')
        if sig is None:
            sig=_signature(job)
        if _signature(job)!=sig:
            raise ValueError('检出率、最低细胞数、群内配对和参考库必须一致。请调整后重算。')
        source=_source(run)
        key=(rec.condition,rec.donor.lower())
        if key in samples or source in seen or rec.run in seen:
            raise ValueError('发现同一矩阵、重复任务或同一条件内重复供体。不能作为独立样本。')
        seen.update((source,rec.run))
        # Read the receipt from its checksum-verified output, not a client payload.
        receipt=json.loads(jobs.file(rec.run,rec.job,'analysis.json').read_text('utf8'))
        if (receipt['id']!=rec.job or receipt['run_id']!=rec.run or receipt['binding']!=job['binding']
                or receipt['groups']!=job['groups'] or _signature(receipt)!=sig):
            raise ValueError('结果凭据与任务不一致。')
        if receipt['source_sha256'] in seen:
            raise ValueError('多个所选任务引用了同一 RNA 归档。')
        seen.add(receipt['source_sha256'])
        result=receipt['report']['results'][0]
        if result.get('statistics',{}).get('sample_count',1)!=1:
            raise ValueError('检测到多样本合并归档。每个比较单位须对应一份独立样本。')
        _validate_sample(flow,run,receipt)
        samples[key]=_values(result,job,design.metric)
        provenance.append(dict(run_id=rec.run,job_id=rec.job,donor=rec.donor,condition=rec.condition,
                               source_sha256=receipt['source_sha256'],input_sha256=source,binding=job['binding'],
                               annotations=sorted({g['source'] for g in job['groups']})))
    return samples,provenance,sig


def compare(samples,paired,alpha):
    a,b=[sorted(d for c,d in samples if c==g) for g in 'AB']
    if not a or not b:
        raise ValueError('A、B 两个条件都要有样本。')
    if (paired and a!=b) or (not paired and set(a)&set(b)):
        raise ValueError('配对设计的供体编号须完全对应，独立设计中两组不能出现同一供体。')
    common=set.intersection(*(set(x) for x in samples.values()))
    if not common:
        raise ValueError('无同名且方向一致的细胞群组合。请统一细胞注释。')
    if len(common)>450:
        raise ValueError('共同方向超过 450 个，请先缩小网络范围。')
    na,nb=len(a),len(b)
    eligible=min(na,nb)>=3
    ways=2**na if paired else comb(na+nb,na)
    exact=ways<=4096
    rng=Random(42)
    trials=[]
    if eligible:
        if paired:
            trials=list(product((-1,1),repeat=na)) if exact else [rng.choices((-1,1),k=na) for _ in range(4095)]
        else:
            ids=range(na+nb)
            trials=list(combinations(ids,na)) if exact else [rng.sample(ids,na) for _ in range(4095)]
    rows=[]
    for src,dst in sorted(common):
        left=[samples['A',d][src,dst] for d in a]
        right=[samples['B',d][src,dst] for d in b]
        values=left+right
        if not all(isfinite(x) and x>=0 for x in values):
            raise ValueError('网络数值无效。')
        ma,mb=fmean(left),fmean(right)
        delta=mb-ma
        pv=None
        if eligible:
            threshold=abs(delta)-1e-12*max(1,abs(ma),abs(mb))
            if paired:
                diffs=[y-x for x,y in zip(left,right)]
                count=sum(abs(sum(x*s for x,s in zip(diffs,signs))/na)>=threshold for signs in trials)
            else:
                total=sum(values)
                totals=(sum(values[i] for i in selection) for selection in trials)
                count=sum(abs((total-x)/nb-x/na)>=threshold for x in totals)
            pv=count/ways if exact else (count+1)/(len(trials)+1)
        rows.append(dict(source=src,target=dst,a=ma,b=mb,delta=delta,p=pv,q=None,passed=False,values=values))
    if eligible:
        rows.sort(key=lambda r:r['p'])
        q=1
        for i in range(len(rows)-1,-1,-1):
            q=min(q,rows[i]['p']*len(rows)/(i+1))
            rows[i].update(q=q,passed=q<=alpha)
    rows.sort(key=lambda r: (r['q'] if eligible else 1,-abs(r['delta'])))
    method=('配对符号翻转' if paired else '独立供体标签置换')+(' · 全枚举' if exact else ' · 抽样')
    # Two-sided balanced tests always contain the observed assignment and its inverse.
    lower=(2 if paired or na==nb else 1)/ways if exact else 1/(len(trials)+1)
    if not eligible:
        method='仅描述 · 每组至少 3 名供体才做检验'
    elif lower>alpha:
        method+=f' · 最小 P ≥ {lower:.3g}，无法通过当前阈值'
    return dict(n_a=na,n_b=nb,columns=['A / '+d for d in a]+['B / '+d for d in b],rows=rows,
        omitted=len(set.union(*(set(v) for v in samples.values()))-common),
        method=method,minimum_p=lower if eligible else None,
        seed=None if exact or not eligible else 42,trials=len(trials),passed=sum(r['passed'] for r in rows))


def register(app,flow,jobs):
    @app.get('/api/cohort')
    def options():
        choices=[]
        for run in flow.list_runs():
            try:
                history=[j for j in jobs.list(run['id']) if _eligible(j)]
                if not history:
                    continue
                binding=catalogue(flow,run)['binding']
                for j in history:
                    if j['binding']==binding:
                        choices.append(dict(run=run['id'],title=run['title'],job=j['id'],when=j['created_at'],
                            groups=len(j['groups']),min_pct=j['params']['min_pct'],minimum=j['params']['lr_min_cells'],
                            self_pairs=bool(j['params']['lr_self']),labels=sorted({g['source'] for g in j['groups']})))
            except (FileNotFoundError,KeyError,ValueError):
                continue
        return dict(choices=choices)

    @app.post('/api/cohort')
    def analyze(data:Design):
        if not data.confirmed:
            raise ValueError('请核对供体、条件及注释可比性。')
        with jobs.lock:
            samples,provenance,sig=collect(flow,jobs,data)
        return dict(**compare(samples,data.paired,data.fdr),provenance=provenance,paired=data.paired,
            metric=data.metric,fdr=data.fdr,min_pct=sig[0],min_cells=sig[1],self_pairs=sig[2],reference_sha256=sig[3])
