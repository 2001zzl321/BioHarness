"""Verified projections of saved subcluster assignments for the tool catalogue."""
from collections import Counter, defaultdict
import csv
from functools import lru_cache
import re


@lru_cache(maxsize=24)
def _statistics(path, checksum):
    """Caller verifies the file digest on each access. Cache aggregates, never identifiers."""
    if not checksum:
        raise ValueError('缺少亚簇映射摘要。')
    source=defaultdict(Counter)
    samples=defaultdict(Counter)
    sides=defaultdict(Counter)
    by_side=defaultdict(set)
    seen=set()
    with path.open(encoding='utf-8-sig',newline='') as f:
        for item in csv.DictReader(f):
            tag,cell,side=item['subcluster'],item['cell_id'],item['group']
            if not cell or cell in seen or side not in ('A','B') or not item['source_cluster']:
                raise ValueError('亚簇映射含有重复或不完整的细胞。')
            seen.add(cell)
            source[tag][item['source_cluster']]+=1
            by_side[side].add(item['source_cluster'])
            if item.get('sample_id'):
                samples[tag][item['sample_id']]+=1
            sides[tag][side]+=1
    return source,samples,sides,by_side


def descendants(job,summary,assignments,checksum):
    """Return everything or nothing for a single version, including nested reclustering."""
    source,samples,sides,by_side=_statistics(assignments,checksum)
    parents=job['groups']
    jid=job['id']
    if not 1<=len(parents)<=2 or not re.fullmatch('[0-9a-f]{20}',jid):
        raise ValueError('重聚类来源不完整。')
    if any(not by_side[side] <= {str(c) for c in g['clusters']} for g,side in zip(parents,'AB')):
        raise ValueError('原始簇与重聚类所选 A/B 群不对应。')
    lineage=parents[0].get('subset_path',[])
    if any(g.get('subset_path',[])!=lineage for g in parents) or jid in lineage:
        raise ValueError('上游亚簇版本不一致。')
    with summary.open(encoding='utf-8-sig',newline='') as f:
        rows=list(csv.DictReader(f))
    if not rows or len(rows)!=len(source) or set(source)!={r['subcluster'] for r in rows}:
        raise ValueError('亚簇汇总与细胞清单不一致。')
    totals=Counter()
    result=[]
    for row in rows:
        tag=row['subcluster']
        n=int(row['n_cells'])
        if not re.fullmatch(r'\d+',tag) or n<=0 or n!=sum(source[tag].values()):
            raise ValueError('亚簇细胞数与原始映射不一致。')
        contribution=[int(row.get(k) or 0) for k in 'AB']
        if (contribution!=[sides[tag][k] for k in 'AB'] or
                len(parents)==1 and contribution[1]):
            raise ValueError('亚簇来源计数不一致。')
        totals.update(sides[tag])
        contributing=[g for g,num in zip(parents,contribution) if num]
        allowed={str(c) for g in contributing for c in g['clusters']}
        if not set(source[tag])<=allowed:
            raise ValueError('亚簇超出所属母群。')
        counts=dict(source[tag])
        sample_top=max(samples[tag].values())/n if samples[tag] and sum(samples[tag].values())==n else None
        markers=(row.get('detection_markers') or '')[:320]
        result.append(dict(id='z'+jid+'-'+tag,kind='derived',source='重聚类',
            name=' / '.join(g['name'] for g in contributing)+' · 亚簇 '+tag,
            subcluster=tag,subset_job=jid,n_cells=n,clusters=sorted(counts,key=int),
            parent_ids=[g['id'] for g in parents],parent_names=[g['name'] for g in parents],
            parent_counts=contribution[:len(parents)],parent_sources=[g['source'] for g in parents],
            resolution=job.get('params',{}).get('resolution'),subset_path=[*lineage,jid],
            source_counts=counts,n_samples=len(samples[tag]),sample_top_fraction=sample_top,
            created_at=job['created_at'],markers=markers,detection_markers=markers))
    if any(totals[k]!=g['n_cells'] for k,g in zip('AB',parents)):
        raise ValueError('重聚类没有完整覆盖母群，暂不开放复用。')
    return result


def describe(groups):
    """Compact history for the task page, independent of the most recent tool."""
    versions={}
    for g in groups:
        if g['kind']!='derived':
            continue
        version=versions.setdefault(g['subset_job'],dict(
            id=g['subset_job'],parents=g['parent_names'],created_at=g['created_at'],
            resolution=g['resolution'],n_cells=0,children=[]))
        version['n_cells']+=g['n_cells']
        version['children'].append({'id':g['id'],'tag':g['subcluster'],'n':g['n_cells']})
    return list(versions.values())

