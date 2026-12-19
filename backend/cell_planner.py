"""Resolve human requests against the actual, versioned RNA group catalogue."""
import csv
import hashlib
import json
import re
import unicodedata
from pathlib import Path

from .annotation_service import _read
from .method_library import search_methods
from .workspace_chat import _semantic_input
from . import review_assistant as review

TOOLS = {
    'de': '两群差异表达', 'ora': '分方向功能富集', 'lr': '双向配体受体共表达',
    'subcluster': '选群重聚类', 'dpt': '探索拟时序',
}
FIELDS = {
    'min_pct': ['最低检出比例', 0.10, 0, 1, 0.01, ['de', 'lr']],
    'log2fc': ['最低 |log₂FC|', 0.5, 0, 20, 0.1, ['de']],
    'fdr': ['FDR 上限', 0.05, 0.000001, 1, 0.01, ['de', 'ora']],
    'resolution': ['Leiden 分辨率', 0.6, 0.05, 3, 0.05, ['subcluster']],
    'dpt_root': ['起点簇', -1, -1, 2147483647, 1, ['dpt']],
    'n_neighbors': ['邻居数', 15, 3, 100, 1, ['subcluster', 'dpt']],
    'seed': ['随机种子', 0, 0, 2147483647, 1, ['subcluster', 'dpt']],
    'lr_min_cells': ['每群最少细胞', 10, 3, 10000, 1, ['atlas']],
    'lr_top': ['每方向展示前几对', 10, 1, 10, 1, ['atlas']],
    'lr_engine':['统计引擎',0,0,3,1,['stats']],
    'lr_perms':['置换次数',999,19,9999,1,['stats']],
    'lr_self': ['包含群内自互作', 0, 0, 1, 1, ['atlas']],
}
PATTERNS = {
    'min_pct': r'min[ ._-]?pct|(?:最低)?检出(?:率|比例)|表达比例',
    'log2fc': r'(?:avg_)?log[2₂]?[ _]?fc|logfc\.threshold|倍数阈值', 'fdr': r'fdr|p[._ ]?adj|校正后p值',
    'resolution': r'resolution|分辨率', 'n_neighbors': r'n[ _]?neighbors|邻居数', 'seed': r'seed|随机种子',
    'lr_min_cells':r'每群(?:最少|至少|不低于)|最少细胞数|min[._ ]?cells',
    'lr_perms':r'(?:置换|重排)(?:次数|检验)?|nboot|permutations?',
    'lr_top':r'(?:每个?)?方向(?:保留|展示)?前|top',
}
ALIASES = {
    't': ['T细胞','T淋巴细胞'], 'b': ['B细胞','B淋巴细胞'], 'epithelial':['上皮细胞','上皮'],
    'endothelial':['内皮细胞','内皮'], 'fibroblast':['成纤维细胞','成纤维'], 'macrophage':['巨噬细胞','巨噬'],
    'mast':['肥大细胞'], 'dendritic':['树突状细胞','树突细胞','DC细胞'], 'monocyte':['单核细胞'],
    'nk':['自然杀伤细胞','NK细胞'], 'plasma':['浆细胞'], 'neutrophil':['中性粒细胞'],
    'cd4t':['CD4T细胞','CD4+T细胞'], 'cd8t':['CD8T细胞','CD8+T细胞'],
}
INTENTS = {'de': r'差异表达|差异基因|比较两群|差异分析|差异比较|比较.*差异|differential expression|\bdeg?s?\b',
           'ora': r'功能分析|功能比较|功能差异|细胞.*功能|做功能|富集|通路|enrichment|\bora\b',
           'lr': r'互作|通讯|通信|配体|受体对|ligand|receptor|cellchat|cellphonedb|liana',
           'subcluster': r'亚群分析|分亚群|重聚类|重新聚类|分亚簇|二次聚类|亚型分析|再聚类|subcluster(?!s?\s*#?\s*\d)|recluster',
           'dpt': r'拟时|伪时|轨迹分析|pseudotime|\bdpt\b'}


def digest(value):
    return hashlib.sha256(json.dumps(value, sort_keys=True, ensure_ascii=False).encode()).hexdigest()


def catalogue(flow, run):
    source = flow.annotation_source(run['id'])
    if not source:
        raise ValueError('请先完成 RNA 聚类，再按簇或细胞类型分析。')
    saved = run.get('annotation') or {}
    archives = saved.get('archives', []) if saved.get('source_artifact_id') == source['id'] else []
    preview = {}
    if archives:
        entries = archives[-1]['artifacts']
        revision = archives[-1]['id']
        origin = '人工确认'
    else:
        entries = next(stage['artifacts'] for stage in run['stages']
                       if any(x['id'] == source['id'] for x in stage.get('artifacts', [])))
        revision = source['id']
        origin = '粗注释'
        record = _read(flow._disk_path(Path('fine') / source['id'] / 'preview.json')) or {}
        if record.get('binding', {}).get('source_sha256') == source['sha256']:
            preview = {str(x['cluster']): x.get('preliminary') or {} for x in record.get('clusters', [])}
            revision = record.get('evidence_sha256') or revision
    table = next((x for x in entries if x['name'] == 'clusters.tsv'), None)
    if not table:
        raise ValueError('当前版本缺少 clusters.tsv，请检查 RNA 归档。')
    groups, clusters = {}, []
    with flow.artifact_path(run['id'], table['id']).open(encoding='utf-8-sig', newline='') as file:
        for row in csv.DictReader(file, delimiter='\t'):
            cid, n = row['cluster'], int(row['n_cells'])
            candidate = preview.get(cid, {})
            label, provenance = row['cell_type'].strip(), origin
            if candidate.get('status') == 'candidate' and candidate.get('cell_type'):
                label, provenance = candidate['cell_type'], '候选待核'
            clusters.append(dict(id='c'+cid, name='簇 '+cid, clusters=[cid], n_cells=n,
                                 source='Leiden', label=label, kind='cluster'))
            for key, name in (('type', label), ('subtype', row.get('cell_subtype', '').strip())):
                if name.lower() in ('unknown', 'unassigned', 'na', 'nan', '', '未知'):
                    continue
                gid = key[0] + digest([key, name])[:12]
                entry = groups.setdefault(gid, dict(id=gid, name=name, kind=key, source=provenance, clusters=[], n_cells=0))
                if provenance == '候选待核':
                    entry['source'] = provenance
                entry['clusters'].append(cid)
                entry['n_cells'] += n
    options = list(groups.values()) + clusters
    return dict(groups=options, binding=digest([source['id'], source['sha256'], revision, options]),
                source_id=source['id'], revision=revision, fields=FIELDS, tools=TOOLS)


def norm(text):
    return re.sub(r'[\s+_-]', '', text.casefold())


def resolve_groups(text, groups,limit=2):
    text = re.sub(r'(?i)(?<![a-z0-9])([tb])\s*(和|与|、|vs\.?)\s*([tb])\s*细胞',r'\1细胞\2\3细胞',text)
    text = _SUB_IDS.sub(' ',text)
    hits = []
    for m in re.finditer(r'(?:簇|cluster)\s*#?\s*(\d+)(?:\s*(?:和|与|及|vs\.?|、|,|对比)\s*(\d+))?|第?\s*(\d+)\s*簇', text, re.I):
        for i, cid in enumerate(m.groups(), 1):
            if cid:
                hits.append((m.start(i), m.end(i), 'c'+cid))
    for group in groups:
        if group['kind'] in ('cluster','derived'):
            continue
        name = group['name']
        base = re.sub(r'cells?$','', norm(name)).rstrip('s')
        names = [name] + ALIASES.get(base, [])
        for alias in names:
            # e.g. T 细胞, B-细胞, CD4+ T 细胞. Keep the matched offsets in the original text.
            parts = re.split(r'[\s-]+|(?<=[a-zA-Z0-9+])(?=[\u3400-\u9fff])|(?<=\+)(?=[tT])', alias)
            expr = r'[\s-]*'.join(map(re.escape,parts))
            if alias.isascii():
                expr = r'(?<![a-z0-9])' + expr.removesuffix('s') + r's?(?![a-z0-9])'
            for match in re.finditer(expr, text, re.I):
                if base in ('t','b') and re.search(r'(?:cd\d+\+?|memory|naive|记忆|初始)\s*$',text[:match.start()],re.I):
                    continue
                hits.append((*match.span(), group['id']))
    chosen, end = [], -1
    for start, stop, gid in sorted(set(hits), key=lambda v:(v[0], -v[1])):
        if start < end:
            continue
        if sum(1 for a,b,c in set(hits) if a==start and b==stop)>1:
            return []
        if gid not in chosen:
            chosen.append(gid)
        end = stop
    known = {g['id'] for g in groups}
    return chosen if len(chosen)<=limit and all(g in known for g in chosen) else []


# A named root is a constraint on group A, not a second cell population.
_ROOT_CLUSTER = r'(?:原始\s*)?(?:Leiden\s*)?(?:(?:(?<![亚子])簇|(?<![a-z])cluster)\s*#?\s*(\d+)|第?\s*(\d+)\s*簇)'
_DPT_ROOT = re.compile(
    r'(?:(?:以|将|把|从)?\s*'+_ROOT_CLUSTER+r'\s*(?:(?:作|设|选)?为(?:起点|起始簇|根(?:细胞|簇)?)|出发|开始))'
    r'|(?:(?:起点|根(?:细胞|簇)?|起始簇|root)\s*(?:设为|选为|来自|选择|使用|改为|为|在|是|用|[:=])?\s*'+_ROOT_CLUSTER+r')'
    r'|(?:dpt_root|起点簇|根簇)\s*(?:设为|改为|为|[:=])?\s*(\d+)',re.I)


def extract_params(text):
    updates, warnings = {}, []
    roots = {int(v) for match in _DPT_ROOT.finditer(text) for v in match.groups() if v}
    if len(roots)==1 and max(roots)<=FIELDS['dpt_root'][3]:
        updates['dpt_root'] = roots.pop()
    elif roots:
        warnings.append('起点簇编号无效或存在多个起点，请手动指定。')
    elif re.search('自动(?:选择)?(?:根|起点)|(?:起点|根细胞)(?:改为|设为)?自动',text):
        updates['dpt_root'] = -1
    for key, pattern in PATTERNS.items():
        match = re.search(r'(?:'+pattern+r')[\s|为设置阈值限制改成调到用取小大于不超过:=<>≥≤]*(-?(?:\d+(?:\.\d*)?|\.\d+)(?:e[+-]?\d+)?)\s*(%?)', text, re.I)
        if key == 'lr_perms' and not match:
            match = re.search(r'(?<![\d.])(-?\d+(?:\.\d+)?)\s*(%?)\s*次\s*(?:随机)?(?:置换|重排)', text)
        if match:
            value = float(match[1]) / (100 if match[2] else 1)
            label, _, low, high, _, _ = FIELDS[key]
            if not low <= value <= high or key in ('seed','n_neighbors','lr_min_cells','lr_top','lr_perms') and not value.is_integer():
                warnings.append(f'{label}超出可用范围，未应用，请手动更正。')
            else:
                updates[key] = int(value) if value.is_integer() else value
    if re.search('自互作|自分泌|自环|群内互作',text):
        updates['lr_self']=int(not re.search('不含|不包括|不要|不做|关闭|排除|去掉|不包含',text))
    if re.search(r'cellchat',text,re.I):
        updates['lr_engine']=3
    elif re.search(r'liana|cellphonedb',text,re.I):
        updates['lr_engine']=2
    elif re.search(r'置换|显著性|permutation|nboot',text,re.I) and not re.search('不做|不要|关闭|不需要',text):
        updates['lr_engine']=1
    return updates, warnings


def intent(text):
    selected = [k for k,v in INTENTS.items() if re.search(v, text, re.I)]
    if 'subcluster' in selected and subset_query(text):
        # “T 细胞重聚类的亚簇 0 和 1” describes existing material. Only
        # schedule a producer when the user explicitly asks for a new step.
        producer=re.search(r'先.*聚类|聚类.*(?:之后|然后|再(?:比较|对|分析|做|进行)|后[，, ]*比较)',text)
        if not producer and re.search(r'(?:重|再|重新)聚类.*(?:亚簇|子簇|亚群|子群|subclusters?)',text,re.I):
            selected.remove('subcluster')
    if 'ora' in selected and 'de' not in selected:
        selected.insert(0,'de')
    return selected


def model_tools(question, run, data, cards):
    key = data.api_key.get_secret_value().strip()
    text = _semantic_input(_SUB_VERSION.sub('指定版本',question), run, key)
    if not text:
        raise review.ReviewError('提问只在本地解析。')
    instruction = ('将用户明确要求的探索分析分解为工具列表。只返回 JSON {"tools":["de","ora"]} 这样的对象。'
                   '不确定或无关时返回空数组。不要执行命令。功能富集需要差异表达。'
                   '仅支持以下工具 '+json.dumps(TOOLS, ensure_ascii=False))
    refs = [{k:c[k] for k in ('title','summary','scope','limitations','parameters')} for c in cards if c['kind']=='curated']
    result = review._send(data.base_url, data.model, key, [
        {'role':'system','content':instruction},
        {'role':'user','content':json.dumps({'question':text,'methods':refs},ensure_ascii=False)}])
    tools = result.get('tools') if isinstance(result,dict) else None
    if not isinstance(tools,list) or len(tools)>5 or not all(isinstance(k,str) and k in TOOLS for k in tools):
        raise review.ReviewError('未通过工具清单校验。')
    return tools


# RNA clusters use c<id>. A derived label is meaningful only inside a single
# completed reclustering job bound to the current annotation revision.
_SUB_WORD=r'(?:亚簇|子簇|亚群|子群|sub[ _-]?clusters?)'
_SUB_TAG=r'(?:编号(?:为|是)?|第|[#:=])?\s*\d+(?![\d.])'
_JOIN=r'(?:和|与|及|vs\.?|versus|and|、|,|对比|比较|以及|跟|&|/)'
_SUB_IDS=re.compile(_SUB_WORD+r'\s*'+_SUB_TAG+r'(?:\s*'+_JOIN+r'\s*(?:'+_SUB_WORD+r'\s*)?'+_SUB_TAG+r')*',re.I)
_SUB_REFERENCE=re.compile(r'(?<!分)(?:亚簇|子簇|子群)|亚群(?!重聚类|重新聚类|分析|划分|聚类)|sub[ _-]?clusters?\s*(?:#?\s*\d+|of|from)',re.I)
_SUB_VERSION=re.compile(r'(?:版本|批次编号|任务编号|job)\s*[:#]?\s*([a-f0-9]{5,20})(?![a-z0-9])',re.I)
_LATEST=re.compile(r'最新|最近一次|上一次|latest',re.I)
_BARE_IDS=re.compile(r'^(?:就|请|用|使用|选|选择|对|换成|改为|比较|改成|换为|\s)*[#]?\s*(\d+)\s*'+_JOIN+r'\s*[#]?\s*(\d+)(?![\d.])',re.I)
_SUB_EDIT=re.compile(r'这两|它们|刚才|继续|再做|改成|改为|换成|反过来|沿用|对调|上面|这两个|这[一两]?个亚簇')


def subset_query(text):
    """Distinguish a request for existing subsets from a request to generate them."""
    return bool(_SUB_IDS.search(text) or _SUB_REFERENCE.search(re.sub(
        r'分亚群|亚簇重聚类|重聚类分亚簇|亚群重聚类|亚群分析','',text)))


def _normalise_selection(text):
    text=unicodedata.normalize('NFKC',text)
    # In “0 号亚簇” the number is explicit. Do not treat “两个亚簇” as ID 2.
    text=re.sub(r'(?<![\d.])(\d+)\s*号\s*'+_SUB_WORD,r'亚簇\1',text,flags=re.I)
    return re.sub(r'(?<![\d.])(\d+)\s*'+_JOIN+r'\s*(\d+)\s*'+_SUB_WORD,r'亚簇\1 和 \2',text,flags=re.I)


def _version(text):
    hit=_SUB_VERSION.search(text)
    return hit[1].lower() if hit else ''


def _subset_sources(cat):
    sources={}
    for g in cat['groups']:
        if g['kind']=='derived':
            sources.setdefault(g.get('subset_job') or '',[]).append(g)
    return sources


def _parent_name(rows):
    names=rows[0].get('parent_names')
    return ' / '.join(names) if names else rows[0]['name'].rsplit(' · 亚簇',1)[0]


def _subset_context(text,prior,catalog):
    """Only use the user's own wording. Never infer an ID from a model answer."""
    if not prior or not subset_query(prior):
        return text,False
    bare=_BARE_IDS.match(text)
    reference=subset_query(text)
    if not (bare or reference or _SUB_EDIT.search(text) or _version(text) or _LATEST.search(text) or extract_params(text)[0]):
        return text,False
    if resolve_groups(_SUB_IDS.sub(' ',_DPT_ROOT.sub(' ',text)),catalog['groups']):
        return text,False
    if re.search(r'(?:细胞|cells?)',text,re.I) and not re.search(r'这两|这[一两]?个',text):
        return text,False
    if bare:
        text='亚簇'+bare[1]+' 和 '+bare[2]+text[bare.end():]
    if _SUB_IDS.search(text):
        prior=_SUB_IDS.sub(' ',prior)
    if _version(text) or _LATEST.search(text):
        prior=_LATEST.sub(' ',_SUB_VERSION.sub(' ',prior))
    return prior+'，'+text,True


def _recent_subset(turns,catalog):
    """Reconstruct consecutive selection clarifications, never arbitrary old history."""
    prior=''
    for turn in turns:
        merged,follow=_subset_context(turn,prior,catalog)
        if not follow:
            prior=turn
            continue
        # Keep the latest explicit threshold and direction on a third turn.
        if re.search('反过来|对调',turn):
            tags=[n for m in _SUB_IDS.finditer(prior) for n in re.findall(r'\d+',m[0])]
            if len(tags)==2 and not _SUB_IDS.search(turn):
                merged=_SUB_IDS.sub(' ',merged)+' 亚簇'+tags[1]+'和'+tags[0]
        params,_=extract_params(turn)
        prefix=' '.join(k+'='+str(v) for k,v in params.items() if k in ('fdr','log2fc','min_pct'))
        prior=(prefix+' '+merged).strip()
    return prior


def select_subsets(text,cat,plan,*,parent_ids=None,job_id=None,network=False):
    """Resolve a single parent/job first, before looking up the requested tags."""
    options=cat['groups']
    lookup={g['id']:g for g in options}
    plan.update(subset_mode=True,groups=[])
    warnings=plan['warnings']
    if 'dpt' in plan['tools'] and re.search(
            _SUB_WORD+r'\s*#?\s*\d+\s*(?:作为|为|是|设为)?(?:根|起点|起始簇|出发|开始)|'
            r'(?:根细胞|起点|起始簇|root)\s*(?:为|是|设为|来自|[:=])?\s*'+_SUB_WORD,text,re.I):
        warnings.append('亚簇编号不能直接作为原始簇起点。请将目标亚簇选为 A 群，用代表细胞或群内的原始簇指定起点。')
        return
    clean=_DPT_ROOT.sub(' ',text) if 'dpt' in plan['tools'] else text
    matches=list(_SUB_IDS.finditer(clean))
    tags=[str(int(v)) for m in matches for v in re.findall(r'\d+',m[0])]
    source_text=_SUB_IDS.sub(' ',clean)
    if network and matches and len(tags)==1:
        source_text=clean[:matches[0].start()]
    parents=resolve_groups(source_text,options,250)
    if not parents and re.search(r'细胞|(?<![a-z])cells?\b|原始簇|(?<!亚)(?<!子)簇\s*\d+',source_text,re.I):
        warnings.append('未能唯一匹配母群，请核对细胞类型或原始簇名称。')
        return
    if len(parents)>1 and len(matches)>1:
        warnings.append('检测到多个母群，请从同一次重聚类中选择亚簇。跨母群通讯请手动核对网络选群。')
        return
    if not parents and parent_ids:
        parents=list(parent_ids)
    if parents:
        plan['parent_name']=' / '.join(lookup[k]['name'] for k in parents)
    sources=_subset_sources(cat)
    if parents:
        sources={k:rows for k,rows in sources.items()
                 if (set(rows[0]['parent_ids'])==set(parents) if rows[0].get('parent_ids')
                     else _parent_name(rows)==plan['parent_name'])}
    if not sources:
        plan['needs_subcluster']=True
        warnings.append('当前母群还没有可用的重聚类结果，请先完成重聚类。')
        return
    prefixes={v.lower() for v in _SUB_VERSION.findall(clean)}
    if not prefixes and re.search(r'版本\s*[:#]?\s*[a-f0-9]',clean,re.I):
        warnings.append('请按清单选择版本，或提供重聚类编号的前 8 位。')
        return
    if job_id:
        sources={k:v for k,v in sources.items() if k==job_id}
    if prefixes:
        sources={k:v for k,v in sources.items() if len(prefixes)==1 and k.startswith(_version(clean))}
    elif _LATEST.search(clean) and len({_parent_name(v) for v in sources.values()})==1:
        latest=max(v[0].get('created_at','') for v in sources.values())
        sources={k:v for k,v in sources.items() if v[0].get('created_at','')==latest}
    if not sources:
        warnings.append('没有匹配指定版本的重聚类结果，请核对当前注释和版本。')
        return
    if len(sources)>1:
        choices='、'.join(f'{_parent_name(v)} · 版本 {k[:8]}' for k,v in list(sources.items())[:5])
        warnings.append('有多个重聚类来源，请指定母群和版本。可选 '+choices+'。')
        return
    job,rows=next(iter(sources.items()))
    plan.update(subset_job=job,parent_name=_parent_name(rows))
    by_tag={str(g['subcluster']):g['id'] for g in rows}
    if not tags:
        return
    if len(tags)>2 or len(set(tags))!=len(tags):
        warnings.append('请指定一个亚簇或两个不同的亚簇。')
        return
    if len(by_tag)!=len(rows) or not all(v in by_tag for v in tags):
        warnings.append('该重聚类版本中找不到唯一对应的亚簇编号，请核对清单。')
        return
    plan['groups']=[by_tag[v] for v in tags]


def _subset_reply(cat,plan):
    sources=_subset_sources(cat)
    rows=sources.get(plan.get('subset_job'),[])
    if not rows:
        return plan['warnings'][0] if plan['warnings'] else '请先选择重聚类来源。'
    header=f"{plan['parent_name']} · 版本 {plan['subset_job'][:8]} · {len(rows)} 个亚簇"
    if plan['groups']:
        if plan['tools']:
            return header
        selected=[]
        for r in rows:
            if r['id'] not in plan['groups']:
                continue
            summary=f"亚簇 {r['subcluster']} · {r['n_cells']:,} 个细胞"
            if r.get('n_samples'):
                summary+=f" · {r['n_samples']} 个样本"
            marker=r.get('detection_markers') or r.get('markers')
            if marker:
                summary+=' · 检出率差靠前的基因 '+str(marker)[:160]
            selected.append(summary)
        return '\n'.join([header,*selected,'以上是重聚类结果。确认细胞亚型还需复核标志基因和样本组成。'])
    ordered=sorted(rows,key=lambda g:int(g['subcluster']))
    counts='、'.join(f"亚簇 {r['subcluster']}（{r['n_cells']:,} 个细胞）" for r in ordered[:12])
    if len(ordered)>12:
        counts+=' 等，完整列表可在亚簇面板查看'
    return header+'\n'+counts+'。'


def plan_network(text,cat,plan,*,parent_ids=None,job_id=None):
    options=cat['groups']
    sub=_SUB_IDS.search(text)
    without=_SUB_IDS.sub(' ',text)
    ids=resolve_groups(without,options,250)
    focus=bool(re.search('其他|其余|剩余|其它|所有.*(?:之间|之间的)|焦点|对外|其余|对全体|vs all',text,re.I))
    every=bool(re.search('全部|全体|所有|全局|全图|全样本|全群|完整网络|全网络|全细胞|所有簇|all cells',text,re.I))
    lookup={g['id']:g for g in options}
    level='cluster' if re.search(r'(?:所有|全部|全体|按|每个)(?:的)?(?:leiden\s*)?簇',text,re.I) else 'type'
    if re.search('按亚型|全部亚型|所有亚型',text):
        level='subtype'
    pool=[g for g in options if g['kind']==level]
    if not pool and level=='type':
        pool=[g for g in options if g['kind']=='cluster']
        plan['warnings'].append('当前没有已命名类型，已列出 Leiden 簇，请核查身份。')
    if sub or subset_query(text):
        select_subsets(text,cat,plan,parent_ids=parent_ids,job_id=job_id,network=True)
        plan['scope']='focus'
        if not plan['groups']:
            return
        if len(plan['groups'])==2:
            plan['scope']='multi'
            return
        rest=text[sub.end():]
        targets=resolve_groups(rest,options,250)
        if not targets and not (focus or every) and re.search(r'细胞|cells?\b|簇\s*\d+',rest,re.I):
            plan.update(groups=[])
            plan['warnings'].append('未能匹配目标群，请在互作面板中手动选择。')
            return
        ids=plan['groups']+targets
        focus=True
    if focus and len(ids)==1:
        parent=set(lookup[ids[0]]['clusters'])
        ids += [g['id'] for g in pool if parent.isdisjoint(g['clusters'])]
        plan.update(scope='focus',groups=ids)
    elif len(ids)>2 or sub or re.search('多群|自选|多组',text):
        plan.update(scope='focus' if sub else 'multi',groups=ids)
    elif every and not ids or (not ids and not re.search('两群|两个|两种|焦点|其他|其它|亚簇|亚群|和|与',text)):
        plan.update(scope='all',groups=[g['id'] for g in pool])
    elif len(ids)==1 or focus:
        plan.update(scope='focus',groups=ids)
    else:
        plan.update(scope='multi',groups=ids)


def draft(text, catalog, prior='', *, parent_ids=None, job_id=None):
    text = _normalise_selection(text)
    prior = _normalise_selection(prior)
    tools = intent(text)
    params, warnings = extract_params(text)
    subject, context = _subset_context(text,prior,catalog)
    if context:
        if not tools:
            tools=[k for k in intent(prior) if k!='subcluster']
        params={**extract_params(prior)[0],**params}
    dpt = 'dpt' in tools or (not tools and 'dpt' in intent(prior))
    plan=dict(groups=[],tools=tools,params=params,binding=catalog['binding'],warnings=warnings)
    if subset_query(subject) and (tools!=['subcluster'] or _SUB_IDS.search(subject)):
        if tools==['lr']:
            plan_network(subject,catalog,plan,parent_ids=parent_ids,job_id=job_id)
        else:
            select_subsets(subject,catalog,plan,parent_ids=parent_ids,job_id=job_id)
        groups=plan['groups']
        if context and re.search('反过来|对调',text):
            groups.reverse()
    else:
        groups = resolve_groups(_DPT_ROOT.sub(' ',text) if dpt else text, catalog['groups'])
        if prior and not groups and not subset_query(prior) and (params or _SUB_EDIT.search(text)):
            groups = resolve_groups(_DPT_ROOT.sub(' ',prior) if 'dpt' in intent(prior) else prior, catalog['groups'])
            if '反过来' in text:
                groups.reverse()
            if groups:
                warnings.append('沿用上一轮的选群，请核对方向。')
                tools = tools or intent(prior)
                params = {**extract_params(prior)[0], **params}
    if 'de' in tools and re.search('seurat.*(?:默认|阈值|参考)|(?:用|按).*seurat',text,re.I):
        params = {'min_pct':0.01,'log2fc':0.1,**params}
        warnings.append('仅借用 Seurat 两项筛选阈值，本地计算方式有差异。')
    if 'dpt' not in tools:
        params.pop('dpt_root',None)
    elif groups and params.get('dpt_root',-1)>=0:
        target = next(g for g in catalog['groups'] if g['id']==groups[0])
        if str(params['dpt_root']) not in {str(c) for c in target['clusters']}:
            warnings.append('指定的起点不在目标群 A 内，请核对原始簇编号。')
    plan.update(groups=groups,tools=tools,params=params)
    if tools==['lr'] and not plan.get('subset_mode'):
        plan_network(text if intent(text) else prior,catalog,plan)
    return plan


def methods_answer(flow,run,question,data):
    """Only public method cards enter this optional, citation-checked answer."""
    if not (re.search('依据|参考文献|查文献|论文|为什么|如何选择|怎么选|如何设|怎么设|怎么理解|含义|原理|区别|是什么|怎么看|能证明|方法库',question)
            and re.search('通讯|通信|互作|单细胞|亚簇|拟时|多组学|空间|蛋白|配体|亚群|批次|富集|伪重复|cellchat|liana|squidpy|totalvi|muon|msstats|welch|multiome|cite-seq|scenic|reactome|natmi|muscat|dpt',question,re.I)
            and not re.search('给我跑|构建|请运行|直接运行|做一次|帮我做|生成网络',question)):
        return None
    refs=search_methods(question,root=flow.root,limit=4)
    if not refs:
        return None
    cards=[dict(id=r['id'],title=r['title'],detail=' '.join(str(r[k]) for k in ('summary','scope','parameters','limitations'))) for r in refs]
    text='\n\n'.join(f"{r['title']}  ·  {r['summary']}\n{r['parameters']}\n{r['limitations']}" for r in refs[:2])
    mode='local'
    notice='本轮仅查方法依据，未启动计算。'
    key=data.api_key.get_secret_value().strip()
    if data.allow_model_plan and key and _semantic_input(question,run,key):
        prompt=('使用所给公开证据卡回答科研方法问题。只提供有出处的解释和适用限制，切勿虚构本次数据的结果。'
                '返回 JSON 对象，仅含 findings 数组与 missing 字符串数组。每个 finding 仅含 text 及 source_ids 数组。'
                '只用引用卡上出现的数值。缺项说明不能含数字。')
        try:
            answer=review._send(data.base_url,data.model,key,[{'role':'system','content':prompt},
               {'role':'user','content':json.dumps(dict(question=question,evidence=cards),ensure_ascii=False)}])
            findings,missing=review._validate(answer,cards)
            if findings:
                mode='hybrid'
                text='\n'.join(f"{item['text']} [{', '.join(item['source_ids'])}]" for item in findings)
                if missing:
                    text+='\n待核对 · '+' '.join(missing)
        except (ValueError,OSError):
            notice='模型不可用或引用未通过校验，已返回本地依据。'
    return dict(reply=text,mode=mode,notice=notice,method_cards=refs,
                steps=[dict(title='检索方法资料',detail='、'.join(r['title'] for r in refs))],
                actions=[dict(id='open-library',label='在方法库中查看',query=question)])


def _quick_subset(text,plan,selected):
    """Only expose the one-click action for a fully specified local comparison."""
    if (not plan.get('subset_job') or plan.get('scope') or plan.get('job')
            or plan['tools'] not in (['de'],['de','ora']) or len(selected)!=2
            or len({g['subcluster'] for g in selected})!=2
            or any(g['kind']!='derived' or g['subset_job']!=plan['subset_job'] or g['n_cells']<3
                   for g in selected)
            or any(not s.startswith('模型') for s in plan['warnings'])):
        return False
    if (not re.search(r'差异|富集|功能分析|功能比较|通路|differential expression|enrichment|\bdeg?s?\b|\bora\b',text,re.I)
            or re.search(r'结果|进度|记录|查看|查阅|看看|解释|是什么|原理|依据|方法|如何|怎么|是否|需不需要|能否|可以吗|能不能|为什么|能证明|[?？]|'
                         r'不要|不用|不分析|不做|不是|不进行|暂不|取消|排除|仅看|只看|不需要|跳过|别做|禁止|否定|除外|'
                         r'GSEA|GSVA|KEGG|GO(?:\b|富集|分析|通路)|DESeq|edgeR|MAST|pseudobulk|伪批量|自定义|'
                         r'(?<![a-z])p\s*(?:[值<>=]|value)|(?<![a-z])fc\s*[<>=]',text,re.I)):
        return False
    if set(plan['params'])-{'log2fc','min_pct','fdr'}:
        return False
    for key in ('log2fc','min_pct','fdr'):
        mentions=re.findall(PATTERNS[key],text,re.I)
        if len(mentions)>1 or mentions and key not in plan['params']:
            return False
    return True


def chat_plan(flow, run, question, data, jobs):
    local = re.search(r'(?:本地|本机|已导入)(?:的)?(?:论文|文献|资料库|笔记|PDF)',question,re.I)
    if local:
        query = re.sub(r'^(?:中|里)?(?:的|关于)?[ ：:，,]*','',question[local.end():].strip()) or re.sub(
            r'(?:请|帮我|检索|搜索|查找|查询|查阅|查看|查|在|从|的)+$', '', question[:local.start()].strip())
        hits = [c for c in search_methods(query,root=flow.root,include_notes=True,limit=8) if c['kind']=='note']
        locators = '、'.join(c['locator'] for c in hits[:3])
        message = (f'本地检索返回 {len(hits)} 个候选片段。{locators}。请打开原文核对参数和适用范围。'
                   if hits else '本地检索未找到匹配的片段。可导入含文本层的 PDF，或换用英文方法名。')
        return dict(reply=message,mode='local',notice='本次检索仅在本机完成。',steps=[],
                    actions=[dict(id='open-library',label='打开论文片段',query=query,local=True)])
    answer=methods_answer(flow,run,question,data)
    if answer:
        return answer
    if re.search('空间转录|空间邻|squidpy|蛋白质?组|差异蛋白|msstats|多组学|scvi|totalvi|muon|wnn|rna.*atac|cite-seq',question,re.I):
        return dict(reply='请导入配对矩阵、空间坐标或蛋白定量表。本机先核对文件结构，再显示可用的分析方法、参数和输出。',mode='local',steps=[],actions=[dict(id='open-omics',label='打开多组学分析')])
    if re.search('互作|通讯|通信|配体',question) and re.search('跨样本|多样本|多供体|组间|比较.*条件|跨任务|对照组',question):
        return dict(reply='按供体比较已命名细胞群的共同方向。先为各独立样本生成互作网络，再核对分组、供体和相同阈值。',mode='local',steps=[],actions=[dict(id='open-tools',label='选择独立样本',plan={'cohort':True})])
    turns=[_normalise_selection(x.text) for x in data.history if x.role=='user'][-4:]
    previous=turns[-1] if turns else ''
    question=_normalise_selection(question)
    explicit = intent(question)
    subset=subset_query(question)
    subset_follow=any(map(subset_query,turns)) and (_BARE_IDS.match(question) or _SUB_EDIT.search(question)
                          or _version(question) or _LATEST.search(question) or extract_params(question)[0])
    follow = intent(previous) and (extract_params(question)[0] or re.search('这两|它们|刚才|继续|再做|改成|改为|换成|反过来|沿用', question))
    related = re.search(r'细胞群|两群|两个细胞|两种细胞|细胞类型|选群|功能工具|下游分析|细胞.*细胞|簇\s*\d+.*簇',question)
    if not (explicit or subset or subset_follow or follow or related and re.search('优化|对比|比较|分析|探索|功能|工具|区别|不同|差别|关系',question)):
        return
    if not flow.annotation_source(run['id']):
        return
    cat = catalogue(flow, run)
    if ('lr' in explicit or subset or subset_follow or follow) and hasattr(jobs,'extend'):
        jobs.extend(run['id'],cat)
    if (subset or subset_follow) and len(turns)>1:
        previous=_recent_subset(turns,cat)
        if not (subset_query(previous) or subset or explicit or follow or related):
            return None
    plan = draft(question, cat, previous)
    if plan.get('subset_mode') and not plan['tools']:
        label='查看亚簇与工具'
        message=_subset_reply(cat,plan)
        if plan.get('needs_subcluster'):
            label='准备重聚类'
            plan=dict(tools=['subcluster'],groups=resolve_groups(question,cat['groups']),
                      params={},binding=cat['binding'],warnings=[])
        return dict(reply=message,mode='local',actions=[dict(id='open-tools',label=label,plan=plan)])
    cards = search_methods(question, plan['tools'] or ['de','ora'], root=flow.root, limit=4)
    notices = plan['warnings']
    used = False
    if data.allow_model_plan and data.api_key.get_secret_value().strip():
        try:
            suggested = model_tools(question, run, data, cards)
            if suggested:
                used = True
                if not explicit and not plan['tools']:
                    plan['tools'] = list(dict.fromkeys(suggested))
                elif not plan.get('subset_job') and set(suggested)-set(plan['tools']):
                    notices.append('模型还建议考虑'+ '、'.join(TOOLS[t] for t in suggested if t not in plan['tools'])+'，可手动勾选。')
        except (review.ReviewError, OSError, ValueError):
            notices.append('模型未返回可核验的方案，已切换到本地规划。')
    if not plan['tools']:
        plan['tools'] = ['de','ora']
        notices.append('目标尚不明确，先展示差异与富集方案，可改选其他工具。')
    if 'ora' in plan['tools'] and 'de' not in plan['tools']:
        plan['tools'].insert(0,'de')
    cards = search_methods(question, plan['tools'], root=flow.root, limit=6)
    if plan['tools']==['lr'] and 'scope' not in plan:
        plan_network(question,cat,plan)
    if re.search('不要|不用|排除|除了|仅限|剔除|去掉|不做',re.sub(r'(不要|不做|排除|去掉)(自互作|自分泌|自环|群内互作)','',question)):
        plan['groups'] = []
        if plan.get('scope'):
            plan['scope']='multi'
        notices.append('请求包含限制条件，请手动核对保留的群和工具。')
    lookup = {g['id']:g for g in cat['groups']}
    chosen = [lookup[k] for k in plan['groups']]
    scope = ' → '.join(f"{g['name']}（{g['n_cells']:,} 个细胞，{g['source']}）" for g in chosen)
    if plan.get('scope') and chosen:
        scope={'all':'全体网络','multi':'多群网络','focus':'焦点网络'}[plan['scope']]+' · '+str(len(chosen))+' 群 · '+ '、'.join(g['name'] for g in chosen[:6])+(' 等' if len(chosen)>6 else '')
        if not any(g['kind']=='cluster' for g in chosen):
            notices.append('按类型计算时不包含未定类型。可切换到全部 Leiden 簇。')
    if not chosen or len(chosen)<2 and set(plan['tools'])-{'subcluster','dpt'}:
        if plan.get('subset_mode'):
            notices.append('请选择同一次重聚类中相应的亚簇编号。')
        else:
            notices.append('选群信息不完整，请从本任务已有的类型、亚型或簇中补选。')
    if any(g['source']=='候选待核' or '候选待核' in g.get('parent_sources',[]) for g in chosen):
        notices.append('候选标签尚未人工确认，可先去精细注释核查。')
    if 'dpt' in plan['tools']:
        notices.append('可在一个细胞群内计算拟时序。需结合生物学证据核对起点和谱系连续性。')
    if re.search(r'monocle|gsea|gsva|kegg',question,re.I):
        notices.append('未调用请求中指定的外部算法。下方仅列出当前本机可选方法。')
    procedure = ' → '.join(TOOLS[k] for k in plan['tools'])
    if plan.get('scope'):
        procedure='多群配体受体筛查 → 有向网络与热图'
        engine=plan['params'].get('lr_engine',0)
        if engine:
            procedure+=' → '+['','本机分层置换','LIANA+ · CellPhoneDB','CellChat · triMean'][engine]
            for key in ('lr_perms','seed','fdr'):
                plan['params'].setdefault(key,FIELDS[key][1])
    params = '，'.join(f"{v[0]} {plan['params'].get(k,v[1])}" for k,v in FIELDS.items() if set(v[-1])&set(plan['tools']+(['atlas'] if plan.get('scope') else [])) and k not in ('lr_self','dpt_root'))
    if 'dpt' in plan['tools']:
        root=plan['params'].get('dpt_root',-1)
        params+='，起点取自'+('目标群 A 的代表细胞' if root<0 else f'原始 Leiden 簇 {root} 的代表细胞')
    if plan.get('scope') and plan['params'].get('lr_engine'):
        params+='，'+ '，'.join(f"{FIELDS[k][0]} {plan['params'][k]}" for k in ('lr_perms','seed','fdr'))
    text = f"建议执行 {procedure}。\n{scope or '待指定细胞群'}\n{params}。\n请核对范围和阈值，确认后才会在本机计算。"
    if plan.get('subset_mode'):
        text=_subset_reply(cat,plan)+'\n'+text
        if not chosen and plan.get('subset_job') and 'de' in plan['tools']:
            text+='\n请回复两个不同的亚簇编号，或在面板中指定 A、B。'
    if re.search('结果|跑完|完成了吗|进度',question) and (chosen or not plan.get('subset_mode')):
        recent = [j for j in jobs.list(run['id']) if j['binding']==cat['binding']
                  and (not chosen or [g['id'] for g in j['groups']]==plan['groups'] or
                       (plan.get('scope') in ('all','multi') and j.get('scope')==plan.get('scope')
                        and set(g['id'] for g in j['groups'])==set(plan['groups'])))
                  and (not plan['params'].get('lr_engine') or
                       j.get('params',{}).get('lr_engine') == plan['params']['lr_engine'])
                  and set(explicit).issubset(j['tools'])]
        if recent:
            report = jobs.get(run['id'], recent[0]['id'])
            labels = ' 与 '.join(g['name'] for g in report['groups'])
            text = f"最近一次分析为 {labels}。"+report['detail']+'\n'+'\n'.join(r['summary'] for r in report.get('results',[]))
            text+=''.join('\n'+r['statistics']['summary'] for r in report.get('results',[]) if r.get('statistics'))
            plan['job'] = report['id']
    if plan.get('subset_mode'):
        request=question if explicit else previous+' '+question
        if _quick_subset(request,plan,chosen):
            plan['quick_submit']=True
    actions=[dict(id='open-tools',label='查看分析记录' if plan.get('job') else '核对选群与阈值',plan=plan)]
    if plan.get('needs_subcluster'):
        parents=resolve_groups(question,cat['groups'])
        if parents:
            actions.append(dict(id='open-tools',label='准备母群重聚类',
                           plan=dict(tools=['subcluster'],groups=parents,binding=cat['binding'],params={},warnings=[])))
    return {'reply':text,'mode':'hybrid' if used else 'local','notice':' '.join(notices),'method_cards':cards[:4],
            'steps':[{'title':'核对数据范围','detail':scope or '等待选择'},
                     {'title':'匹配方法资料','detail':'、'.join(c['title'] for c in cards)},
                     {'title':'模型规划并本地校验' if used else '本地工具规划','detail':procedure}],
            'actions':actions}
