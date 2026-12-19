"""Offline methods retrieval. Local notes are never added to model context by default."""
import hashlib
import json
import math
import os
import re
import unicodedata
from collections import Counter
from functools import lru_cache
from .paper_index import bibliography, citation, read_notes
from .paper_semantics import TopicIndex
from pathlib import Path
from urllib.parse import urlsplit

_CARDS = Path(__file__).resolve().parents[1] / 'config' / 'methods' / 'cards.json'
_RELEASE = '2026.12.14'
_PART = 460
_TOKENS = re.compile(r'[a-z][a-z0-9_.-]*\+?|[\u3400-\u9fff]+')
_GENERIC = {'细胞', '分析', '进行', '一下', '结果', '样本', '数据', '参数', '如何', '可以', '需要', '方法',
            '基因', '一个', '步骤', '外部', '两个', '是否', '使用', '报告', 'the', 'and', 'how', 'for', 'or', 'of'}
_PRIORITY = {'lr.atlas': 3, 'lr.filter': 2, 'lr.validation': 1}
_LEGACY = {
    'qc.pbmc': ('protocol','Scanpy 教程 · latest','Filtering and regression'),
    'qc.outlier': ('protocol','在线指南','Quality control'),
    'qc.tumor': ('paper','2025','PMC11983838'),
    'batch.balance': ('paper','2022','PMID 34949812'),
    'graph.neighbors': ('documentation','Scanpy · stable','pp.neighbors · n_neighbors'),
    'graph.leiden': ('documentation','Scanpy · stable','tl.leiden · resolution'),
    'subcluster.lineage': ('protocol','在线指南','Clustering'),
    'annotation.manual': ('paper','2021','PMID 34031612'),
    'de.filter': ('documentation','Seurat 在线参考','FindMarkers · min.pct, logfc.threshold'),
    'de.test': ('documentation','SciPy 在线参考','mannwhitneyu · method'),
    'de.donor': ('paper','2021','PMID 34584091'),
    'stats.bh': ('documentation','SciPy 在线参考','false_discovery_control · bh'),
    'ora.background': ('protocol','GO 在线指南','Enrichment analysis · reference list'),
    'ora.size': ('documentation','Bioconductor · release','enricher · minGSSize, maxGSSize'),
    'dpt.root': ('documentation','Scanpy · stable','tl.dpt · iroot'),
    'dpt.selection': ('protocol','在线指南','Pseudotemporal ordering'),
    'lr.filter': ('documentation','CellPhoneDB · stable','Results documentation · threshold'),
    'lr.validation': ('paper','2022','PMID 35680885'),
    'grn.scenic': ('paper','2017','PMID 28991892'),
}


def _identify(source):
    parsed = urlsplit(source)
    if parsed.scheme != 'https' or not parsed.hostname or parsed.username:
        raise ValueError('方法卡缺少公开、可核验的 HTTPS 来源。')
    if parsed.hostname == 'pubmed.ncbi.nlm.nih.gov':
        return 'PMID:' + parsed.path.strip('/')
    if parsed.hostname == 'www.nature.com' and parsed.path.startswith('/articles/'):
        return 'doi:10.1038/' + parsed.path.split('/')[-1]
    if parsed.hostname == 'github.com':
        path = parsed.path.strip('/').split('/')
        if len(path) >= 4 and path[2] == 'blob':
            return 'github:'+'/'.join(path[:2])+'@'+path[3]
    return source.split('#')[0]


@lru_cache(maxsize=1)
def _cards():
    rows = {}
    for filename in [_CARDS, _CARDS.with_name('extended.json')]:
        for row in json.loads(filename.read_text(encoding='utf-8-sig')):
            key = row['id']
            if key in rows:
                raise ValueError('方法卡编号重复。')
            if key in _LEGACY:
                row['evidence_type'], row['version'], row['locator'] = _LEGACY[key]
            if row.get('evidence_type') == 'paper':
                ref = citation(_identify(row['url']), curated=True)
                if ref['status'] == 'absent':
                    raise ValueError('论文卡缺少可核对的编号。')
                row['citation'] = ref
            row['parameter_origin'] = {
                'qc.pbmc':'Scanpy 的 PBMC 示例，仅适用于该示例的筛选情形。',
                'graph.neighbors':'参考 Scanpy pp.neighbors 的默认值。',
                'graph.leiden':'Scanpy 的默认值与本机初始值分别列出。',
                'lr.filter':'CellPhoneDB 的筛选示例，本机使用双侧门槛。',
                'lr.coverage':'CellChat 的实现边界与本机规则不同，请核对等号。',
                'de.filter':'Seurat FindMarkers 与本机筛选分别列出，计算流程不同。',
                'stats.bh':'文档支持多重校正方法，阈值由本机设置。',
                'dpt.root':'Scanpy 使用 iroot 指定起点。按目标群或指定簇的主成分质心选代表细胞是工作台的探索设置。',
                'lr.atlas':'数据库提供基因对，本机定义得分和预览数量。',
            }.get(key, '论文提供方法背景，使用前请结合研究设计复核。'
                    if row.get('evidence_type') == 'paper' else '操作建议，请与对应版本的文档核对。')
            rows[key] = dict(row, kind='curated', source_id=_identify(row['url']))
    return tuple(rows.values())


@lru_cache(maxsize=1)
def _metadata():
    payload = json.dumps(_cards(), ensure_ascii=False, sort_keys=True, separators=(',', ':')).encode()
    return dict(release=_RELEASE, source_count=len({r['source_id'] for r in _cards()}),
                index_sha256=hashlib.sha256(payload).hexdigest())


def _directory(root):
    custom = os.environ.get('BIOHARNESS_METHODS_DIR')
    if custom:
        return Path(custom)
    base = os.environ.get('BIOHARNESS_RAG_DIR')
    if base:
        return Path(base) / 'methods'
    return Path(root) / 'knowledge' / 'methods' if root is not None else None


def _chunks(text):
    """Keep paragraphs together where possible, split long ones at punctuation."""
    for paragraph in re.split(r'\n\s*\n|(?m:^#{1,5} )', text):
        line = ' '.join(paragraph.split())
        while len(line) > _PART:
            end = max(line.rfind(c, _PART // 2, _PART) for c in '。！？. !?') + 1 or _PART
            yield line[:end].strip()
            line = line[end:].strip()
        if line:
            yield line


def library_info(root=None, *, include_notes=True):
    notes, issues = read_notes(_directory(root), _chunks) if include_notes else ([], {})
    return dict(directory=str(_directory(root) or ''), curated_count=len(_cards()),
                notes_count=len(notes), skipped=sum(issues.values()), issues=issues,
                paper_count=len(bibliography()[0]), **_metadata())


def _normalize(text):
    return unicodedata.normalize('NFKC', text).lower().translate(_DASHES)


_DASHES = str.maketrans({ch:'-' for ch in '‐‑‒–—−'})
_ALIASES = {
    'lr.filter': ('cell cell communication','cell interactions','cell cell interaction','配体和受体','配受体','配受体对','检测率','双侧检出'),
    'lr.atlas': ('全局网络','所有群','所有类型','多个群','整个网络','全群互作','全细胞互作','多群互作','全局互作','all pairs','all to all','network score','autocrine'),
    'lr.subtype': ('焦点','亚群通信','亚型通讯','子簇通讯','target group','subtype interactions','subcluster communication','cellchat'),
    'lr.validation': ('蛋白验证','通讯验证','interaction validation','evidence limits'),
    'de.donor': ('生物重复','供体重复','生物学重复数','pseudo bulk','biological replicates','donors'),
    'de.test': ('mann whitney u','wilcoxon rank sum'),
    'de.nested': ('伪重复','伪重复偏差','重复采样','pseudo replication'),
    'de.filter': ('fold change','differential expression','log2 fold change','差异倍数','差异分析','FindMarkers'),
    'ora.background': ('功能富集','富集背景','over representation analysis','gene set enrichment background'),
    'stats.bh': ('benjamini hochberg','false discovery rate','adjusted p','多重校正'),
    'batch.balance': ('批次校正','消除批次','batch correction','batch effects','dataset integration'),
    'qc.outlier': ('质量控制','quality control','outliers','mitochondrial','doublets'),
    'annotation.manual': ('manual annotation','marker genes','cell type annotation','cell marker','cellmarker3'),
    'multiome.input': ('scmultiome','多组学整合','细胞名','多组学配对','paired multiome','paired rna atac',
                       'paired rna+atac','scrna+scatac','scrna scatac','rna+atac','multiome'),
    'multiome.transfer': ('不匹配','不配对的','不同细胞测序','标签迁移','投射标签','label mapping','unpaired rna atac','unpaired rna+atac'),
    'multiome.bridge': ('部分匹配','配对和未配对','部分缺失','partially matched','partially paired rna atac'),
    'spatial.input': ('空间组学','组织切片','空间数据','组织坐标','tissue positions','spatial transcriptome'),
    'spatial.deconvolution': ('解混','去卷积','细胞去卷积','空间细胞组成','cell type decomposition'),
    'cite.input': ('抗体衍生','抗体源','rna adt','surface proteins'),
    'proteomics.ms': ('定量蛋白','质谱定量','蛋白表达矩阵','protein quantification'),
    'proteomics.missing': ('缺失填补','缺失数据','missingness','impute'),
    'dpt.root': ('diffusion pseudotime','伪时间','伪时序','根的选择'),
    'graph.leiden': ('leiden resolution','cluster resolution'),
    'graph.neighbors': ('近邻数','nearest neighbors'),
    'graph.robustness': ('重抽样','参数稳健','resampling','clustering robustness','稳定度'),
}


def _tokens(text):
    result = set()
    for token in _TOKENS.findall(_normalize(text)):
        if token.isascii():
            result.add(token.strip('.-'))
        else:
            result.update(token[i:i + 2] for i in range(len(token) - 1))
    return result - _GENERIC - {''}


def _phrase(text):
    # English punctuation variants match while keeping SCENIC and SCENIC+ distinct.
    return re.sub(r'[\s_./-]+', ' ', _normalize(text)).strip()


def _contains(query, keyword):
    if not keyword.isascii():
        return keyword in query
    return re.search(r'(?<![a-z0-9+])'+re.escape(keyword)+r'(?![a-z0-9+])',query) is not None


@lru_cache(maxsize=1)
def _index():
    rows, frequencies = {}, Counter()
    for row in _cards():
        key = row['id']
        title = _tokens(row['title'])
        body = _tokens(' '.join(row[k] for k in ('summary','parameters','source','scope','limitations','locator')))
        terms = tuple(dict.fromkeys(_phrase(x) for x in [*row['keywords'],*row['tools'],*_ALIASES.get(key,())]))
        frequencies.update(title | body)
        rows[key] = (terms, title, body)
    idf = {t:1+math.log((len(rows)+1)/(df+1)) for t,df in frequencies.items()}
    return rows,idf


def _focus(query):
    """Recognise composite questions whose individual words point to several topics."""
    for pattern, key in (
        (r'liana.*(?:置换|显著|cellphonedb)|(?:置换|显著).*liana', 'lr.liana'),
        (r'cellchat(?!.*(?:每群|细胞数|min cells|门槛))|trimean|computecommunprob', 'lr.cellchat'),
        (r'最小经验|置换下限|置换次数|经验p值|permutation p value', 'stats.permutation'),
        (r'muon', 'multiome.muon'), (r'totalvi', 'cite.totalvi'),
        (r'squidpy.*(?:近邻|knn)|spatial neighbors knn', 'spatial.knn'),
        (r'msstats|肽段长表', 'proteomics.msstats'), (r'welch', 'proteomics.welch')
    ):
        if re.search(pattern,query):
            return key
    if re.search(r'scenic\+|scenicplus|增强子|egrn|eregulon',query):
        return 'grn.enhancer'
    if re.search(r'空间|组织切片|spatial|visium|spot',query):
        if re.search(r'去卷积|解卷积|解混|细胞组成|丰度|deconvol|cell2location',query):
            return 'spatial.deconvolution'
        if re.search(r'互作|通讯|邻域富集|共定位|communication|interaction|nhood enrichment|colocalization',query):
            return 'spatial.niche'
        if re.search(r'半径|近邻|邻接|邻居|radius|neighbor|graph',query):
            return 'spatial.graph'
        if re.search(r'空间转录组|组织切片|spatial transcriptom|visium',query):
            return 'spatial.input'
    if re.search(r'互作|通讯|通信|配体|配受体|interaction|communication|网络|network|\blr\b',query):
        if re.search(r'亚群|子簇|亚簇|亚型|亚类|焦点|subcluster|subtype|subpopulation|focus',query):
            return 'lr.subtype'
        if re.search(r'每群|小群|细胞数|稀有|门槛|min cells|rare cell|minimum cells|lr min cells',query):
            return 'lr.coverage'
        if re.search(r'跨样本|多[个份]?样本|患者之?间|多[位名个]?(?:患者|病人|供体|供者)|跨供体|组间|疾病组|对照组|条件间|差异通讯|multi sample',query):
            return 'lr.replicates'
        if re.search(r'检出率|检测率|表达比例|threshold|min pct',query):
            return 'lr.filter'
        if re.search(r'全体|所有|全部|多群|全群|整个|全局|打分|评分|得分|总分|权重|自环|几何|all pairs|all cell|all to all',query):
            return 'lr.atlas'
    if re.search(r'adt|cite ?seq|抗体',query) and re.search(r'空滴|空液滴|去噪|背景|同型|ambient|noise|isotype|dsb',query):
        return 'cite.noise'
    if re.search(r'atac|多组学|multiome|标签转移',query):
        if re.search(r'部分配对|部分匹配|缺失模态|部分缺失|multivi|partially paired|missing modality',query):
            return 'multiome.bridge'
        if re.search(r'[未不非]配[对套]|标签转移|标签迁移|unpaired|transfer',query):
            return 'multiome.transfer'
        if re.search(r'wnn|加权近邻|模态权重|联合降维',query):
            return 'multiome.wnn'
    if re.search(r'蛋白|proteom|质谱',query) and re.search(r'缺失|插补|填补|missing|imput',query):
        return 'proteomics.missing'
    if re.search(r'批次|整合|batch',query) and re.search(r'过度|保留|过整合|指标|评估|质量|混合|overcorrection|mixing',query):
        return 'batch.metrics'
    if re.search(r'分辨率|聚类|分群|leiden|cluster',query) and re.search(r'敏感|灵敏|稳定|重采样|stability|robust',query):
        return 'graph.robustness'


def _score(row, query, phrase, terms, focus):
    if row['kind'] == 'note':
        matches = terms & _tokens(row['summary']+' '+row['title'])
        literal = phrase in _phrase(row['summary']+' '+row['title'])
        return (len(matches) + 24*int(literal),sorted(matches)[:5])
    fields,idf = _index()
    key = row['id']
    keywords,title,body = fields[key]
    hits = [kw for kw in keywords if _contains(phrase,kw)]
    # Avoid rewarding a long synonym list for fragments of the same phrase.
    exact = [kw for kw in hits if not any(kw != longer and kw in longer for longer in hits)]
    strong = sorted(exact,key=lambda w:(-len(w),w))[:3]
    overlap = sorted(terms & (title | body),key=lambda t:(-idf[t]*(3 if t in title else 1),t))[:8]
    lexical = sum(idf[t]*(2.0 if t in title else 0.55) for t in overlap)
    score = sum(15+min(12,len(w)*2) for w in strong) + min(lexical,23)
    if not strong and not (terms & title) and len(overlap)<2:
        score = 0
    if key == focus:
        score += 120
    elif focus and focus.split('.')[0] in row['tools']:
        score += 15
    if phrase in strong:
        score += 18
    if query == key or query == _normalize(row['source_id']):
        score += 150
    if key == focus and not strong:
        strong.append('组合意图')
    return round(score,3), list(dict.fromkeys(strong+overlap))[:5]


@lru_cache(maxsize=1)
def _basis():
    rows = []
    for card in _cards():
        words = {t: 0.5 for t in _tokens(card['summary']+' '+card['scope'])}
        words.update({t: 1.0 for t in _tokens(card['title']+' '+card.get('citation',{}).get('title',''))})
        for kw in card['keywords'] + list(_ALIASES.get(card['id'], ())):
            words.update({t: 2.0 for t in _tokens(kw)})
        rows.append((card['title'], words))
    return TopicIndex(rows)


def _paper_match(ref, query):
    if not ref or not ref.get('doi'):
        return False
    normalized = re.sub(r'\s', '', query)
    return normalized in {ref['doi'],'doi:'+ref['doi'],'https://doi.org/'+ref['doi'],ref['pmid'],
                          'pmid:'+ref['pmid'],'pmid'+ref['pmid'],ref['pmcid'].lower(),_normalize(ref['title']).replace(' ','')}


def search_methods(query, tools=(), *, root=None, limit=5, include_notes=False):
    """Rank curated evidence by method and phrase. Tool filters never run an analysis."""
    limit = min(8, max(0, int(limit)))
    if not limit:
        return []
    query = _normalize((query or '')[:512]).strip()
    terms = _tokens(query)
    phrase = _phrase(query)
    focus = _focus(phrase)
    requested = list(dict.fromkeys([tools] if isinstance(tools, str) else tools or ()))
    pool = list(_cards())
    if include_notes:
        pool.extend(read_notes(_directory(root), _chunks)[0])
    idx = _basis() if terms else None
    vector = idx.project(frozenset(terms)) if idx else None
    ranked, evidence = [], {}
    for row in pool:
        scope = any(t in row['tools'] for t in requested)
        if requested and not scope and row['kind'] != 'note':
            continue
        score, hits = _score(row, query, phrase, terms, focus) if phrase else (0,[])
        related = []
        if idx and vector[0]:
            words = _tokens(row['summary']+' '+row['title'])
            if row['kind']=='curated':
                words.update(_tokens(' '.join(row['keywords'])))
            sim, related = idx.related(vector, idx.project(frozenset(words)))
            if related:
                score = round(score + sim*(12 if row['kind']=='note' else 3), 3)
        if query and _paper_match(row.get('citation'),query):
            score += 180 if row['kind']=='curated' else 20
            hits = ['文献编号或题名']+hits
        if query and not scope and not score:
            continue
        evidence[row['id']] = dict(match_score=score, match_terms=hits, semantic_terms=related)
        if scope and row['id'].split('.')[0] in requested:
            score += 1
        if scope and not query:
            score += _PRIORITY.get(row['id'], 0)
        ranked.append((score, row))
    ranked.sort(key=lambda item: -item[0])
    best = []
    for tool in requested:
        if any(tool in row['tools'] for row in best):
            continue
        hit = next((row for _, row in ranked if tool in row['tools']), None)
        if hit:
            best.append(hit)
    if include_notes and not query and len(best) < limit:
        note = next((row for _, row in ranked if row['kind'] == 'note'), None)
        if note:
            best.append(note)
    if include_notes and query and len(best) + 1 < limit:
        first_note = next((r for s,r in ranked if r['kind']=='note' and s >= 2),None)
        if first_note:
            best.append(first_note)
    for score, row in ranked:
        if len(best) >= limit:
            break
        if not requested and query and ranked[0][0] >= 10 and score < 2:
            break
        if row not in best:
            best.append(row)
    if include_notes and query:
        position = {r['id']:i for i,(_,r) in enumerate(ranked)}
        best.sort(key=lambda row:position[row['id']])
    return [{**{k: v.copy() if isinstance(v,dict) else v for k, v in row.items() if k != 'keywords'}, 'tools': row['tools'].copy(),
             **evidence[row['id']]}
            for row in best[:limit]]
