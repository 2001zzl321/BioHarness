"""Local annotation tools for an archived RNA run."""

import re


TOOLS = {
    'coarse': '生成初步注释',
    'fine': '准备手工精细注释',
    'assess': '评估注释证据',
}
TISSUES = {'外周血': 'Peripheral blood', '胰腺': 'Pancreas', '结直肠': 'Colorectum',
           '肺': 'Lung', '肝': 'Liver', '乳腺': 'Breast', '骨髓': 'Bone marrow'}


def requested_tools(question):
    if re.search(r'不要|不用|不需要|暂不|先别|do not|don.t', question, re.I):
        return []
    matches = {
        'coarse': r'粗注释|初步注释|初注释|初始注释|初步标注|初步.{0,5}注释|(?:帮我|请|开始|进行|做).{0,9}(?:给簇注释|做注释)|coarse annotat',
        'fine': r'精细注释|精确注释|手动注释|手工注释|细化注释|逐簇复核|fine annotat|manual annotat',
        'assess': r'(?:评估|评价|检查|审查|复核).{0,8}注释|注释.{0,8}(?:质量|好坏|可靠|准确|怎么样)',
    }
    return [key for key, pattern in matches.items() if re.search(pattern, question, re.I)]


# The evidence stays bound to its original hash. Rebuild the interpretation on read so
# already saved previews and manual annotations need no index update or migration.
INTERPRETATION_VERSION = 'lineage-1'
_SAMPLE_SHARE_WARNING = .8
_SAMPLE_FIELDS = ('sample_id', 'sample', 'orig.ident', 'library_id', 'library')


def _sample_mix(cluster):
    groups = [item for item in cluster.get('composition', ()) if item.get('field') in _SAMPLE_FIELDS
              and item.get('n_cells', 0) > 0]
    if not groups:
        return None
    count = sum(item['n_cells'] for item in groups)
    top = max(item['n_cells'] for item in groups)
    return {'n_samples': len(groups), 'largest': top, 'fraction': top / count}


def _panel_check(cluster, name, threshold):
    """Count independent symbols in a candidate's measured panel, even if none pass."""
    rows = {m['gene'].upper(): m for m in cluster.get('contrasts', ())
            if m.get('cell_type') == name and m.get('polarity') == 'positive'}
    tested = [m for m in rows.values() if m.get('delta') is not None and m.get('gene_available', True)]
    passed = [m['gene'] for m in tested if m['delta'] > 0 and m['delta'] >= threshold]
    return {'cell_type': name, 'defined': len(rows), 'tested': len(tested), 'passing': passed}


def interpret_rows(rows):
    sample_names = {m.get('value') for row in rows for m in row.get('composition', ())
                    if m.get('field') in _SAMPLE_FIELDS and m.get('value') and m.get('n_cells', 0) > 0}
    for row in rows:
        row['preliminary'] = preliminary(row, multi_sample=len(sample_names) > 1)


def preliminary(cluster, *, multi_sample=False):
    review = cluster.get('local_review') or {}
    options = review.get('suggestions') or []
    panel = review.get('panel_suggestions') or []
    minimum = review.get('min_support', 2)

    def leader(items):
        if not items or len(items[0]['genes']) < minimum:
            return None
        if len(items) > 1 and len(items[0]['genes']) == len(items[1]['genes']):
            return None
        return items[0]

    exact, tissue = leader(options), leader(panel)
    best = options[0] if options else {}
    best = exact or tissue or best
    genes = best.get('genes', [])
    scope = '组织面板' if tissue and not exact else '筛选范围'
    if not review:
        status, reason = 'no_context', '已读取聚类。请选参考组织或提供 GEO 背景后检索。'
    elif exact and tissue and exact['cell_type'] != tissue['cell_type']:
        status, reason = 'conflict', f'筛选范围支持 {exact["cell_type"]}，同组织面板支持 {tissue["cell_type"]}，请对照两组证据。'
    elif exact or tissue:
        status, reason = 'candidate', f'{scope}匹配 {len(genes)} 个富集基因。'
        if exact and tissue:
            reason += '同组织面板也支持这一类型。'
    elif not panel and not options:
        status, reason = 'no_hit', '本次检索没有符合阈值的候选。'
    elif max(len(items[0]['genes']) if items else 0 for items in (options, panel)) < minimum:
        status, reason = 'weak', f'单个类型的支持基因少于 {minimum} 个。'
    else:
        status, reason = 'ambiguous', '存在并列候选，请对照候选的支持基因。'
    # A tissue panel and a ranked marker search use different gene universes.
    # Positive hits are not votes against each other. Only compare each to its
    # own measured panel and keep uncertain labels out of batch confirmation.
    threshold = review.get('min_delta', 0) / 100
    focus = ''
    trace = {'version': INTERPRETATION_VERSION, 'panels': [], 'sample': _sample_mix(cluster)}
    if options or panel:
        names = list(dict.fromkeys(c['cell_type'] for c in options[:1] + panel[:1]))
        trace['panels'] = [_panel_check(cluster, name, threshold) for name in names]
    if status == 'conflict':
        left, right = exact['cell_type'], tissue['cell_type']
        direct, cross = trace['panels']
        # Breast tumour EC tip state: https://doi.org/10.1038/s12276-025-01571-5.
        # Require supporting lineage signals on both sides, not just a label pair.
        tip = review.get('tissue') == 'Breast' and left == 'Tip cell'
        endothelial = next((o for o in options if o['cell_type'] == 'Endothelial cell'), {})
        common = set(endothelial.get('genes', ())).intersection(exact['genes'])
        if tip and right == 'Endothelial cell' and len(cross['passing']) >= minimum and len(common) >= minimum:
            status, focus = 'hierarchy', right
            reason = (f'同组织面板支持内皮大类。筛选中的 {", ".join(sorted(common))} 同时命中 Tip 和内皮。'
                      '两者可能是状态与谱系的关系，可先复核内皮大类，Tip 状态留待验证。')
        elif (len(exact['genes']) == minimum and direct['tested'] >= minimum and not direct['passing']
              and len(cross['passing']) > len(exact['genes'])):
            status, focus = 'discordant', right
            reason = (f'{left} 仅达到 {minimum} 个支持基因的下限，其同组织面板可测 {direct["tested"]} 个，'
                      f'均未达标。优先复核 {right}（面板 {len(cross["passing"])}/{cross["tested"]} 达标）。'
                      '未达标不能单独排除该谱系。')
        else:
            reason += '先核对两类谱系标记及样本组成，证据不足时保留 Unknown。'
            if tip:
                lineage = _panel_check(cluster, 'Endothelial cell', threshold)
                if lineage['defined'] and lineage['cell_type'] not in (left, right):
                    trace['panels'].append(lineage)
                    reason += f'内皮面板 {len(lineage["passing"])}/{lineage["tested"]} 个可测基因达标。' if lineage['tested'] else '内皮面板缺少可测基因。'
    elif status == 'candidate':
        tied = any(len(items) > 1 and len(items[0]['genes']) >= minimum
                   and len(items[0]['genes']) == len(items[1]['genes']) for items in (options, panel))
        if tied:
            status = 'ambiguous'
            reason = '有一路首位达到阈值但存在并列，另一组的单一候选不能排除其他类型。请逐簇复核。'
    mix = trace['sample']
    if review and mix and (multi_sample or mix['n_samples'] > 1) and mix['fraction'] >= _SAMPLE_SHARE_WARNING:
        trace['sample_warning'] = True
        reason += f'最大样本占 {mix["fraction"]:.1%}，请核对样本来源和其他样本的表达。'
        if status == 'candidate':
            status, focus = 'sample_bias', best['cell_type']
    if review.get('has_more') and status == 'candidate' and not (exact and tissue):
        status, focus = 'truncated', best['cell_type']
        reason += '检索已截断，且只有一组明确支持，请逐簇核对。'
    trace['focus'] = focus
    return {'status': status, 'reason': reason, 'trace': trace, 'cell_type': best['cell_type'] if status == 'candidate' else 'Unknown',
            'cell_subtype': best.get('cell_subtype', '') if status == 'candidate' else '',
            'scope': scope if status == 'candidate' else '',
            'genes': genes, 'local_ids': best.get('local_ids', []) if status == 'candidate' else [cluster['summary_id']],
            'reference_ids': best.get('reference_ids', []) if status == 'candidate' else [],
            'alternatives': len(options) + len(panel), 'retrieval_limited': bool(review.get('has_more'))}


def model_evidence(row):
    """Bounded projection of the exact displayed evidence. No files or sample identifiers."""
    review = row.get('local_review') or {}
    observed = dict(review['cluster_evidence'])
    panel = review.get('panel_suggestions', [])
    support = {key for candidate in panel for key in candidate['local_ids']}
    contrasts = [{'id': m['id'], 'gene': m['gene'], 'cluster_detected_fraction': m['fraction_in'],
                  'outside_detected_fraction': m['fraction_out'], 'panel_type': m['cell_type']}
                 for m in row.get('contrasts', []) if m['id'] in support]
    observed['markers'] = [*observed['markers'], *contrasts[:15]]
    options = review.get('suggestions', [])[:3] + panel[:3]
    refs = {ref['evidence_id']: ref for ref in review['records']}
    keys = list(dict.fromkeys(key for item in options for key in item['reference_ids']))
    fields = ('gene', 'cell_name', 'cell_name_class', 'evidence_id', 'pmid', 'disease', 'scope', 'lineage_status')
    records = [{k: refs[key][k] for k in fields if k in refs[key]} for key in keys[:32]]
    return {'cluster_evidence': observed, 'records': records, 'min_delta': review.get('min_delta', 0),
            'min_support': review.get('min_support', 2), 'assessment': row.get('preliminary', {}).get('reason', ''),
            'panel_checks': row.get('preliminary', {}).get('trace', {}).get('panels', []),
            'sample_mix': row.get('preliminary', {}).get('trace', {}).get('sample')}


def tissue_from_text(text, available):
    explicit = set()
    by_name = {name.casefold(): name for name in available}
    if by_name:
        names = sorted(by_name, key=len, reverse=True)
        pattern = r'(?<![a-z0-9])(?:' + '|'.join(map(re.escape, names)) + r')(?![a-z0-9])'
        for match in re.finditer(pattern, text, re.I):
            explicit.add(by_name[match.group().casefold()])
    for alias, name in TISSUES.items():
        if alias in text and name.casefold() in by_name:
            explicit.add(by_name[name.casefold()])
    return explicit


def execute(service, run, tools, question, cluster=None):
    """Retrieve once, then build a scoped result for the requested actions."""
    run_id = run['id']
    state = service.get(run_id)
    if not state['available']:
        return '本任务尚无可读取的粗聚类归档。请先完成 RNA 聚类阶段。', [], []
    choices = tissue_from_text(question, state['tissues'])
    if len(choices) > 1:
        return '提问中涉及多个参考组织。请在精细注释中为本次检索选择一个组织。', [], []
    context = dict(state['context'])
    series = set(re.findall(r'(?<![a-z0-9])GSE[1-9][0-9]{0,11}(?![a-z0-9])', question.upper(), re.I))
    if len(series) > 1:
        return '一次只能绑定一个 GEO 系列。请在复核台选择本轮参考。', [], []
    if series:
        accession = series.pop()
        samples = re.findall(r'(?<![A-Z0-9])GSM[1-9][0-9]{0,11}(?![A-Z0-9])', question.upper())
        if not samples:
            aliases = [item.get('relative_path', '').split('/')[-2] for item in run.get('files', [])
                       if '/' in item.get('relative_path', '')]
            samples = sorted({name for name in aliases if re.fullmatch(r'[A-Za-z0-9][A-Za-z0-9_.-]{2,79}', name)
                              and name.casefold() in question.casefold()})
        if context['accession'] != accession:
            context.update(accession=accession, samples=samples, tissue='', disease='')
        elif samples:
            context.update(samples=samples)
    if choices:
        tissue = choices.pop()
        if tissue != context['tissue']:
            context.update(tissue=tissue, disease='')
        if tissue == 'Breast' and re.search('乳腺癌|breast cancer', question, re.I):
            context['disease'] = 'Breast cancer'
    # Previously bound accession and GSM metadata survive the round-trip.
    profile = run.get('options', {}).get('params', {}).get('annotation_profile')
    if not context['tissue'] and not context['accession'] and profile == 'pbmc' and 'Peripheral blood' in state['tissues'] and not re.search(r'组织|参考.{1,12}(?:癌|组织)', question):
        context['tissue'] = 'Peripheral blood'
    if context != state['context'] or not state.get('tool_version') or state.get('reference_sha256') != state.get('index_sha256'):
        state = service.prepare(run_id, **context)
    context = state['context']
    all_rows = state['clusters']
    rows = [row for row in all_rows if cluster is None or row['cluster'] == str(cluster)]
    if not rows:
        return '当前归档中找不到指定的簇。可打开复核台查看簇编号。', [], []
    candidates = [row for row in rows if row['preliminary']['status'] == 'candidate']
    records = sum(len((row.get('local_review') or {}).get('records', [])) for row in rows)
    notes = [f'已核对 {len(rows)} 个簇。']
    if context.get('samples'):
        notes.append('GEO 已匹配 ' + '、'.join(context['samples']) + '。')
    if context['tissue']:
        notes.append(f'{len(candidates)} 个簇有可供复核的参考候选，覆盖 {sum(row["n_cells"] for row in candidates):,} 个细胞。其余 {len(rows)-len(candidates)} 个簇的参考候选暂列 Unknown。')
        notes.append(f'参考组织为 {context["tissue"]}。检索返回 {records} 条按簇累计的 CellMarker 记录。')
    else:
        notes.append('尚未选择组织。打开复核台可指定参考组织，也可继续核对已有的实测表达证据。')
    if 'fine' in tools:
        notes.append('实测 marker、簇内外检出率和对应的参考记录已整理到复核台。')
    if 'assess' in tools:
        reasons = {'ambiguous': '首位并列', 'weak': '支持不足', 'conflict': '两组证据冲突', 'no_hit': '未找到匹配', 'no_context': '待选择组织',
                   'discordant': '筛选支持偏弱', 'hierarchy': '可能为层级差异', 'sample_bias': '样本集中',
                   'truncated': '参考截断'}
        counts = [(label, sum(row['preliminary']['status'] == key for row in rows)) for key, label in reasons.items()]
        if any(count for _, count in counts):
            notes.append('优先复核' + '、'.join(f'{label}的 {count} 个簇' for label, count in counts if count) + '。')
        if cluster is not None:
            notes.append(rows[0]['preliminary']['reason'])
        notes.append(f'候选需至少 {context.get("min_support", 2)} 个不同基因支持，簇内外检出率差至少 {context.get("min_delta", 0)} 个百分点。准确率需要独立标签验证。')
    return '\n'.join(notes), [{'id': 'local.' + key, 'title': TOOLS[key], 'status': 'done',
                                'detail': f'本轮读取 {len(rows)} 个簇。'} for key in tools], [
        {'cluster': row['cluster'], 'cells': row['n_cells'], **row['preliminary']}
        for row in rows]
