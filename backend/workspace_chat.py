"""Read-only, evidence-grounded conversations for a BioHarness run."""

import csv
import json
from pathlib import PurePosixPath
import re
from unicodedata import normalize

from . import review_assistant as review
from . import annotation_tools


_ID = re.compile(r'[0-9a-f]{32}\Z')
_CLUSTER = re.compile(r'(?:(?:簇|cluster)\s*#?\s*(\d{1,3})\b|(?<!\d)(\d{1,3})\s*(?:号)?簇)', re.I)
_FOLLOWUP = re.compile(r'^(?:刚才|上面|这个|那个|这张|那张|它|再|继续|那|进一步|展开|为什么|详细|\s)*[？！。?!.\s]*$|这个簇|那个簇|刚才|上面的', re.I)
_DIAGNOSIS = re.compile(r'为什么|原因|偏低|偏高|评估|判断|建议|调整|合理|比较|解读|解释|复核|诊断|怎么样|\b(?:how|why|assess|compare|review)\b', re.I)
_TOPICS = {
    'plot': re.compile(r'umap|t[- ]?sne|降维图|聚类图|注释图|散点图|看图|图片|说明图|可视化|embedding|\bplot\b', re.I),
    'annotation': re.compile(r'注释|细胞类型|亚型|unknown|未知|未定类型|cell type|subtype|annotat', re.I),
    'markers': re.compile(r'markers?|标记基因|差异基因|高表达|基因表达|\bdegs?\b', re.I),
    'qc': re.compile(r'质控|过滤|保留率|保留了|删掉|滤掉|线粒体|双细胞|为什么.*少|\bqc\b|doublet|mito|retention', re.I),
    'parameters': re.compile(r'参数|阈值|分辨率|重跑|敏感性|cutoff|threshold|resolution|parameters?', re.I),
    'report': re.compile(r'报告|导出|下载|归档|结果文件|report|export|download', re.I),
    'workflow': re.compile(r'阶段|进度|失败|错误|报错|卡住|输入|样本|格式|流程|完成了吗|stage|error|failed|progress|workflow', re.I),
    'references': re.compile(r'文献|来源|论文|参考|出处|依据|证据|gold standard|reference|evidence|publication', re.I),
}
_FOLLOW_UPS = {
    'plot': '显示当前任务的 UMAP 图', 'annotation': '解释 Unknown 标签并查看注释覆盖',
    'markers': '显示细胞数最多的簇及其差异 marker', 'qc': '哪些质控条件过滤了细胞？',
    'parameters': '本轮参数是什么，应该优先复核哪一项？', 'workflow': '当前阶段完成了哪些检查？',
}
_LABELS = {'verify': '输入核验', 'plan': '分析方案', 'rna': 'RNA 聚类与注释', 'review': '质控证据审查',
           'archive': '结果归档', 'annotation': '精细注释'}
_STATUS = {'ready': '待运行', 'pending': '待运行', 'running': '进行中', 'paused': '已暂停', 'failed': '失败',
           'awaiting_approval': '待人工确认', 'complete': '已完成', 'waiting': '待人工确认'}
_FLAGS = {'qc_low_genes': '低于基因数下限', 'qc_high_genes': '达到或超过基因数上限', 'qc_high_mt': '线粒体比例过高'}
_PARAMS = {'min_genes': '检出基因数下限', 'max_genes': '检出基因数上限', 'max_mt_pct': '线粒体占比上限 (%)',
           'resolution': 'Leiden 分辨率', 'n_pcs': '主成分数', 'n_neighbors': '近邻数', 'n_hvg': '高变基因数',
           'min_cells_per_gene': '基因最少检出细胞数', 'min_qc_retention_fraction': '质控复核最低保留比例'}
_PROFILE = {'pbmc': 'PBMC marker 初步标签', 'exploratory': '探索性聚类，细胞类型待注释'}
_UNSUPPORTED = re.compile(r'恶性|癌|诊断|\bcancer\b|malignan|药物|疗效', re.I)
_SENSITIVE_WORDS = re.compile(
    r'(?:[\\/]|https?:|www\.|@|\b(?:GSE|GSM|SRR|ERR|DRR)\d+\b|\b[\da-f]{12,}\b|\b\d{7,}\b|'
    r'[\w.-]+\.(?:h5ad?|mtx|tsv|csv|txt|gz|zip|pdf|xlsx?|docx?)\b|[\ue000-\uf8ff]|'
    r'姓名|病历|病案|患者|受试者|供者编号|身份证|手机号|电子邮件|账号|地址|密钥|口令|API\s*key|'
    r'patient|participant|subject\s*id|donor\s*id|sample\s*id|address|credential|secret|password)', re.I,
)


def _number(value):
    return type(value) in (int, float) and abs(value) <= 10 ** 12


def _count(value):
    return type(value) is int and 0 <= value <= 10 ** 12


def _percent(part, total):
    return f'{part / total:.2%}' if _count(part) and _count(total) and 0 < total >= part else None


def _plan(question, history):
    text = question[:1500]
    prior = [item.get('text', '') for item in (history or [])[-8:]
             if isinstance(item, dict) and item.get('role') == 'user' and isinstance(item.get('text'), str)]
    signals = {key for key, pattern in _TOPICS.items() if pattern.search(text)}
    # A follow-up can refer to the prior subject, but a new named subject takes precedence.
    if _FOLLOWUP.search(text) or (not signals and _DIAGNOSIS.search(text)):
        for old in reversed(prior):
            matching = {key for key, pattern in _TOPICS.items() if pattern.search(old)}
            if matching:
                signals.update(matching if not signals else matching.intersection({'annotation', 'plot', 'qc', 'markers'}))
                if not _CLUSTER.search(text) and (cluster := _CLUSTER.search(old)):
                    text += ' ' + cluster.group(0)
                break
    cluster = _CLUSTER.search(text)
    if cluster and 'plot' not in signals:
        signals.add('markers')
    why = bool(_DIAGNOSIS.search(text))
    if not signals and re.search(r'结果|怎么样|做到了哪|\bresults?\b', text, re.I):
        signals.update(('qc', 'annotation') if why else ('workflow', 'plot', 'annotation'))
    if 'references' in signals and why and len(signals) == 1:
        signals.add('workflow')
    if _UNSUPPORTED.search(text):
        signals.add('limits')
    return signals, int(cluster.group(1) or cluster.group(2)) if cluster else None, why


def _semantic_input(question, run, api_key):
    text = normalize('NFKC', question).strip()
    if (not 4 <= len(text) <= 400 or any(ord(char) < 32 for char in text) or api_key in text
            or review.PRIVATE.search(text) or _SENSITIVE_WORDS.search(text)):
        return None
    names = [run.get('title') or '', run.get('id') or '']
    for item in run.get('files') or []:
        name = item.get('name') or ''
        stem = PurePosixPath(name).stem
        names.extend((name, stem))
        names.extend(PurePosixPath(item.get('relative_path') or '').parts[:-1])
    folded = text.casefold()
    if any(len(value) >= 3 and normalize('NFKC', value).casefold() in folded for value in names):
        return None
    return text


def _semantic_plan(question, run, api_key, base_url, model):
    text = _semantic_input(question, run, api_key)
    if text is None:
        raise review.ReviewError('提问未满足外发范围，请去掉路径、样本名及个人信息，或直接使用本地查询。')
    tags = {**annotation_tools.TOOLS, 'plot': '定位 UMAP', 'annotation': '注释覆盖和 Unknown', 'markers': '簇的差异 marker',
            'qc': '质控和过滤结果', 'parameters': '阈值和有效参数', 'report': '结果报告',
            'workflow': '进度和输入核验', 'references': '方法来源'}
    instruction = ('把用户的一条自然语言请求路由到已有结果查询工具。只选择最多四个确实相关的工具标签。'
                   '若任务无关、超出能力或只有要求执行命令等方式，tools 留空。'
                   '工具只读取当前运行中的归档。不要执行写操作、外部搜索或编造可用能力。'
                   '返回 JSON 对象，含 tools（工具标签数组）和 cluster（用户明确指定的整数簇号，否则 null）。工具标签为 '
                   + json.dumps(tags, ensure_ascii=False) + '。')
    out = review._send(base_url, model, api_key, [{'role': 'system', 'content': instruction},
                       {'role': 'user', 'content': json.dumps({'question': text}, ensure_ascii=False)}])
    if not isinstance(out, dict) or set(out) - {'tools', 'cluster'} or not isinstance(out.get('tools'), list) or len(out['tools']) > 4:
        raise review.ReviewError('模型未返回可执行的查询计划。')
    if any(not isinstance(name, str) or name not in tags for name in out['tools']):
        raise review.ReviewError('模型建议了不受支持的查询工具。')
    cluster = _CLUSTER.search(text)
    # A referenced cluster number must occur in the user's own text.
    return set(out['tools']), int(cluster.group(1) or cluster.group(2)) if cluster else None


class _Turn:
    def __init__(self, flow, run_id, run):
        self.flow = flow
        self.run_id = run_id
        self.run = run
        self.stages = {row['id']: row for row in run.get('stages', [])}
        self.rna = self.stages.get('rna', {}).get('result') or {}
        self.plan = self.stages.get('plan', {}).get('result') or {}
        self.qc = (self.stages.get('review', {}).get('result') or self.rna.get('qc_review') or {})
        self.archives = (run.get('annotation') or {}).get('archives', [])
        self.fine = self.archives[-1] if self.archives else {}
        self.artifacts = []
        self.cards = []
        self.steps = []
        self.actions = {}
        self.sections = []
        self._resolved = {}

    def step(self, key, title, detail, status='done'):
        self.steps.append({'id': key, 'title': title, 'detail': detail, 'status': status})

    def action(self, key, label):
        self.actions[key] = {'id': key, 'label': label}

    def card(self, identifier, title, detail, stage, tab='evidence'):
        row = {'id': identifier, 'title': title, 'detail': detail, 'tab': tab, 'stage': stage}
        self.cards.append(row)
        return row

    def artifact(self, name, *, scope='rna', display=None, kind='table'):
        if scope == 'annotation':
            records = self.fine.get('artifacts', [])
        else:
            records = self.stages.get(scope, {}).get('artifacts', [])
        row = next((item for item in records if item.get('name') == name), None)
        identifier = row.get('id', '') if row else ''
        if not _ID.fullmatch(identifier):
            return None, None
        if identifier not in self._resolved:
            try:
                self._resolved[identifier] = self.flow.artifact_path(self.run_id, identifier)
            except (OSError, ValueError, KeyError):
                self._resolved[identifier] = None
        path = self._resolved[identifier]
        if path is None:
            return None, None
        label = display or row.get('label') or name
        return ({'id': identifier, 'name': name, 'title': label, 'label': label, 'kind': kind, 'stage': scope,
                 'url': f'/api/runs/{self.run_id}/artifact?path={identifier}'}, path)

    def offer(self, name, **kwargs):
        row, _ = self.artifact(name, **kwargs)
        if row and all(item['id'] != row['id'] for item in self.artifacts):
            self.artifacts.append(row)
        return row

    def plot(self, *, by_sample=False, wants_tsne=False):
        if wants_tsne:
            self.sections.append('当前流程保存 UMAP。t-SNE 需要另行计算。')
        coarse = self.offer('umap.png', display='粗聚类与初步注释 UMAP', kind='image')
        fine = self.offer('umap.png', scope='annotation', display='人工确认的精细注释 UMAP', kind='image')
        if by_sample:
            sample = self.offer('sample_umap.png', display='按样本着色的 UMAP', kind='image')
            if not sample:
                self.sections.append('本轮没有单独归档按样本着色的 UMAP。')
        if coarse or fine:
            self.sections.append(('已找到当前任务的 UMAP。'
                                  '粗聚类图可查看 Leiden 簇，精细注释图显示已确认的细胞标签。') if coarse and fine else
                                 '已找到当前任务的 UMAP。每个点代表一个保留的细胞，颜色对应归档中的簇或标签。')
            self.action('show-results', '查看全部产物')
            self.step('plot', '定位 UMAP 图', '已核对归档文件，图可直接在对话里打开。')
        else:
            self.sections.append('当前版本没有可打开的 UMAP。确认 RNA 聚类是否已完成，或到产物页核对文件。')
            self.step('plot', '定位 UMAP 图', '当前版本缺少可核验的地图文件。', 'warning')

    def annotation(self):
        fine = self.fine.get('summary') or {}
        is_fine = _count(fine.get('n_cells')) and _count(fine.get('n_unknown'))
        measured = fine if is_fine else self.qc
        kept = measured.get('n_cells') if is_fine else measured.get('n_cells_kept')
        unknown = measured.get('n_unknown')
        clusters = measured.get('n_clusters')
        coverage = _percent(unknown, kept)
        if coverage is None or not _count(clusters):
            self.sections.append('当前阶段还没有可核对的簇和注释结果。完成 RNA 分析后可以检查各簇 marker 与注释证据。')
            self.step('annotation', '检查注释覆盖', '当前版本缺少已计算的注释指标。', 'warning')
            return
        stage = 'annotation' if is_fine else 'rna'
        title = '最新人工确认的精细注释' if is_fine else '粗聚类注释覆盖'
        detail = f'{clusters:,} 个簇，{kept:,} 个细胞中有 {unknown:,} 个标为 Unknown（{coverage}）。'
        self.card('chat.annotation', title, detail, stage, 'flow')
        self.sections.append(f'{title}。{detail}')
        if not is_fine:
            profile = self.plan.get('annotation_profile') or (self.qc.get('params') or {}).get('annotation_profile')
            if profile == 'exploratory':
                self.sections.append('这次使用探索性聚类，运行时把细胞类型保留为待定。可在精细注释中结合组织背景、簇内外 marker 与冲突证据确认。')
            elif unknown:
                self.sections.append('Unknown 是当前标记证据下的待定标签。先核对支持和冲突 marker，再比较合适组织的参考记录。')
        self.action('open-annotation', '打开精细注释')
        self.step('annotation', '检查注释覆盖', f'依据{title}的簇数、细胞数与待定标签数。')

    def markers(self, cluster):
        table, path = self.artifact('ranked_markers.tsv', display='簇差异 marker 表')
        _, clusters_file = self.artifact('clusters.tsv', display='簇摘要')
        if not path or not clusters_file:
            self.sections.append('当前版本没有可核验的簇摘要和差异 marker 表。')
            self.step('markers', '读取簇差异 marker', '需要先完成粗聚类。', 'warning')
            return
        try:
            with clusters_file.open(encoding='utf-8-sig', newline='') as handle:
                group = {int(row['cluster']): int(row['n_cells']) for row in csv.DictReader(handle, delimiter='\t')}
            if not group:
                raise ValueError
            selected = max(group, key=group.get) if cluster is None else cluster
            if selected not in group:
                self.sections.append(f'当前版本未发现簇 {selected}。先按 UMAP 图例或簇摘要核对编号。')
                self.offer('clusters.tsv', display='簇摘要')
                self.step('markers', '读取簇差异 marker', '指定的簇编号不在当前结果中。', 'warning')
                return
            genes = []
            with path.open(encoding='utf-8-sig', newline='') as handle:
                for row in csv.DictReader(handle, delimiter='\t'):
                    gene = row['names']
                    if row['group'] == str(selected) and re.fullmatch(r'[A-Za-z0-9][A-Za-z0-9_.-]{0,49}', gene):
                        genes.append(gene)
                    if len(genes) == 6:
                        break
        except (OSError, UnicodeError, csv.Error, ValueError, KeyError):
            self.step('markers', '读取簇差异 marker', '归档表的字段无法核对。', 'warning')
            return
        target = '细胞数最多的簇' if cluster is None else '所选簇'
        detail = f'{target} {selected} 有 {group[selected]:,} 个细胞。'
        self.sections.append(detail + (f'按归档顺序靠前的差异 marker 包括 {"、".join(genes)}。'
                                       '定型前请比较簇内外检出率和同谱系候选。' if genes else '表中没有找到可展示的 marker。'))
        self.card('chat.markers', '簇大小与差异 marker', detail, 'rna', 'flow')
        if table:
            self.artifacts.append(table)
        self.action('open-annotation', '复核簇 marker')
        self.step('markers', '读取簇差异 marker', '已定位簇摘要与排序表。')

    def quality(self):
        before, after = self.qc.get('n_cells_input'), self.qc.get('n_cells_kept')
        fraction = _percent(after, before)
        if fraction is None:
            self.sections.append('本轮尚没有实测质控保留数。分析方案里的阈值是候选设置，实际指标会在 RNA 执行结束后显示。')
            self.step('qc', '核对质控与过滤', '等待实际过滤结果。', 'warning')
            return
        details = f'质控保留 {after:,} / {before:,} 个细胞（{fraction}），共排除 {before-after:,} 个。'
        _, audit = self.artifact('audit.json')
        flags = {}
        if audit:
            try:
                if audit.stat().st_size <= 8_000_000:
                    parsed = json.loads(audit.read_text(encoding='utf-8-sig'))
                    info = parsed.get('qc_flags') if isinstance(parsed, dict) else None
                    flags = {key: info[key] for key in _FLAGS if isinstance(info, dict) and _count(info.get(key))}
            except (OSError, ValueError):
                pass
        if flags:
            details += '各条件触发计数为' + '、'.join(f'{_FLAGS[key]} {count:,}' for key, count in flags.items()) + '。计数可能重叠。'
        self.sections.append(details)
        self.card('chat.qc', '实际质控与过滤', details, 'review', 'flow')
        if flags and max(flags.values()) > 0:
            chief = max(flags, key=flags.get)
            self.sections.append(f'触发最多的条件是{_FLAGS[chief]}。可先查看对应的质控分布，再用版本对照评估参数影响。')
        self.action('show-evidence', '查看质控证据')
        self.step('qc', '核对质控与过滤', '已读取计算结果' + ('和审计记录里的过滤计数。' if flags else '。'))

    def parameters(self):
        effective = (self.rna.get('runtime') or {}).get('effective_params') or self.qc.get('params')
        values = effective or {**(self.plan.get('qc') or {}), **(self.plan.get('fixed') or {})}
        text = '、'.join(f'{label} {values[key]}' for key, label in _PARAMS.items() if _number(values.get(key)))
        if (profile := _PROFILE.get(self.plan.get('annotation_profile'))):
            text = '、'.join(filter(None, (text, profile)))
        if text:
            title = '本轮实际参数' if effective else '待执行参数方案'
            self.sections.append(f'{title}。{text}。需要调整时可从「修订」派生对照版本，核对保留率、簇分布与 marker。')
            self.card('chat.params', title, text, 'plan', 'flow')
            self.action('revise-analysis', '查看或修订参数')
            self.step('parameters', '核对参数', f'已读取{title}，选择修订后可比较结果。')
        else:
            self.sections.append('当前任务暂未生成分析方案。输入核验完成后才能核对参数。')
            self.step('parameters', '核对参数', '尚无本轮参数记录。', 'warning')

    def reports(self):
        count = sum(bool(row) for row in (
            self.offer('bioharness_report.html', scope='archive', display='审查归档报告', kind='report'),
            self.offer('report.html', display='RNA 分析报告', kind='report'),
            self.offer('report.html', scope='annotation', display='精细注释报告', kind='report'),
        ))
        self.sections.append('已核对可打开的报告，见下方产物。' if count else '目前没有已核验的报告可打开，请查看运行状态。')
        self.action('show-results', '查看全部产物')
        self.step('reports', '查找归档报告', '已定位当前版本的报告。' if count else '当前版本没有可打开的报告。', 'done' if count else 'warning')

    def workflow(self):
        stage = self.run.get('stage')
        status = self.run.get('status')
        title = _LABELS.get(stage, '当前任务')
        state = _STATUS.get(status, '查看运行记录')
        completed = sum(row.get('status') == 'complete' for row in self.stages.values())
        detail = f'{title} · {state}，已完成 {completed} / {len(self.stages)} 个阶段。'
        verified = self.stages.get('verify', {}).get('result') or {}
        if verified.get('status') in ('PASS', 'WARN') and _count(verified.get('n_cells')) and _count(verified.get('n_features')):
            detail += f'输入核验读到 {verified["n_cells"]:,} 个细胞条码、{verified["n_features"]:,} 项 RNA 特征。'
            if verified.get('rna_projection') == 'gene_expression_only':
                detail += 'RNA 核验采用多组学计数中的基因表达部分。'
        self.sections.append(detail)
        self.card('chat.stage', '当前执行状态', detail, stage, 'flow')
        if status == 'awaiting_approval':
            self.sections.append('可在任务里查看依据并人工批准当前阶段。')
        if status == 'failed':
            failed = (self.stages.get(stage, {}).get('result') or {})
            if failed.get('code') == 'H5_MATRIX_LIMIT':
                self.sections.append('输入超出本机算力或格式限制。请在输入核验里核对已读矩阵维度和限制。')
            else:
                self.sections.append('在右侧「运行」中展开当前阶段可查看待修复项。')
        self.step('workflow', '检查任务进度', '已读取当前版本的阶段状态。')

    def references(self, catalog):
        known = review.evidence({'stages': []}, catalog)
        for row in known[:6]:
            url = row.get('url', '')
            if not url.startswith('https://'):
                continue
            self.cards.append({**row, 'tab': 'evidence'})
        self.action('show-evidence', '展开证据与方法来源')
        self.sections.append('证据区可查看本轮指标及内置方法来源。教程的示例参数需要结合样本分布验证。')
        self.step('references', '定位方法证据', '已列出工作台内置、可追溯的方法记录。')


def _model_summary(turn, topics, why, api_key, base_url, model):
    # The model receives generated aggregate cards and recognized task categories. Prompt text,
    # prior conversation, artifacts, donor labels, raw gene rows and paths stay on the device.
    cards = [{key: row[key] for key in ('id', 'title', 'detail')}
             for row in turn.cards if row['id'].startswith(('chat.', 'paper.'))]
    instruction = ('你是单细胞分析结果的证据解读助手。输入是本机工具已核对的任务类别和指标。'
                   '给出针对本次任务的简短解释和可验证的下一步，避免重复报告。区分实测和建议。'
                   '只用证据原数值，不推断临床诊断、恶性、细胞身份，不声称已经运行新分析。'
                   '只返回 JSON 对象：findings 为数组，每项只有 text 和 source_ids。'
                   'source_ids 必须取自证据数组，missing 为可选的待补证据字符串数组。')
    data = {'focus': sorted(topics), 'explanation_requested': why, 'evidence': cards}
    answer = review._send(base_url, model, api_key, [{'role': 'system', 'content': instruction},
                          {'role': 'user', 'content': json.dumps(data, ensure_ascii=False)}])
    candidates = answer.get('findings') if isinstance(answer, dict) else None
    if not isinstance(candidates, list) or not 1 <= len(candidates) <= 10:
        raise review.ReviewError('模型未提供可核对的解读。')
    accepted = []
    for row in candidates:
        try:
            findings, _ = review._validate({'findings': [row], 'missing': []}, cards)
        except review.ReviewError:
            continue
        if any(card['id'] in row['source_ids'] and card['id'].startswith('chat.') for card in cards):
            accepted.extend(findings)
    if not accepted:
        raise review.ReviewError('模型解读未通过证据校验。')
    checked = []
    for item in accepted:
        if api_key in item['text'] or _UNSUPPORTED.search(item['text']):
            continue
        checked.append(item)
    if not checked:
        raise review.ReviewError('模型解读未通过证据校验。')
    return checked


def chat_turn(flow, run_id, run, catalog, question, *, history=None, api_key='', allow_model_plan=False, annotations=None,
              base_url=review.DEFAULT_BASE, model=review.DEFAULT_MODEL):
    if not _ID.fullmatch(run_id):
        raise KeyError('任务不存在。')
    topics, cluster, why = _plan(question, history)
    turn = _Turn(flow, run_id, run)
    tools = annotation_tools.requested_tools(question) if annotations else []
    if not tools and annotations and history and len(question) <= 80 and not re.search(r'不要|不用|不是|别', question):
        previous = next((item['text'] for item in reversed(history) if item.get('role') == 'user'), '')
        previous_tools = annotation_tools.requested_tools(previous)
        if previous_tools and annotation_tools.tissue_from_text(question, annotations.get(run_id)['tissues']):
            tools = previous_tools
    if not tools and allow_model_plan and api_key and (topics <= {'workflow', 'references'} and len(question.strip()) >= 4):
        try:
            extra, selected = _semantic_plan(question, run, api_key, base_url, model)
            topics.update(extra)
            if annotations:
                tools = [key for key in annotation_tools.TOOLS if key in extra]
            if cluster is None and selected is not None:
                cluster = selected
            turn.step('semantic', '理解提问', '已校验所选查询工具和范围。' if extra else '模型未选出匹配的查询工具。',
                      'done' if extra else 'info')
        except (review.ReviewError, OSError, ValueError) as error:
            hint = '模型理解未完成，可以直接指定想查看的图、指标或阶段。'
            if str(error).startswith('提问未满足外发范围'):
                hint = '这次提问未通过外发检查，继续使用本地查询。'
            turn.step('semantic', '理解提问', hint, 'warning')
    plan = {'plot': lambda: turn.plot(by_sample=bool(re.search(r'样本|\bsamples?\b', question, re.I)),
                                    wants_tsne=bool(re.search(r't[- ]?sne', question, re.I))),
            'annotation': turn.annotation, 'markers': lambda: turn.markers(cluster),
            'qc': turn.quality, 'parameters': turn.parameters, 'report': turn.reports,
            'workflow': turn.workflow, 'references': lambda: turn.references(catalog)}
    annotation_rows = []
    if tools:
        topics.discard('annotation')
    if topics & plan.keys() or tools:
        turn.step('route', '拆分本轮问题', f'已安排 {len(topics & plan.keys()) + len(tools)} 项本地操作。')
        for name, tool in plan.items():
            if name in topics:
                tool()
    if tools:
        try:
            detail, steps, annotation_rows = annotation_tools.execute(annotations, run, tools, question, cluster)
            turn.sections.append(detail)
            turn.steps.extend(steps)
            if not steps:
                turn.step('annotation-input', '核对注释输入', detail, 'info')
        except (OSError, ValueError) as error:
            turn.sections.append('注释工具未能完成本次检索。' + str(error))
            turn.step('annotation-input', '核对注释输入', '请打开复核台检查输入和组织背景。', 'warning')
        if turn.stages.get('rna', {}).get('status') == 'complete':
            turn.actions['open-annotation'] = {'id': 'open-annotation', 'label': '进入手工复核台', 'cluster': cluster}
    if 'limits' in topics:
        turn.sections.append('当前工作台结果可查看聚类与表达证据。判断恶性或作临床结论需要相应的独立证据和专业复核。')
    if not turn.sections:
        turn.step('clarify', '定位问题', '需要明确希望检查的现有产物或阶段。', 'info')
        turn.sections.append('你希望查看结果，还是判断某一步是否合理？可以直接说「给我看 UMAP」「为什么保留率低」或「看第 2 簇的 marker」。')
    notice, model_findings = None, []
    inference = (topics & {'qc', 'parameters', 'annotation', 'markers', 'references', 'workflow'}) and why
    if inference and api_key and any(card['id'].startswith('chat.') for card in turn.cards):
        try:
            model_findings = _model_summary(turn, topics, why, api_key, base_url, model)
            turn.sections.append('结合证据的模型解读\n' + '\n'.join(f'• {item["text"]}' for item in model_findings))
            turn.step('model', '校验模型解读', '解读已通过引用与数值核对。')
        except (review.ReviewError, ValueError, OSError) as error:
            safe = re.search(r'HTTP (\d{3})', str(error))
            notice = f'模型接口暂不可用（HTTP {safe[1]}），已显示可核对的本地结果。' if safe else '本轮模型输出未通过核验或未返回，已显示可核对的本地结果。'
            turn.step('model', '校验模型解读', notice, 'warning')
    result = {'reply': '\n\n'.join(turn.sections), 'mode': 'hybrid' if model_findings else 'local',
              'source_ids': [row['id'] for row in turn.cards], 'cards': turn.cards, 'artifacts': turn.artifacts,
              'steps': turn.steps, 'actions': list(turn.actions.values()), 'findings': model_findings,
              'follow_ups': [value for name, value in _FOLLOW_UPS.items() if name not in topics][:3]}
    if tools:
        result['annotation_rows'] = annotation_rows
    if notice:
        result['notice'] = notice
    return result
