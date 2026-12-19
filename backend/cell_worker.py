"""Offline exploratory tools on a verified, human RNA archive. UTF-8 JSON protocol."""
import contextlib
import csv
import hashlib
import json
import os
from pathlib import Path
import sys
import textwrap

for _var in ('OMP_NUM_THREADS', 'MKL_NUM_THREADS', 'NUMBA_NUM_THREADS', 'OPENBLAS_NUM_THREADS'):
    os.environ[_var] = '2'

import anndata as ad
import h5py
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy import sparse, stats

COLORS = ['#007966', '#8552bc']
DEFAULTS = dict(min_pct=0.10, log2fc=0.5, fdr=0.05, resolution=0.6, n_neighbors=15, seed=0, dpt_root=-1,
                lr_min_cells=10, lr_top=10, lr_self=0, lr_engine=0, lr_perms=999)
LIMITS = dict(min_pct=(0, 1), log2fc=(0, 20), fdr=(1e-6, 1), resolution=(0.05, 3),
              n_neighbors=(3, 100), seed=(0, 2147483647), dpt_root=(-1, 2147483647), lr_min_cells=(3, 10000),
              lr_top=(1, 10), lr_self=(0, 1), lr_engine=(0, 3), lr_perms=(19, 9999))
INTEGER_FIELDS = {'n_neighbors', 'seed', 'dpt_root', 'lr_min_cells', 'lr_top', 'lr_self', 'lr_engine', 'lr_perms'}


class InputError(ValueError):
    pass


def validate_params(params):
    p = {**DEFAULTS, **params}
    for key, (lo, hi) in LIMITS.items():
        if (type(p[key]) not in (int, float) or not lo <= p[key] <= hi or
                (key in INTEGER_FIELDS and int(p[key]) != p[key])):
            raise InputError(f'{key} 超出范围，请检查参数。')
        if key in INTEGER_FIELDS:
            p[key] = int(p[key])
    return p


def write_table(out, name, frame):
    frame = frame.copy(deep=False)
    for col in frame.select_dtypes(include=['object', 'string', 'category']):
        s = frame[col].astype('string')
        unsafe = s.str.match(r'^\s*[+=@-]', na=False)
        if unsafe.any():
            frame[col] = s.mask(unsafe, "'" + s)
    frame.to_csv(out / (name + '.csv'), index=False, encoding='utf-8-sig')


def finish_plot(out, name, fig):
    fig.tight_layout()
    fig.savefig(out / (name + '.png'), dpi=150, bbox_inches='tight')
    plt.close(fig)


def pathway_file(resources, name):
    path = resources / name
    meta = json.loads((resources / 'provenance.json').read_text('utf8'))[name]
    if hashlib.sha256(path.read_bytes()).hexdigest() != meta['sha256']:
        raise InputError('参考库校验失败，请恢复安装包中的原始文件。')
    return path


def load_counts(source, groups):
    """Select cells in archive order. Sum duplicate symbols before detection and normalization."""
    a = ad.read_h5ad(source, backed='r')
    try:
        if 'counts' not in a.layers or 'cluster' not in a.obs:
            raise InputError('缺少原始计数层或簇编号，请先完成本地 RNA 流程。')
        cluster = a.obs['cluster'].astype(str)
        if len(groups) not in (1, 2):
            raise InputError('选群分析需要一组或两组细胞。')
        # Use the same verified cell-level mapping as the communication network.
        # A source Leiden cluster may contribute cells to multiple siblings.
        _, membership = _atlas_membership(a.obs, groups, 'pair', 3, [])
        use = membership >= 0
        obs = pd.DataFrame({'group': np.array(['A','B'])[membership[use]],
                            'source_cluster': cluster[use].to_numpy()}, index=a.obs_names[use])
        if 'sample_id' in a.obs:
            obs['sample_id'] = a.obs['sample_id'].astype(str).to_numpy()[use]
        genes = a.var.get('gene_symbol', a.var_names).astype(str)
        x = sparse.csr_matrix(a.layers['counts'][use], dtype=np.float32)
    finally:
        a.file.close()
    if (not np.isfinite(x.data).all() or (x.data < 0).any() or (np.floor(x.data) != x.data).any()):
        raise InputError('counts 层应为非负整数，请核对归档。')
    names, inverse = np.unique([s.strip().upper() for s in genes], return_inverse=True)
    mapping = sparse.csr_matrix((np.ones(len(genes), dtype=np.float32), (np.arange(len(genes)), inverse)),
                                shape=(len(genes), len(names)))
    x = (x @ mapping).tocsr()
    x.eliminate_zeros()
    keep = x.getnnz(axis=0) > 0
    x = x[:, keep]
    total = np.asarray(x.sum(axis=1)).ravel()
    if np.any(total <= 0):
        raise InputError('所选细胞存在空计数，请检查质控。')
    x = x.multiply((1e4 / total)[:, None]).tocsr()
    x.sort_indices()
    return x, names[keep], obs


def metrics(x, genes, labels):
    m = pd.DataFrame(index=pd.Index(genes, name='gene'))
    for tag in 'AB':
        block = x[labels == tag]
        m['mean_' + tag] = np.asarray(block.sum(axis=0, dtype=np.float64)).ravel() / block.shape[0]
        m['pct_' + tag] = block.getnnz(axis=0) / block.shape[0]
    return m


def compare(out, x, m, labels, p, warnings):
    keep = (m[['pct_A', 'pct_B']].max(axis=1) >= p['min_pct']).to_numpy()
    df = m.loc[keep].copy()
    x = x[:, keep].tocsc()
    df['log2FC_A_B'] = np.log2((df.mean_A + .01) / (df.mean_B + .01))
    step = max(1, min(256, 500_000 // len(labels)))
    pv = np.ones(len(df))
    for start in range(0, len(df), step):
        chunk = x[:, start:start+step].toarray()
        pv[start:start+step] = stats.mannwhitneyu(chunk[labels == 'A'], chunk[labels == 'B'],
                                                 method='asymptotic', alternative='two-sided',
                                                 use_continuity=True, axis=0).pvalue
    df['p_value'] = pv
    df['p_adj'] = stats.false_discovery_control(pv, method='bh') if len(pv) else pv
    fc = df.log2FC_A_B
    passed = (df.p_adj <= p['fdr']) & (fc.abs() >= p['log2fc'])
    df['higher'] = np.select([passed & (fc > 0), passed & (fc < 0)], ['A', 'B'], default='')
    df = df.assign(effect=fc.abs()).sort_values(['p_adj', 'effect'], ascending=[True, False]).drop(columns='effect')
    write_table(out, 'de', df.reset_index())
    fig, ax = plt.subplots(figsize=(8.4, 5))
    counts = []
    rows = []
    for tag, color in zip(['', 'A', 'B'], ['#ccd5d9', *COLORS]):
        part = df[df.higher == tag]
        ax.scatter(part.log2FC_A_B, -np.log10(part.p_adj.clip(lower=1e-300)), s=8, alpha=.68,
                   c=color, label=(tag + ' higher' if tag else 'Below cutoffs'))
        if tag:
            counts.append(len(part))
            rows += [[gene, tag, round(r.log2FC_A_B, 3), f'{r.pct_A:.1%}', f'{r.pct_B:.1%}', f'{r.p_adj:.3g}']
                     for gene, r in part.head(10).iterrows()]
    for value in [-p['log2fc'], p['log2fc']]:
        ax.axvline(value, ls='--', lw=.8, color='#667085')
    ax.axhline(-np.log10(p['fdr']), ls='--', lw=.8, color='#667085')
    ax.set(title='Differential expression  /  descriptive', xlabel='log2 fold change (A / B)',
           ylabel='-log10 adjusted p-value (capped at 300)')
    ax.legend(frameon=False)
    finish_plot(out, 'de', fig)
    warnings.append('差异检验按细胞计算，两群可能来自同一供体且经过聚类选择。FDR 仅供探索，不能替代独立样本统计。')
    if not len(df):
        warnings.append('没有基因达到检出率门槛，请核对选群及 min_pct。')
    return df, dict(tool='de', title='两群差异表达',
                    summary=f'检验 {len(df):,} 个基因，A 较高 {counts[0]:,} 个，B 较高 {counts[1]:,} 个。每方向展示前 10 个。',
                    columns=['基因', '较高组', 'log₂FC A/B', '检出 A', '检出 B', 'FDR'], rows=rows)


def enrichment(out, resources, df, p, warnings):
    universe = set(df.index)
    pathways = []
    with pathway_file(resources, 'ReactomePathways.gmt').open(encoding='utf8') as handle:
        for line in handle:
            term, pid, *genes = line.rstrip().split('\t')
            bg = universe.intersection(genes)
            if pid.startswith('R-HSA-') and 10 <= len(bg) <= 500:
                pathways.append((pid, term, bg))
    records, rows, counts = [], [], []
    fig, axes = plt.subplots(2, 1, figsize=(10, 7))
    for tag, ax, color in zip('AB', axes, COLORS):
        query = set(df.index[df.higher == tag])
        n = len(query)
        hits = [g & query for _, _, g in pathways]
        k = np.array([len(g) for g in hits], dtype=int)
        sizes = np.array([len(g) for _, _, g in pathways], dtype=int)
        pv = stats.hypergeom.sf(k - 1, len(universe), sizes, n) if n and len(k) else np.ones(len(k))
        q = stats.false_discovery_control(pv, method='bh') if len(k) else pv
        ordered = np.argsort(q, kind='stable')
        for i in ordered:
            pid, term, _ = pathways[i]
            records.append([tag, pid, term, len(universe), n, sizes[i], k[i], pv[i], q[i],
                            ';'.join(sorted(hits[i]))])
        shown = [i for i in ordered if k[i] > 0 and q[i] <= p['fdr']]
        counts.append(len(shown))
        for i in shown[:10]:
            rows.append([tag, pathways[i][1], int(k[i]), int(sizes[i]), f'{q[i]:.3g}'])
        ax.set_title(tag + ' higher  /  Reactome v98')
        if shown:
            ids = shown[:7][::-1]
            ax.barh(range(len(ids)), -np.log10(np.clip(q[ids], 1e-300, 1)), color=color)
            ax.set_yticks(range(len(ids)), labels=[textwrap.shorten(pathways[i][1], 62) for i in ids], fontsize=9)
            ax.set_xlabel('-log10 adjusted p-value')
        else:
            ax.text(.5, .5, 'No pathway passed the cutoffs', ha='center', transform=ax.transAxes)
            ax.axis('off')
    write_table(out, 'ora', pd.DataFrame(records, columns=['higher','id','pathway','universe_n','query_n',
                                                          'pathway_n','hits','p_value','p_adj','hit_genes']))
    finish_plot(out, 'ora', fig)
    if not pathways:
        warnings.append('Reactome 人类库中无通路达到背景交集 10–500 个基因的范围，请检查基因符号及检出阈值。')
    warnings.append('富集分别在两个方向内校正，以入检基因为背景。富集不代表通路激活或因果效应。')
    return dict(tool='ora', title='Reactome 功能富集',
                summary=f'背景 {len(df):,} 个基因，{len(pathways):,} 条合格通路。A 较高方向通过 {counts[0]} 条，B 方向 {counts[1]} 条。',
                columns=['方向', '通路', '命中', '通路基因数', 'FDR'], rows=rows)


def pairs(out, resources, m, p, warnings):
    with pathway_file(resources, 'lrc2p.csv').open(encoding='utf8', newline='') as handle:
        reader = csv.reader(handle)
        next(reader)
        known = [(l, r) for l, r in reader if l in m.index and r in m.index]
    records, rows, counts = [], [], []
    fig, axes = plt.subplots(1, 2, figsize=(10, 5))
    for a, b, ax, color in zip('AB', 'BA', axes, COLORS):
        mode = f'{a} → {b}'
        ranked = []
        for ligand, receptor in known:
            pl, pr = m.at[ligand, 'pct_' + a], m.at[receptor, 'pct_' + b]
            if min(pl, pr) < p['min_pct'] or min(pl, pr) <= 0:
                continue
            ml, mr = m.at[ligand, 'mean_' + a], m.at[receptor, 'mean_' + b]
            ranked.append([a, b, ligand, receptor, pl, pr, ml, mr, float(np.sqrt(ml*mr))])
        ranked.sort(key=lambda row: -row[-1])
        records.extend(ranked)
        counts.append(len(ranked))
        rows.extend([[mode, r[2], r[3], f'{r[4]:.1%}', f'{r[5]:.1%}', f'{r[-1]:.3g}'] for r in ranked[:10]])
        top = ranked[:10][::-1]
        ax.barh(range(len(top)), [r[-1] for r in top], color=color)
        ax.set_yticks(range(len(top)), labels=[f'{r[2]} / {r[3]}' for r in top], fontsize=9)
        ax.set(title=mode, xlabel='Geometric mean of group means (CP10K)')
    write_table(out, 'lr', pd.DataFrame(records, columns=['sender','receiver','ligand','receptor','ligand_pct',
                                                         'receptor_pct','ligand_mean','receptor_mean','score']))
    finish_plot(out, 'lr', fig)
    warnings.append('配体与受体在各组的表达仅用于候选筛查，未检验空间共定位、蛋白结合、复合物或供体间一致性。')
    return dict(tool='lr', title='双向配体受体共表达',
                summary=f'connectomeDB2020 中 A → B 通过 {counts[0]} 对，B → A 通过 {counts[1]} 对。分数为平均 CP10K 的几何均值。',
                columns=['方向','配体','受体','配体检出','受体检出','分数'], rows=rows)


def _atlas_membership(obs, groups, scope, minimum, warnings):
    """Match archived subcluster cells by ID, then enforce disjoint membership."""
    if 'cluster' not in obs or not obs.index.is_unique:
        raise InputError('缺少原始簇或细胞编号不唯一，请核对 RNA 归档。')
    cluster = obs['cluster'].astype(str).to_numpy()
    available = set(cluster)
    assigned = np.full(len(obs), -1, dtype=np.int32)
    included, skipped, subsets = [], [], {}

    def assign(i, indices):
        n = len(indices)
        if not n or n != groups[i].get('n_cells', n):
            raise InputError(f'第 {i+1} 组的实际细胞数与选群不符，请刷新选群。')
        if (assigned[indices] != -1).any():
            raise InputError('所选群重复包含相同细胞，请勿同时使用亚簇及其父群。')
        assigned[indices] = i
        if n < minimum:
            if scope == 'focus' and i == 0:
                raise InputError(f'焦点群只有 {n} 个细胞，少于每群下限 {minimum}。')
            skipped.append(i+1)
        else:
            included.append((i, n))

    for i, group in enumerate(groups):
        parents = {str(c) for c in group['clusters']}
        if not parents or not parents.issubset(available):
            raise InputError('选群引用了归档中不存在的簇，请重新选择。')
        if group.get('subcluster') is not None:
            if not group.get('subset_file'):
                raise InputError('缺少已核验的亚簇分组表，请重建亚群。')
            subsets.setdefault(group['subset_file'], []).append((i, parents, str(group['subcluster'])))
        elif group.get('subset_file'):
            raise InputError('缺少要分析的亚簇编号。')
        else:
            assign(i, np.flatnonzero(np.isin(cluster, list(parents))))
    if subsets:
        # write_table adds an apostrophe to spreadsheet-sensitive identifiers.
        # Apply the exact same transform to source IDs rather than stripping input.
        keys = obs.index.astype(str).str.replace(r'^(\s*[+=@-])', r"'\1", regex=True)
        if not keys.is_unique:
            raise InputError('归档中存在导出后相同的细胞编号，无法安全对应亚簇。')
        for path, selections in subsets.items():
            try:
                frame = pd.read_csv(path, encoding='utf-8-sig', dtype=str, na_filter=False,
                                    usecols=['cell_id', 'source_cluster', 'subcluster'])
            except (OSError, ValueError):
                raise InputError('无法读取亚簇分组表，请核对亚群归档。') from None
            indices = keys.get_indexer(frame['cell_id'])
            if (not frame['cell_id'].is_unique or (indices < 0).any()
                    or (cluster[indices] != frame['source_cluster'].to_numpy()).any()):
                raise InputError('亚簇细胞编号重复或原始簇与 RNA 归档不一致。')
            for i, parents, tag in selections:
                sel = indices[frame['subcluster'].to_numpy() == tag]
                if not set(cluster[sel]).issubset(parents):
                    raise InputError('亚簇细胞超出选定父群范围，请重新选择。')
                assign(i, sel)
    if scope == 'pair':
        if skipped or not 1 <= len(included) <= 2:
            raise InputError('选群分析每组至少需 3 个细胞。请重新选择。')
    elif not 2 <= len(included) <= 40:
        raise InputError(f'按每群至少 {minimum} 个细胞筛选后剩余 {len(included)} 组，请保留 2 至 40 个群。')
    if skipped:
        ids = '、'.join(str(i) for i in sorted(skipped)[:16]) + (' 等' if len(skipped) > 16 else '')
        warnings.append(f'{len(skipped)} 个群低于 {minimum} 个细胞，已排除。原始选群顺序为第 {ids} 组。')
    nodes = []
    remap = np.full(len(groups)+1, -1, dtype=np.int32)
    for j, (i, n) in enumerate(sorted(included)):
        remap[i] = j
        nodes.append(dict(id=j, name=groups[i].get('name',str(i+1)), n_cells=n, original_index=i))
    return nodes, remap[assigned]


def _atlas_metrics(handle, labels, nodes, symbols):
    """Stream H5AD rows, retaining only groups × ligand/receptor gene totals."""
    var = ad.io.read_elem(handle['var'])
    genes = var.get('gene_symbol', var.index).astype(str)
    cols = pd.Index(symbols).get_indexer([s.strip().upper() for s in genes])
    rows = np.flatnonzero(cols >= 0)
    mapping = sparse.csr_matrix((np.ones(len(rows)), (rows, cols[rows])),
                                shape=(len(genes), len(symbols)))
    data = handle['layers/counts']
    if isinstance(data, h5py.Group):
        if data.attrs.get('encoding-type') != 'csr_matrix':
            raise InputError('多群互作需要按行存储的 CSR 计数，请使用本机生成的 RNA 归档。')
        data = ad.io.sparse_dataset(data)
    if data.shape != (len(labels), len(genes)):
        raise InputError('计数层与细胞或基因列表长度不符。')
    totals = np.zeros((len(nodes), len(symbols)))
    detected = np.zeros_like(totals)
    # Bound temporary blocks even for dense data or unusually high complexity.
    batch = min(1024, max(1, 4_000_000 // max(len(genes), 1)))
    for start in range(0, len(labels), batch):
        block = labels[start:start+batch]
        which = np.flatnonzero(block >= 0)
        if not len(which):
            continue
        x = sparse.csr_matrix(data[start:start+batch], dtype=np.float64)[which]
        if not np.isfinite(x.data).all() or (x.data < 0).any() or (x.data != np.floor(x.data)).any():
            raise InputError('原始计数须为非负整数。')
        library = np.asarray(x.sum(axis=1)).ravel()
        if (library <= 0).any():
            raise InputError('选定细胞中存在空计数，请检查质控结果。')
        # CP10K uses the entire library. Collapse repeated symbols before counting cells.
        values = (x @ mapping).tocsr()
        values.sum_duplicates()
        values.eliminate_zeros()
        values.data *= np.repeat(1e4 / library, np.diff(values.indptr))
        reducer = sparse.csr_matrix((np.ones(len(which)), (block[which], np.arange(len(which)))),
                                    shape=(len(nodes), len(which)))
        totals += (reducer @ values).toarray()
        values.data.fill(1)
        detected += (reducer @ values).toarray()
    size = np.array([node['n_cells'] for node in nodes])[:, None]
    return totals / size, detected / size


def _atlas_heatmap(out, nodes, edges):
    n = len(nodes)
    values = np.full((n, n), np.nan)
    for edge in edges:
        values[edge['source'], edge['target']] = edge['count']
    width = max(6, .36*n + 3.8)
    fig, ax = plt.subplots(figsize=(width+1.4, width))
    palette = plt.get_cmap('YlGnBu').with_extremes(bad='#e3e8ed')
    image = ax.imshow(values, cmap=palette, vmin=0, vmax=max(1, np.nanmax(values)))
    font = {}
    chinese = Path(os.environ.get('SystemRoot', 'C:/Windows')) / 'Fonts' / 'msyh.ttc'
    if chinese.is_file():
        font['fontproperties'] = matplotlib.font_manager.FontProperties(fname=chinese)
    names = [f"{v['id']}  {v['name'][:26]}" if font or v['name'].isascii() else f"#{v['id']}" for v in nodes]
    ax.set_xticks(range(n), labels=names, rotation=67, ha='right', fontsize=8, parse_math=False, **font)
    ax.set_yticks(range(n), labels=names, fontsize=8, parse_math=False, **font)
    if n <= 16:
        for edge in edges:
            ax.text(edge['target'], edge['source'], str(edge['count']), ha='center', va='center',
                    color='white' if edge['count'] > .52 * image.norm.vmax else '#203349', fontsize=8)
    ax.set(xlabel='Receiver (receptor)', ylabel='Sender (ligand)',
           title='Candidate ligand–receptor pairs  /  grey = not tested')
    fig.colorbar(image, ax=ax, shrink=.72, label='Pair count')
    finish_plot(out, 'lr', fig)


def atlas(source, out, resources, groups, scope, p, warnings, progress):
    with pathway_file(resources, 'lrc2p.csv').open(encoding='utf8', newline='') as handle:
        reader = csv.reader(handle)
        next(reader)
        candidates = list(reader)
    symbols, positions = np.unique(np.array(candidates).ravel(), return_inverse=True)
    lig, rec = positions.reshape(-1, 2).T
    with h5py.File(source, 'r') as handle:
        if not all(key in handle for key in ('obs', 'var', 'layers/counts')):
            raise InputError('缺少原始计数或细胞注释，请重新检查 RNA 归档。')
        nodes, labels = _atlas_membership(ad.io.read_elem(handle['obs']), groups, scope,
                                          p['lr_min_cells'], warnings)
        progress('lr', f'分块汇总 {len(nodes)} 个群的检出率和归一化表达量。')
        means, pct = _atlas_metrics(handle, labels, nodes, symbols)
    eligible = (pct >= p['min_pct']) & (pct > 0)
    edges = []
    progress('lr', '逐方向核对配体与受体检出率，导出所有通过筛选的候选对。')
    with (out/'lr.csv').open('w', encoding='utf-8-sig', newline='') as output:
        writer = csv.writer(output)
        writer.writerow(['source','target','ligand','receptor','ligand_pct','receptor_pct',
                         'ligand_mean','receptor_mean','score'])
        for a in range(len(nodes)):
            for b in range(len(nodes)):
                if (a == b and not p['lr_self']) or (scope == 'focus' and a != 0 and b != 0):
                    continue
                hits = np.flatnonzero(eligible[a,lig] & eligible[b,rec])
                scores = np.sqrt(means[a,lig[hits]] * means[b,rec[hits]])
                order = np.argsort(-scores, kind='stable')
                top = [[*candidates[hits[k]], float(f'{scores[k]:.7g}')] for k in order[:p['lr_top']]]
                edges.append(dict(source=a,target=b,count=len(hits),score=float(f'{scores.sum():.9g}'),top=top))
                for k in order:
                    index = hits[k]
                    left, right = lig[index], rec[index]
                    writer.writerow([a,b,*candidates[index],f'{pct[a,left]:.9g}',f'{pct[b,right]:.9g}',
                                     f'{means[a,left]:.9g}',f'{means[b,right]:.9g}',f'{scores[k]:.9g}'])
    write_table(out, 'lr_nodes', pd.DataFrame(nodes))
    write_table(out, 'lr_edges', pd.DataFrame(edges).drop(columns='top'))
    progress('lr', '绘制有向候选配体受体对热图。')
    _atlas_heatmap(out, nodes, edges)
    passing = sorted((e for e in edges if e['count']), key=lambda e:-e['score'])
    rows = [[nodes[e['source']]['name'], nodes[e['target']]['name'], e['count'], f"{e['score']:.4g}",
             ' → '.join(e['top'][0][:2])] for e in passing[:20]]
    if not passing:
        warnings.append('没有通过双侧检出率门槛的候选对，请核对人类基因符号、物种及阈值。')
    warnings.append('配体受体共表达仅用于候选筛查，未验证空间共定位、复合物、蛋白结合或独立供体的一致性。')
    warnings.append('各候选对的分数是两端平均 CP10K 的几何均值。方向总分为通过筛选的分数之和，受候选对数影响，不能解释为通讯概率。')
    result = dict(tool='lr', title='多群配体受体共表达',
                summary=f"纳入 {len(nodes)} 个群，共 {sum(n['n_cells'] for n in nodes):,} 个细胞。"
                        f"按 connectomeDB2020 筛查 {len(edges):,} 个方向，{len(passing):,} 个方向有候选对。",
                columns=['发送群','接收群','候选对数','总分','首位配体 → 受体'], rows=rows,
                network=dict(nodes=nodes,edges=edges))
    if p.get('lr_engine'):
        import importlib.util
        spec = importlib.util.spec_from_file_location('communication_stats', Path(__file__).with_name('communication_stats.py'))
        module = importlib.util.module_from_spec(spec)
        spec.loader.exec_module(module)
        try:
            result['statistics'] = module.analyze(source, out, nodes, labels, candidates, edges, p, warnings, progress)
        except ValueError as exc:
            raise InputError(str(exc)) from None
    return result


def make_graph(x, genes, obs, p, warnings):
    import scanpy as sc
    a = ad.AnnData(X=x.copy(), obs=obs.copy(), var=pd.DataFrame(index=genes))
    sc.pp.log1p(a)
    sc.pp.highly_variable_genes(a, flavor='seurat', n_top_genes=min(1800, a.n_vars))
    pcs = min(30, int(a.var.highly_variable.sum())-1, a.n_obs-1)
    if pcs < 2:
        raise InputError('所选细胞的高变基因太少，无法构建邻居图。')
    sc.pp.pca(a, mask_var='highly_variable', n_comps=pcs, random_state=p['seed'])
    neighbors = min(p['n_neighbors'], a.n_obs-1)
    if neighbors < p['n_neighbors']:
        warnings.append(f'邻居数超过选群容量，实际使用 {neighbors}。')
    bundled = Path(sys.executable).resolve().parents[1] / 'analysis' / 'scrna_mvp'
    if a.n_obs >= 8192 and (bundled / 'run.py').is_file():
        sys.path.insert(0, str(bundled))
        from run import build_neighbors
        build_neighbors(a, neighbors, p['seed'])
    else:
        sc.pp.neighbors(a, n_neighbors=neighbors, random_state=p['seed'], use_rep='X_pca')
    sc.tl.umap(a, random_state=p['seed'])
    warnings.append(f'在所选细胞中重新建图，使用 {int(a.var.highly_variable.sum())} 个高变基因、{pcs} 个主成分、{neighbors} 个邻居。未做额外批次整合。')
    return a


def subset_clusters(out, a, x, genes, p, warnings):
    import scanpy as sc
    sc.tl.leiden(a, key_added='subcluster', resolution=p['resolution'], random_state=p['seed'],
                 flavor='igraph', n_iterations=2, directed=False)
    sub = a.obs.subcluster.astype(str).to_numpy()
    tags = sorted(set(sub), key=int)
    cells = a.obs.copy()
    xy = a.obsm['X_umap']
    cells['umap_1'], cells['umap_2'] = xy.T
    write_table(out, 'subclusters', cells.rename_axis('cell_id').reset_index())
    fig, ax = plt.subplots(figsize=(7, 5))
    ax.scatter(*xy.T, c=sub.astype(int) % 20, cmap='tab20', s=6, vmin=0, vmax=19, alpha=.85)
    rows = []
    total = x.getnnz(axis=0)
    for label in tags:
        mask = sub == label
        n = int(mask.sum())
        markers = []
        if n < len(mask):
            inside = x[mask].getnnz(axis=0)
            diff = inside/n - (total-inside)/(len(mask)-n)
            markers = [genes[i] for i in np.argsort(-diff)[:5] if diff[i] > 0]
        rows.append([label, n, int((mask & (cells.group == 'A')).sum()),
                     int((mask & (cells.group == 'B')).sum()), ', '.join(markers)])
        ax.text(*np.median(xy[mask], axis=0), label, ha='center', va='center',
                bbox=dict(boxstyle='round,pad=.2', fc='white', ec='#ccd5d9', alpha=.9))
    ax.set(title='Leiden  /  selected cells', xlabel='UMAP 1', ylabel='UMAP 2')
    finish_plot(out, 'subclusters', fig)
    write_table(out, 'subcluster_summary', pd.DataFrame(rows, columns=['subcluster','n_cells','A','B','detection_markers']))
    warnings.append('相对其余细胞检出率差最大的基因仅作亚群复核线索，不能单独确定细胞亚型。')
    return dict(tool='subcluster', title='选群重聚类',
                summary=f'{a.n_obs:,} 个细胞合并重聚类，Leiden 分辨率 {p["resolution"]}，得到 {len(tags)} 个亚群。',
                columns=['亚群','总数','A','B','检出率差靠前基因'], rows=sorted(rows, key=lambda r: -r[1])[:20])


def pseudotime(out, a, p, warnings):
    import scanpy as sc
    pcs = a.obsm['X_pca']
    root_choice = p.get('dpt_root', -1)
    clusters = a.obs.source_cluster.astype(str).to_numpy()
    candidates = a.obs.group.to_numpy() == 'A'
    if root_choice >= 0:
        candidates &= clusters == str(root_choice)
    pool = np.flatnonzero(candidates)
    if not len(pool):
        raise InputError('指定的起点簇不在目标群 A 内，不能据此计算拟时序。')
    centre = pcs[pool].mean(axis=0)
    root = int(pool[np.argmin(np.linalg.norm(pcs[pool]-centre, axis=1))])
    source_cluster = str(clusters[root])
    total_components, components = sparse.csgraph.connected_components(a.obsp['connectivities'], directed=False)
    ids = np.flatnonzero(components == components[root])
    t = np.full(a.n_obs, np.nan)
    if len(ids)<5:
        raise InputError(f'起点仅与 {len(ids)} 个细胞同处一个连通分量，无法稳定估计 DPT。请核对起点、邻居数或选群。')
    reachable = a[ids].copy()
    reachable.uns['iroot'] = int(np.flatnonzero(ids == root)[0])
    dims = min(15, len(ids)-1)
    sc.tl.diffmap(reachable, n_comps=dims, random_state=p['seed'])
    sc.tl.dpt(reachable, n_dcs=min(10, dims))
    t[ids] = reachable.obs.dpt_pseudotime.to_numpy()
    t[~np.isfinite(t)] = np.nan
    if not np.isfinite(t[root]) or np.isfinite(t).sum()<2 or np.nanmax(t)<=np.nanmin(t):
        raise InputError('起点所在分量缺少可分辨的拟时序信号，请核对选群、起点与邻居图。')
    cells = a.obs.copy()
    xy = a.obsm['X_umap']
    cells['umap_1'], cells['umap_2'] = xy.T
    cells['root'] = np.arange(len(t)) == root
    cells['root_candidate'] = candidates
    cells['component'] = components
    cells['reachable'] = components == components[root]
    cells['dpt'] = t
    write_table(out, 'dpt', cells.rename_axis('cell_id').reset_index())
    fig, ax = plt.subplots(figsize=(7, 5))
    known = np.isfinite(t)
    ax.scatter(*xy[~known].T, s=6, c='#cdd2d7')
    scale = ax.scatter(*xy[known].T, c=t[known], cmap='viridis', vmin=0, vmax=1, s=7)
    ax.scatter(*xy[root], marker='*', c='#e4573b', s=140, edgecolors='white', label=f'Root / Leiden {source_cluster}')
    fig.colorbar(scale, ax=ax, label='Diffusion pseudotime')
    ax.set(title='Diffusion pseudotime  /  exploratory', xlabel='UMAP 1', ylabel='UMAP 2')
    ax.legend(frameon=False)
    finish_plot(out, 'dpt', fig)
    rows = []
    for (label, cid), group in cells.groupby(['group','source_cluster'], observed=True):
        valid = group.dpt.dropna()
        rows.append([str(label),str(cid),len(group),len(valid),round(float(valid.median()),4) if len(valid) else '—'])
    rows.sort(key=lambda row:row[-1] if row[-1]!='—' else float('inf'))
    pool_label = 'A 群全部细胞' if root_choice<0 else f'A 群内原始 Leiden 簇 {source_cluster}'
    if not known.all():
        warnings.append(f'{int((~known).sum())} 个细胞与根不连通或无有效 DPT，已留空。请检查群体及邻居图。')
    if 'sample_id' in cells and cells.sample_id.nunique()>1:
        warnings.append('本次拟时序合并了多个样本，请按 sample_id 检查样本来源与轨迹位置是否混杂。')
    warnings.append(f'DPT 从{pool_label}中选择离其主成分质心最近的细胞。须独立验证起点与谱系连续性，拟时序不代表真实时间或转化方向。')
    info = dict(root_cluster=source_cluster, root_policy='cluster' if root_choice>=0 else 'automatic',
                root_candidates=len(pool), components=int(total_components), reachable_cells=len(ids),
                total_cells=len(t), valid_cells=int(known.sum()), n_dcs=min(10,dims))
    return dict(tool='dpt', title='扩散拟时序', trajectory=info,
                summary=f'起点来自原始簇 {source_cluster}，{int(known.sum()):,}/{len(t):,} 个细胞有有效拟时序。共 {total_components} 个连通分量。',
                columns=['组','原始簇','细胞数','有效数','DPT 中位数'], rows=rows)


def run(request):
    if request.get('scope')=='pseudobulk':
        import importlib.util
        spec=importlib.util.spec_from_file_location('pseudobulk_worker',Path(__file__).with_name('pseudobulk_worker.py'))
        worker=importlib.util.module_from_spec(spec)
        spec.loader.exec_module(worker)
        return worker.run(request,sys.modules[__name__])
    tools = set(request['tools'])
    groups = request['groups']
    if not tools or tools - {'de', 'ora', 'lr', 'subcluster', 'dpt'}:
        raise InputError('未识别的分析工具。')
    scope = request.get('scope')
    network = scope in ('all', 'multi', 'focus')
    if network and (tools != {'lr'} or len(groups) < 2):
        raise InputError('多群互作需单独运行，并选择至少两个细胞群。')
    if not network and (len(groups) not in (1, 2) or (len(groups) == 1 and tools - {'subcluster','dpt'})):
        raise InputError('拟时序和重聚类可单选。差异表达、功能富集和双向互作需要两群。')
    p = validate_params(request['params'])
    if 'dpt' in tools and p['dpt_root'] >= 0 and str(p['dpt_root']) not in {str(c) for c in groups[0]['clusters']}:
        raise InputError('拟时序起点须属于目标群 A 的原始 Leiden 簇。')
    out = Path(request['out'])
    resources = Path(request['resources'])
    out.mkdir(exist_ok=True, parents=True)
    if any(out.iterdir()):
        raise InputError('分析输出目录非空，请为本次分析分配独立目录。')
    results, warnings = [], []

    def progress(tool, detail):
        temp = out / 'progress.tmp'
        temp.write_text(json.dumps(dict(tool=tool, detail=detail), ensure_ascii=False), encoding='utf8')
        temp.replace(out / 'progress.json')

    progress(request['tools'][0], '读取原始计数、核对选群并归一化。')
    if network:
        result = atlas(request['source'], out, resources, groups, scope, p, warnings, progress)
        return dict(ok=True, results=[result], warnings=warnings)
    x, genes, obs = load_counts(request['source'], groups)
    labels = obs.group.to_numpy()
    if any(g.get('subcluster') is not None for g in groups):
        frame=obs.groupby(['group','source_cluster']+(['sample_id'] if 'sample_id' in obs else []),
                          observed=True,sort=True).size().reset_index(name='n_cells')
        frame.insert(1,'selected_group',frame['group'].map(dict(zip('AB',[g['name'] for g in groups]))))
        write_table(out, 'selection_counts', frame)
        if 'sample_id' in obs and len(groups)==2:
            ids=[set(obs.loc[obs.group==t,'sample_id']) for t in 'AB']
            common=ids[0] & ids[1]
            if not common:
                warnings.append('两亚簇没有共同样本，表达差异可能由样本来源造成，不能归因于亚簇。')
            elif len(ids[0] | ids[1]) > 1:
                warnings.append(f'A、B 两群分别来自 {len(ids[0])} 和 {len(ids[1])} 个样本，其中 {len(common)} 个样本同时包含两群。请核对各样本占比。')
    if {'subcluster', 'dpt'} & tools and len(labels) < 20:
        raise InputError('重聚类与拟时序需要合计至少 20 个细胞。')
    if {'de', 'ora', 'lr'} & tools:
        m = metrics(x, genes, labels)
    if {'de', 'ora'} & tools:
        progress('de', '分块计算两组检出率、差异表达和多重检验校正。')
        df, result = compare(out, x, m, labels, p, warnings)
        results.append(result)
    if 'ora' in tools:
        progress('ora', '按两组分别筛查 Reactome 人类通路。')
        results.append(enrichment(out, resources, df, p, warnings))
    if 'lr' in tools:
        progress('lr', '核查两个方向的配体和受体检出率。')
        results.append(pairs(out, resources, m, p, warnings))
    if {'subcluster', 'dpt'} & tools:
        progress('subcluster' if 'subcluster' in tools else 'dpt', '重建选群高变基因、主成分、邻居图与 UMAP。')
        a = make_graph(x, genes, obs, p, warnings)
        if 'subcluster' in tools:
            progress('subcluster', '计算 Leiden 亚群与各群的检出率差异。')
            results.append(subset_clusters(out, a, x, genes, p, warnings))
        if 'dpt' in tools:
            progress('dpt', '核查邻居图连通性并从所选起点计算扩散拟时序。')
            results.append(pseudotime(out, a, p, warnings))
    return dict(ok=True, results=results, warnings=warnings)


def main():
    try:
        with contextlib.redirect_stdout(sys.stderr):
            response = run(json.loads(sys.stdin.buffer.read().decode('utf-8-sig')))
        message = json.dumps(response, ensure_ascii=False, allow_nan=False, separators=(',', ':'))
    except InputError as exc:
        message = json.dumps(dict(ok=False, detail=str(exc)), ensure_ascii=False)
    except Exception as exc:
        import traceback
        traceback.print_exc(file=sys.stderr)
        message = json.dumps(dict(ok=False, detail=f'本机分析失败（{type(exc).__name__}），请检查归档、参考库与选群。'), ensure_ascii=False)
    sys.stdout.buffer.write(message.encode('utf8'))


if __name__ == '__main__':
    main()
