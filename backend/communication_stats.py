"""Additional LR statistics for a disjoint, validated atlas selection.

The renderer keeps the CP10K screening graph separate from these results.
No engine selection is inferred from availability. Optional engines never
download databases or silently fall back to a different statistic.
"""
from __future__ import annotations

import importlib.metadata
import inspect
from contextlib import contextmanager
from types import SimpleNamespace
import os
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile

import anndata as ad
import h5py
import numpy as np
import pandas as pd
from scipy import io, sparse
from scipy.stats import false_discovery_control


ENGINES = {1: '本机 · 分层置换', 2: 'LIANA+ · CellPhoneDB', 3: 'CellChat · triMean'}
FIELDS = ['source', 'target', 'ligand', 'receptor', 'score', 'engine_p']


def _read(source, labels, resource_genes, full):
    """Normalize by *whole library* before selecting LR genes. Preserve row order."""
    selected = labels >= 0
    if selected.sum() > (15000 if full else 100000):
        raise ValueError('当前统计模式超出桌面细胞容量，请缩小选群或只运行共表达筛查。')
    with h5py.File(source, 'r') as h:
        obs = ad.io.read_elem(h['obs'])
        var = ad.io.read_elem(h['var'])
        if len(obs) != len(labels):
            raise ValueError('统计计算时归档细胞数已变化，请重新选群。')
        if 'sample_id' in obs:
            sample = obs.loc[selected, 'sample_id'].astype('string').str.strip()
            if sample.isna().any() or sample.eq('').any():
                raise ValueError('样本编号有缺失，无法确定置换分层。请补全 sample_id。')
            blocks = pd.factorize(sample, sort=False)[0]
        else:
            blocks = np.zeros(selected.sum(), dtype=int)
        if blocks.max() >= 128:
            raise ValueError('单次最多支持 128 个样本，请核对 sample_id 是否误填为单细胞编号。')
        names = [v.strip().upper() for v in var.get('gene_symbol', var.index).astype(str)]
        genes = np.unique(names) if full else resource_genes
        columns = pd.Index(genes).get_indexer(names)
        relevant = np.flatnonzero(columns >= 0)
        mapping = sparse.csr_matrix((np.ones(len(relevant)), (relevant, columns[relevant])),
                                    shape=(len(names), len(genes)))
        data = h['layers/counts']
        if isinstance(data, h5py.Group):
            data = ad.io.sparse_dataset(data)
        parts, nnz = [], 0
        step = max(1, min(1024, 4_000_000 // max(len(names), 1)))
        for start in range(0, len(labels), step):
            keep = selected[start:start+step]
            if not keep.any():
                continue
            raw = sparse.csr_matrix(data[start:start+step], dtype=np.float64)[keep]
            library = np.asarray(raw.sum(axis=1)).ravel()
            if (library <= 0).any() or not np.isfinite(library).all() or (raw.data < 0).any():
                raise ValueError('统计计算要求有效非负原始计数及非空细胞。')
            part = (raw @ mapping).tocsr()
            part.sum_duplicates()
            part.eliminate_zeros()
            part.data *= np.repeat(1e4 / library, np.diff(part.indptr))
            nnz += part.nnz
            if nnz > 15_000_000:
                raise ValueError('统计矩阵超过桌面内存预算，请减少细胞数或切换到共表达筛查。')
            parts.append(part)
    x = sparse.vstack(parts, format='csr')
    present = x.getnnz(axis=0) > 0
    return x[:, present], genes[present], blocks, 'sample_id' in obs


def _reduce(x, groups, n):
    design = sparse.csr_matrix((np.ones(len(groups)), (groups, np.arange(len(groups)))),
                               shape=(n, len(groups)))
    size = np.bincount(groups, minlength=n)
    denom = size.clip(1)[:, None]
    binary = x.copy()
    binary.data.fill(1)
    return (design @ x).toarray() / denom, (design @ binary).toarray() / denom, size


def _select(x, labels, n, pairs, directions, p):
    """Return eligible direction/pair indices after an explicit bilateral gate."""
    mean, pct, size = _reduce(x, labels, n)
    ok = (pct > 0) & (pct >= p['min_pct'])
    rows, summaries = [], []
    left, right = pairs.T
    for s, t in directions:
        enough = min(size[s], size[t]) >= p['lr_min_cells']
        if not enough:
            summaries.append([s, t, size[s], size[t], False, None, None])
            continue
        loc = np.flatnonzero(ok[s, left] & ok[t, right])
        score = np.sqrt(mean[s, left[loc]] * mean[t, right[loc]]).sum()
        summaries.append([s, t, size[s], size[t], True, len(loc), score])
        if len(loc):
            rows.append(np.column_stack([np.full(len(loc), s), np.full(len(loc), t), loc]))
    chosen = np.vstack(rows) if rows else np.empty((0, 3), dtype=np.int64)
    return chosen, mean, summaries


def _native(x, labels, blocks, chosen, mean, genes, pairs, p, progress):
    if not len(chosen):
        return pd.DataFrame(columns=FIELDS)
    s, t, ix = chosen.T
    l, r = pairs[ix].T
    # Constant group sizes allow use of the product in place of the geometric mean.
    observed = mean[s, l] * mean[t, r]
    selected, inv = np.unique(np.r_[l, r], return_inverse=True)
    li, ri = np.split(inv, 2)
    n = len(mean)
    size = np.bincount(labels, minlength=n)
    values = x[:, selected]
    nperm = p['lr_perms']
    max_perms = 8_000_000_000 // (values.nnz + len(observed) + len(labels))
    if nperm > max_perms:
        raise ValueError(f'置换规模超过桌面预算。本次最多支持 {max_perms} 次，请调整置换次数或减少选群。')
    strata = [np.flatnonzero(blocks == b) for b in np.unique(blocks)]
    rng = np.random.default_rng(p['seed'])
    exceed = np.zeros(len(observed), dtype=np.int64)
    shuffled = labels.copy()
    unit, index = np.ones(len(labels)), np.arange(len(labels))
    for step in range(1, nperm + 1):
        for idx in strata:
            shuffled[idx] = rng.permutation(labels[idx])
        reducer = sparse.csr_matrix((unit, (shuffled, index)), shape=(n, len(index)))
        null = (reducer @ values).toarray() / size[:, None]
        # Floating-point ties count against rejecting the null.
        exceed += null[s, li] * null[t, ri] >= observed * (1.0 - 1e-12)
        if step % max(1, nperm // 10) == 0 or step == nperm:
            progress('lr', f'样本内置换 {step} / {nperm}，保留各群细胞数。')
    return pd.DataFrame(dict(source=s, target=t, ligand=genes[l], receptor=genes[r],
                             score=np.sqrt(observed), engine_p=exceed / nperm))


@contextmanager
def _liana_compat(version):
    # LIANA 1.6 passes the now-removed dtype= argument to sc.AnnData in
    # _pre. Only replace its local Scanpy reference in this dedicated worker.
    if 'dtype' in inspect.signature(ad.AnnData).parameters or not version.startswith('1.6.'):
        yield
        return
    from liana.method._pipe_utils import _pre
    old = _pre.sc

    def construct(*, X, dtype=None, **kwargs):
        return ad.AnnData(X=X.astype(dtype, copy=False) if dtype else X, **kwargs)

    _pre.sc = SimpleNamespace(**{**vars(old), 'AnnData': construct})
    try:
        yield
    finally:
        _pre.sc = old


def _liana(x, labels, genes, pairs, chosen, directions, p):
    try:
        import liana as li
        version = importlib.metadata.version('liana')
    except Exception:
        raise ValueError('当前计算环境缺少可用的 LIANA+。请安装兼容依赖，或手动选择本机分层置换。') from None
    if not len(chosen):
        return pd.DataFrame(columns=FIELDS), version
    # Restrict the prior to pairs that passed somewhere. LIANA computes its own
    # bilateral expression filter. BH still includes the original full family.
    resource = pd.DataFrame(genes[pairs[np.unique(chosen[:, 2])]], columns=['ligand', 'receptor'])
    if len(directions) * len(resource) > 500000:
        raise ValueError('LIANA+ 方向与配对组合超过 50 万项。请缩小选群范围或使用本机分层置换。')
    max_perms = 32_000_000 // (len(np.unique(labels)) * x.shape[1] + 2 * len(chosen))
    if p['lr_perms'] > max_perms:
        raise ValueError(f'LIANA+ 置换张量过大。本次最多支持 {max_perms} 次，请调整置换次数、减少选群或使用本机分层置换。')
    obs = pd.DataFrame({'group': pd.Categorical([f'G{i}' for i in labels])},
                       index=[f'cell{i}' for i in range(len(labels))])
    adata = ad.AnnData(X=x.log1p().astype('float32'), obs=obs, var=pd.DataFrame(index=genes))
    allowed = pd.DataFrame([(f'G{s}', f'G{t}') for s, t in directions], columns=['source', 'target'])
    try:
        with _liana_compat(version):
            result = li.mt.cellphonedb(adata, groupby='group', resource=resource, resource_name=None,
                                       groupby_pairs=allowed, use_raw=False, expr_prop=max(1e-12, p['min_pct']),
                                       min_cells=p['lr_min_cells'], seed=p['seed'], n_perms=p['lr_perms'],
                                       n_jobs=1, inplace=False, verbose=False)
        result = result.drop(columns=['ligand','receptor'], errors='ignore')
        result = result.rename(columns={'ligand_complex': 'ligand', 'receptor_complex': 'receptor',
                                        'lr_means': 'score', 'cellphone_pvals': 'engine_p'})
        result = result.loc[:, FIELDS].copy()
        for col in ('source', 'target'):
            result[col] = result[col].astype(str).str.removeprefix('G').astype(int)
    except Exception as exc:
        raise ValueError(f'LIANA+ {version} 计算未完成（{type(exc).__name__}），请核对版本、选群及双侧检出率。') from None
    return result, version


def _run_child(command, root, timeout):
    """Own the R process tree even if Windows cancels the worker mid-run."""
    options = dict(cwd=root, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
    if os.name != 'nt':
        return subprocess.run(command, stdin=subprocess.DEVNULL, timeout=timeout, **options).returncode

    import ctypes as c
    from ctypes.wintypes import BOOL, DWORD, HANDLE

    class BasicLimits(c.Structure):
        _fields_ = [('times', c.c_int64 * 2), ('flags', DWORD),
                    ('working_sets', c.c_size_t * 2), ('process_limit', DWORD),
                    ('affinity', c.c_size_t), ('priority', DWORD), ('scheduling', DWORD)]

    class ExtendedLimits(c.Structure):
        _fields_ = [('basic', BasicLimits), ('io', c.c_uint64 * 6),
                    ('memory_limits', c.c_size_t * 4)]

    kernel = c.WinDLL('kernel32', use_last_error=True)
    create = kernel.CreateJobObjectW
    create.argtypes, create.restype = (c.c_void_p, c.c_wchar_p), HANDLE
    set_info = kernel.SetInformationJobObject
    set_info.argtypes, set_info.restype = (HANDLE, c.c_int, c.c_void_p, DWORD), BOOL
    assign = kernel.AssignProcessToJobObject
    assign.argtypes, assign.restype = (HANDLE, HANDLE), BOOL
    close = kernel.CloseHandle
    close.argtypes, close.restype = (HANDLE,), BOOL
    info = ExtendedLimits()
    info.basic.flags = 0x2000  # JOB_OBJECT_LIMIT_KILL_ON_JOB_CLOSE
    job = create(None, None)
    if not job:
        raise c.WinError(c.get_last_error())
    # The interpreter blocks on a pipe until assigned. Rscript can launch its
    # own interpreter immediately, so attaching after starting R would race.
    gate = ("import sys,subprocess; "
            "sys.exit(subprocess.call(sys.argv[1:], stdin=subprocess.DEVNULL,"
            "creationflags=subprocess.CREATE_NO_WINDOW) if sys.stdin.buffer.read(1)==b'1' else 1)")
    child = None
    try:
        if not set_info(job, 9, c.byref(info), c.sizeof(info)):  # JobObjectExtendedLimitInformation
            raise c.WinError(c.get_last_error())
        child = subprocess.Popen([sys.executable, '-I', '-B', '-c', gate, *command],
                                 stdin=subprocess.PIPE, creationflags=subprocess.CREATE_NO_WINDOW,
                                 **options)
        if not assign(job, int(child._handle)):
            raise c.WinError(c.get_last_error())
        child.communicate(b'1', timeout=timeout)
        return child.returncode
    finally:
        close(job)
        if child is not None:
            if not child.stdin.closed:
                child.stdin.close()
            child.wait(timeout=10)


def _cellchat(x, labels, genes, directions, p, out):
    path = os.environ.get('BIOHARNESS_RSCRIPT') or shutil.which('Rscript')
    if not path or not Path(path).is_absolute() or not Path(path).is_file():
        raise ValueError('找不到 Rscript，请设置 BIOHARNESS_RSCRIPT 并安装 CellChat 1.6.1 或 2.x。')
    max_perms = min(6000 // len(np.unique(labels)), 4_000_000 // len(labels))
    if p['lr_perms'] > max_perms:
        raise ValueError(f'CellChat 超出桌面内存预算。本次最多支持 {max_perms} 次，请调整置换次数或减少选群。')
    script = Path(__file__).with_name('communication_cellchat.R')
    # Parent cleans its managed transaction directory even on forced cancellation.
    with tempfile.TemporaryDirectory(dir=out, prefix='bh-lr-') as root:
        temp = Path(root)
        io.mmwrite(temp/'data.mtx', x.log1p().T, symmetry='general')
        pd.DataFrame({'gene': genes}).to_csv(temp/'genes.csv', index=False)
        np.savetxt(temp/'groups.txt', labels, fmt='%d')
        np.savetxt(temp/'directions.txt', directions, fmt='%d')
        try:
            status = _run_child([path, '--vanilla', str(script.resolve()), str(p['lr_perms']),
                                 str(p['seed']), str(p['min_pct'])], root, timeout=1000)
        except subprocess.TimeoutExpired:
            raise ValueError('CellChat 达到计算时间上限，请减少选群或置换次数。') from None
        except OSError:
            raise ValueError('无法建立可取消的 R 任务，请检查本机 Rscript 路径和进程限制。') from None
        if status == 12:
            raise ValueError('CellChat 未找到可测试的信号配对，请核对人类基因符号和细胞群。')
        if status != 0:
            raise ValueError('CellChat 未完成，请确认 Rscript 可加载 CellChat 1.6.1 或 2.x、Matrix 及其依赖。')
        info = (temp/'meta.txt').read_text().splitlines()
        frame = pd.read_csv(temp/'stats.csv', keep_default_na=False)
    return frame, info[0], int(info[1]) * len(directions)


def _write(frame, filename):
    frame = frame.copy()
    for key in frame.select_dtypes(include=['object', 'string', 'category']):
        values = frame[key].astype('string')
        frame[key] = values.mask(values.str.match(r'^\s*[+=@-]', na=False), "'" + values)
    frame.to_csv(filename, index=False, encoding='utf-8-sig')


def analyze(source, out, nodes, labels, candidates, edges, p, warnings, progress, design=None):
    engine, permutations = int(p['lr_engine']), int(p['lr_perms'])
    if engine not in ENGINES or not 19 <= permutations <= 9999:
        raise ValueError('统计引擎无效或置换次数不在 19 至 9999 之间。')
    if design is not None:
        raise ValueError('独立样本比较请在跨任务比较中指定设计。')
    p = {**p, 'lr_perms': permutations, 'seed': int(p['seed'])}
    progress('lr', '检查统计引擎、样本分层与置换规模。')
    labels = np.asarray(labels, dtype=np.int32)
    directions = [(int(e['source']), int(e['target'])) for e in edges]
    pairs = np.asarray(candidates)
    x, genes, blocks, explicit = _read(source, labels, np.unique(pairs), engine == 3)
    labels = labels[labels >= 0]
    n = len(nodes)
    ns = int(blocks.max()) + 1
    if ns > 1 and engine != 1:
        raise ValueError('LIANA+ 和 CellChat 这里不支持按样本限制置换。请逐样本运行或选择本机分层置换。')
    indexes = pd.Index(genes).get_indexer(pairs.ravel()).reshape(-1, 2)
    indexes = indexes[(indexes >= 0).all(axis=1)]
    family = len(indexes) * len(directions)
    chosen, means, summaries = _select(x, labels, n, indexes, directions, p)
    if len(chosen) > 500000:
        raise ValueError('需检验的配对超过 50 万，请缩小群体范围或提高检出率阈值。')
    samples = []
    if ns == 1:
        samples = [['S001', *row] for row in summaries]
    else:
        # Only test pooled results with same-sample support for this pair and
        # direction. The family is unchanged, even when a row is dropped.
        support = np.zeros((n, n, len(indexes)), dtype=bool)
        for j in range(ns):
            use = blocks == j
            hits, _, rows = _select(x[use], labels[use], n, indexes, directions, p)
            samples.extend([[f'S{j+1:03d}', *r] for r in rows])
            support[tuple(hits.T)] = True
        chosen = chosen[support[tuple(chosen.T)]]
        warnings.append('本机按 sample_id 分层置换，仅检验至少一个样本内双侧均达标的配对。汇总检验不代表供体间可重复。')
    _write(pd.DataFrame(samples, columns=['sample','source','target','source_cells','target_cells',
                                         'eligible','candidate_count','candidate_score']), out/'lr_samples.csv')
    progress('lr', f'{ENGINES[engine]} · 请求 {permutations} 次置换。')
    if engine == 1:
        frame = _native(x, labels, blocks, chosen, means, genes, indexes, p, progress)
        version = '1.0'
    elif engine == 2:
        frame, version = _liana(x, labels, genes, indexes, chosen, directions, p)
        warnings.append('LIANA+ 使用本地 connectomeDB2020 和 CellPhoneDB 方法。统计量基于 log1p(CP10K)，与共表达图分值不同。')
    else:
        frame, version, family = _cellchat(x, labels, genes, directions, p, out)
        warnings.append('CellChat 统计使用人类 CellChatDB、过表达预筛和 triMean，检出率参数用于基因预筛。结果与共表达图不逐对对应。原引擎按严格大于计数，平局多时需谨慎。')
    raw = frame['engine_p'].to_numpy(dtype=float)
    scores = frame['score'].to_numpy(dtype=float)
    if (not np.isfinite(raw).all() or (raw < 0).any() or (raw > 1).any()
            or not np.isfinite(scores).all() or (scores < 0).any() or len(raw) > family
            or not set(zip(frame.source, frame.target)) <= set(directions)):
        raise ValueError('统计引擎返回非法分数、方向或概率，结果未采纳。')
    # Preserve original output, then apply a nonzero empirical p and one BH
    # correction across all requested directions, counting excluded rows as 1.
    pv = (raw * permutations + 1) / (permutations + 1)
    frame['p_value'] = pv
    frame['p_adj'] = false_discovery_control(np.pad(pv, (0, family-len(pv)),
                                                    constant_values=1), method='bh')[:len(pv)] if len(pv) else pv
    frame['passed'] = frame.p_adj.le(p['fdr']) & (scores > 0)
    frame = frame.sort_values(['p_adj','p_value','score'], ascending=[True, True, False])
    _write(frame, out/'lr_stats.csv')
    counts = frame[frame.passed].groupby(['source','target'], observed=True).size().to_dict()
    signals = [dict(source=s, target=t, count=int(counts.get((s,t), 0))) for s,t in directions]
    rows = [[nodes[r.source]['name'], nodes[r.target]['name'], r.ligand, r.receptor,
             f'{r.score:.4g}', f'{r.p_value:.4g}', f'{r.p_adj:.4g}']
            for r in frame.head(20).itertuples()]
    discoveries = int(frame.passed.sum())
    minimum = 1 / (permutations + 1)
    at_floor = int((frame.passed & frame.engine_p.eq(0)).sum())
    if at_floor:
        warnings.append(f'达标配对中有 {at_floor:,} 项位于置换下限 P = {minimum:.4g}。无法依此区分强弱，请复核分数和独立样本。')
    if not len(frame):
        warnings.append('没有配对达到当前统计条件。请先核对人类基因符号、样本和细胞群覆盖。')
    elif minimum * family > p['fdr'] * len(frame):
        lower = int(np.ceil(family / (p['fdr'] * len(frame)))) - 1
        warnings.append(f'当前分辨率不足以通过全局 BH 阈值。按本轮规模至少需要 {lower} 次置换才有可能达标。')
    warnings.append('检验的是细胞标签与配体受体分数的关联。聚类和注释基于同一表达数据，校正结果仅供探索，不能视为独立样本证据。')
    sample_summary = (f'{ns} 个 sample_id，按所选细胞首次出现顺序编号。' if explicit
                      else '缺少 sample_id，按一个置换层计算；请核实归档是否仅含一个样本。')
    return dict(engine=ENGINES[engine], version=version, tests=len(frame), family_size=family,
                permutations=permutations, discoveries=discoveries, minimum_p=minimum, at_floor=at_floor, signals=signals,
                sample_count=ns, sample_summary=sample_summary, contrast_columns=[], contrast_rows=[],
                summary=f'检验 {len(frame):,} 个方向配对，按 {family:,} 项校正，BH ≤ {p["fdr"]:g} 的有 {discoveries:,} 个。',
                columns=['发送群','接收群','配体','受体','统计量','置换 P','BH 校正'], rows=rows)
