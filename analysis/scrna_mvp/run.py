"""Run RNA QC and clustering and write a reviewable result directory."""

import argparse
import csv
import gzip
import hashlib
import json
import os
from importlib.metadata import version
from pathlib import Path
import sys
import time

for name in ('OPENBLAS_NUM_THREADS', 'OMP_NUM_THREADS', 'MKL_NUM_THREADS', 'NUMBA_NUM_THREADS'):
    os.environ[name] = os.environ.get('SCRNA_THREADS', '2')

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import psutil
import scanpy as sc
from scipy import sparse
from scipy.io import mmread
from threadpoolctl import threadpool_limits

from report import write_report
from multisample import prepare_joint, read_manifest


ANNOTATION_PROFILES = ('pbmc', 'exploratory')
MARKER_EVIDENCE_COLUMNS = ('cluster', 'candidate', 'gene', 'gene_available', 'fraction_in',
                           'fraction_out', 'delta', 'supports')


def sha256(path):
    with path.open('rb') as handle:
        return hashlib.file_digest(handle, 'sha256').hexdigest()


def review(audit, stage, status, detail):
    audit['checks'].append({'stage': stage, 'status': status, 'detail': detail})
    print(f'{stage}: {status}', flush=True)


def load_config(path, annotation_profile=None, *, default_profile='pbmc'):
    config = json.loads(path.read_text(encoding='utf-8'))
    if annotation_profile is not None:
        config['annotation_profile'] = annotation_profile
    profile = config.setdefault('annotation_profile', default_profile)
    if profile not in ANNOTATION_PROFILES:
        raise ValueError('注释模式必须为 pbmc 或 exploratory。')
    integer_fields = ('min_genes', 'max_genes', 'min_cells_per_gene', 'n_hvg', 'n_pcs', 'n_neighbors', 'seed')
    fractions = [('max_mt_pct', 100), ('min_qc_retention_fraction', 1)]
    if profile == 'pbmc':
        integer_fields += ('min_cluster_cells', 'min_marker_hits')
        fractions.extend([('min_marker_pct', 1), ('min_marker_delta', 1), ('min_score_margin', 1)])
    for key in integer_fields:
        if type(config[key]) is not int or config[key] < (0 if key == 'seed' else 1):
            raise ValueError(f'{key} 必须是有效的整数。')
    if config['min_genes'] >= config['max_genes'] or config['n_neighbors'] < 2:
        raise ValueError('请核对基因数范围和近邻数量。')
    config.setdefault('min_qc_retention_fraction', 0.5)
    for key, upper in fractions:
        if not 0 < config[key] <= upper:
            raise ValueError(f'{key} 必须在 (0, {upper}] 内。')
    if not np.isfinite(config['resolution']) or config['resolution'] <= 0:
        raise ValueError('聚类 resolution 必须大于零。')
    if profile == 'exploratory':
        return config
    panel = config['markers']
    if not isinstance(panel, dict) or len(panel) < 2 or 'Unknown' in panel:
        raise ValueError('至少需要两种有明确 marker 的候选细胞类型。')
    for label, genes in panel.items():
        if not isinstance(genes, list) or not all(isinstance(g, str) and g.strip() for g in genes):
            raise ValueError(f'{label} 的 marker 必须是非空基因符号。')
        if len(set(genes)) != len(genes) or len(genes) < config['min_marker_hits']:
            raise ValueError(f'{label} 的 marker 须唯一且达到最少基因数。')
    return config


def _require_one(root, role, names):
    paths = [root / name for name in names if (root / name).is_file()]
    if not paths:
        raise ValueError(f'MEX 目录中缺少{role}（{" 或 ".join(names)}）。')
    if len(paths) > 1:
        raise ValueError(f'MEX 目录有多个{role}（{"、".join(path.name for path in paths)}）。请保留一份。')
    return paths[0]


def _mex_files(root):
    return {
        'matrix': _require_one(root, '矩阵文件', ('matrix.mtx', 'matrix.mtx.gz')),
        'barcodes': _require_one(root, '条形码表', ('barcodes.tsv', 'barcodes.tsv.gz')),
        'features': _require_one(root, '特征表', ('features.tsv', 'features.tsv.gz', 'genes.tsv', 'genes.tsv.gz')),
    }


def _mex_encoding(path):
    with path.open('rb') as stream:
        return 'gzip' if stream.read(2) == b'\x1f\x8b' else 'plain'


def _open_mex(path, mode, **kwargs):
    return gzip.open(path, mode, **kwargs) if _mex_encoding(path) == 'gzip' else path.open(mode, **kwargs)


def _mex_rows(path, columns):
    with _open_mex(path, 'rt', encoding='utf-8-sig', newline='') as source:
        reader = csv.reader(source, delimiter='\t', quoting=csv.QUOTE_NONE)
        rows = []
        for number, row in enumerate(reader, 1):
            if len(row) != columns or any(not item.strip() or item != item.strip() for item in row):
                raise ValueError(f'{path.name} 第 {number} 行应包含 {columns} 个非空字段。')
            rows.append(row)
    return rows


def _mex_dimensions(path):
    with _open_mex(path, 'rb') as source:
        header = source.readline(4096).strip().lower().split()
        if (
            len(header) != 5 or header[:3] != [b'%%matrixmarket', b'matrix', b'coordinate']
            or header[3] not in {b'integer', b'real'} or header[4] != b'general'
        ):
            raise ValueError('MEX 矩阵应为 Matrix Market coordinate general 稀疏矩阵。')
        for line in source:
            line = line.strip()
            if not line or line.startswith(b'%'):
                continue
            try:
                n_features, n_cells, n_entries = map(int, line.split())
            except ValueError as exc:
                raise ValueError('MEX 矩阵的行数、列数或坐标数无效。') from exc
            if n_features <= 0 or n_cells <= 0 or not 0 <= n_entries <= n_features * n_cells:
                raise ValueError('MEX 矩阵的行数、列数或坐标数无效。')
            return n_features, n_cells, n_entries
    raise ValueError('MEX 矩阵没有维度行。')


def _check_raw_counts(values):
    if not np.isfinite(values).all() or (values < 0).any() or (np.floor(values) != values).any():
        raise ValueError('计数必须是有限的非负整数。请提供原始计数矩阵。')


def _load_mex(parts):
    n_features, n_cells, n_entries = _mex_dimensions(parts['matrix'])
    barcodes = [row[0] for row in _mex_rows(parts['barcodes'], 1)]
    with _open_mex(parts['features'], 'rt', encoding='utf-8-sig', newline='') as source:
        n_feature_columns = len(next(csv.reader(source, delimiter='\t', quoting=csv.QUOTE_NONE), []))
    if n_feature_columns not in (1, 2, 3):
        raise ValueError('MEX 特征表应有一列标识符、两列基因信息，或三列包含特征类型的信息。')
    features = _mex_rows(parts['features'], n_feature_columns)
    if len(features) != n_features or len(barcodes) != n_cells:
        raise ValueError(
            f'MEX 矩阵声明 {n_features} 行特征、{n_cells} 列细胞，'
            f'实际有 {len(features)} 条特征和 {len(barcodes)} 条条形码。'
        )
    if len(set(barcodes)) != n_cells:
        raise ValueError('MEX 条形码表包含重复细胞 ID。')
    use = np.ones(n_features, dtype=bool) if n_feature_columns < 3 else np.asarray(
        [row[2] == 'Gene Expression' for row in features], dtype=bool
    )
    genes = [features[i] for i in np.flatnonzero(use)]
    if not genes:
        raise ValueError('MEX 特征表没有 Gene Expression 特征。')
    ids = [row[0] for row in genes]
    if len(set(ids)) != len(ids):
        raise ValueError('MEX 表含有重复的 Gene Expression 特征 ID。')
    with _open_mex(parts['matrix'], 'rb') as source, threadpool_limits(
        limits=int(os.environ.get('SCRNA_THREADS', '2'))
    ):
        try:
            coordinate = mmread(source, spmatrix=True)
        except (ValueError, OverflowError) as exc:
            raise ValueError('MEX 矩阵坐标或计数无效，请核对矩阵完整性。') from exc
    if not sparse.issparse(coordinate) or coordinate.shape != (n_features, n_cells) or coordinate.nnz != n_entries:
        raise ValueError('MEX 矩阵实际维度或坐标数与声明不一致。')
    _check_raw_counts(coordinate.data)
    counts = coordinate.tocsr()
    if counts.nnz != n_entries:
        raise ValueError('MEX 矩阵含有重复的特征及细胞坐标。')
    del coordinate
    counts = (counts if use.all() else counts[use]).T.tocsr()
    var = pd.DataFrame(
        {'gene_ids': ids, 'feature_types': 'Gene Expression'},
        index=pd.Index([row[1] if n_feature_columns > 1 else row[0] for row in genes], dtype=str),
    )
    return sc.AnnData(X=counts, obs=pd.DataFrame(index=pd.Index(barcodes, dtype=str)), var=var), int(n_features), n_feature_columns


def load_counts(matrix):
    n_feature_columns = None
    if matrix.is_file() and matrix.name in {'matrix.mtx', 'matrix.mtx.gz'}:
        matrix = matrix.parent
    if matrix.is_dir():
        parts = _mex_files(matrix)
        adata, n_features, n_feature_columns = _load_mex(parts)
        input_format = '10x MEX'
        counts = adata.X
    elif not matrix.is_file():
        raise ValueError(f'找不到计数输入 {matrix.name}。请核对目录或样本表中的路径。')
    elif matrix.suffix.lower() == '.h5':
        adata = sc.read_10x_h5(matrix, gex_only=True)
        counts = adata.X
        parts, input_format, n_features = {'matrix': matrix}, '10x H5', None
    elif matrix.suffix.lower() == '.h5ad':
        adata = sc.read_h5ad(matrix)
        counts = adata.layers.get('counts', adata.X)
        parts, input_format, n_features = {'matrix': matrix}, 'H5AD', adata.n_vars
    else:
        raise ValueError('请输入 10x H5、带原始计数的 H5AD 或 10x MEX 目录。')
    if not adata.obs_names.is_unique:
        raise ValueError('发现重复细胞 ID。请先核对细胞与文库的对应关系。')
    symbol_key = next((name for name in ('gene_symbol', 'gene_symbols', 'feature_name') if name in adata.var), None)
    symbols = adata.var[symbol_key].astype('string').str.strip() if symbol_key else None
    adata.var['gene_symbol'] = adata.var_names.to_numpy() if symbols is None else symbols.mask(symbols.eq('')).fillna(
        pd.Series(adata.var_names.to_numpy(), index=adata.var_names),
    ).to_numpy()
    duplicate = adata.var_names.duplicated(keep=False)
    if duplicate.any():
        id_key = next((name for name in ('gene_ids', 'gene_id', 'ensembl_id') if name in adata.var), None)
        if id_key is None or not adata.var[id_key].is_unique or adata.var[id_key].isna().any():
            raise ValueError('重复基因符号需要不同且唯一的基因 ID 以保留原始特征。')
        names = adata.var_names.to_numpy(copy=True)
        names[duplicate] = [f'{name}|{gene_id}' for name, gene_id in
                            zip(names[duplicate], adata.var.loc[duplicate, id_key])]
        adata.var_names = names
        if not adata.var_names.is_unique:
            raise ValueError('基因符号与 gene_ids 合并后仍重复。')
    values = counts.data if sparse.issparse(counts) else np.asarray(counts)
    _check_raw_counts(values)
    clean = sc.AnnData(X=sparse.csr_matrix(counts, dtype=np.float32), var=adata.var.copy())
    clean.obs_names = adata.obs_names.copy()
    clean.X.eliminate_zeros()
    if not clean.X.nnz:
        raise ValueError('计数矩阵为空。请检查输入文件。')
    return clean, {
        'input_format': input_format,
        'n_features_total': n_features,
        'duplicate_gene_symbols': int(duplicate.sum()),
        'parts': parts,
        'feature_columns': n_feature_columns,
        'input_encodings': {role: _mex_encoding(path) for role, path in parts.items()} if n_feature_columns else {},
    }


def load_input(sheet):
    rows = read_manifest(sheet)
    if len(rows) != 1:
        raise ValueError('本原型每次接收一条样本记录。')
    row = rows[0]
    adata, input_info = load_counts(Path(row['counts_path']))
    return adata, row, input_info


def input_file_records(parts, include_hashes=False):
    records = []
    for role, part in parts.items():
        record = {'role': role, 'name': part.name, 'bytes': part.stat().st_size}
        if include_hashes:
            record['sha256'] = sha256(part)
        records.append(record)
    return records


def calculate_cell_qc(adata, config):
    adata.var['mt'] = adata.var['gene_symbol'].str.upper().str.startswith('MT-')
    has_mt = bool(adata.var['mt'].any())
    sc.pp.calculate_qc_metrics(adata, qc_vars=['mt'] if has_mt else [], percent_top=None,
                               log1p=False, inplace=True)
    obs = adata.obs
    obs['qc_low_genes'] = obs.n_genes_by_counts < config['min_genes']
    obs['qc_high_genes'] = obs.n_genes_by_counts >= config['max_genes']
    obs['qc_high_mt'] = obs.pct_counts_mt >= config['max_mt_pct'] if has_mt else False
    obs['qc_pass'] = ~obs[['qc_low_genes', 'qc_high_genes', 'qc_high_mt']].any(axis=1)
    return has_mt


def filter_cells(adata, config, out, audit):
    has_mt = calculate_cell_qc(adata, config)
    obs = adata.obs
    obs.to_csv(out / 'qc_cells.tsv', sep='\t', index_label='cell_id')
    audit['n_cells_kept'] = int(obs.qc_pass.sum())
    audit['qc_retention_fraction'] = audit['n_cells_kept'] / adata.n_obs if adata.n_obs else 0.0
    audit['qc_flags'] = {name: int(obs[name].sum()) for name in ('qc_low_genes', 'qc_high_genes', 'qc_high_mt')}
    if audit['n_cells_kept'] < max(config['n_neighbors'] + 1, 20):
        raise ValueError('通过细胞 QC 的细胞过少，无法稳定建立近邻图。')
    adata = adata[obs.qc_pass].copy()
    sc.pp.filter_genes(adata, min_cells=config['min_cells_per_gene'])
    if adata.n_vars < 5:
        raise ValueError('过滤后可用基因过少。')
    audit['n_genes_kept'] = adata.n_vars
    detail = f"{audit['n_cells_input']} 个细胞中保留 {adata.n_obs} 个，过滤后保留 {adata.n_vars} 个基因。"
    low_retention = audit['qc_retention_fraction'] < config['min_qc_retention_fraction']
    if low_retention:
        detail += (f" 实际保留率 {audit['qc_retention_fraction']:.1%} 低于本项目的审查触发值 "
                   f"{config['min_qc_retention_fraction']:.0%}。请检查各项过滤原因及样本适用性。")
    if not has_mt:
        detail += ' 缺少可识别的 MT- 基因，线粒体比例待核查。'
    review(audit, '样本质控', 'WARN' if low_retention or not has_mt else 'PASS', detail)
    return adata


def build_neighbors(adata, n_neighbors, seed):
    transformer = None
    if adata.n_obs >= 8192:
        from pynndescent import PyNNDescentTransformer

        class MatrixGraphTransformer(PyNNDescentTransformer):
            def fit_transform(self, X, y=None, **fit_params):
                self.fit(X, compress_index=False)
                indices, distances = self.index_.neighbor_graph
                self.index_.compress_index()
                rows = np.arange(X.shape[0], dtype=indices.dtype)[:, None]
                other = np.argsort(indices == rows, axis=1, kind='stable')[:, :self.n_neighbors - 1]
                indices = np.column_stack((rows, np.take_along_axis(indices, other, axis=1)))
                distances = np.column_stack((np.zeros(X.shape[0], dtype=np.float32),
                                             np.take_along_axis(distances, other, axis=1)))
                if (indices < 0).any() or not np.isfinite(distances).all():
                    raise ValueError('未能为所有细胞找到有效近邻，请检查 PCA 输入。')
                # Scanpy 1.11 expects a CSR matrix and UMAP needs contiguous rows.
                # Exactly k ordered entries with self first avoids Scanpy slicing a strided view.
                indptr = np.arange(0, indices.size + 1, self.n_neighbors)
                return sparse.csr_matrix((distances.ravel(), indices.ravel(), indptr), shape=(X.shape[0],) * 2)

        # Use the same approximation settings as Scanpy's automatic large-data path.
        transformer = MatrixGraphTransformer(
            n_neighbors=n_neighbors, metric='euclidean', random_state=seed, n_jobs=sc.settings.n_jobs,
            n_trees=min(64, 5 + round(adata.n_obs ** 0.5 / 20)),
            n_iters=max(5, round(np.log2(adata.n_obs))),
        )
    sc.pp.neighbors(adata, n_neighbors=n_neighbors, use_rep='X_pca', random_state=seed, transformer=transformer)


def cluster(adata, config):
    adata.layers['counts'] = adata.X.copy()
    sc.pp.normalize_total(adata, target_sum=10000)
    sc.pp.log1p(adata)
    sc.pp.highly_variable_genes(adata, flavor='seurat', n_top_genes=min(config['n_hvg'], adata.n_vars))
    pcs = min(config['n_pcs'], int(adata.var.highly_variable.sum()) - 1, adata.n_obs - 1)
    if pcs < 2:
        raise ValueError('有效高变基因太少，无法进行 PCA。')
    sc.pp.pca(adata, mask_var='highly_variable', n_comps=pcs, random_state=config['seed'])
    build_neighbors(adata, config['n_neighbors'], config['seed'])
    sc.tl.leiden(adata, key_added='cluster', resolution=config['resolution'],
                 random_state=config['seed'], flavor='igraph', n_iterations=2, directed=False)
    sc.tl.umap(adata, random_state=config['seed'])


def annotate(adata, config):
    if config.get('annotation_profile', 'pbmc') == 'exploratory':
        adata.obs['cell_type'] = pd.Categorical.from_codes(np.zeros(adata.n_obs, dtype=np.int8), ['Unknown'])
        labels = [
            {'cluster': group, 'cell_type': 'Unknown', 'n_cells': int(count), 'markers': '',
             'candidate': '', 'second_candidate': '', 'score': None, 'margin': None,
             'reason': 'annotation_disabled_needs_reference'}
            for group, count in adata.obs['cluster'].value_counts(sort=False).items()
        ]
        return labels, pd.DataFrame(columns=MARKER_EVIDENCE_COLUMNS)

    panel = config['markers']
    markers = sorted(set(gene for genes in panel.values() for gene in genes) & set(adata.var_names))
    present = pd.DataFrame((adata[:, markers].X > 0).toarray(), columns=markers)
    clusters = adata.obs.cluster.astype(str).to_numpy()
    feature_rows = []
    labels = []
    for group in adata.obs.cluster.cat.categories:
        group_cells = clusters == group
        n_cells = int(group_cells.sum())
        inside = present[group_cells].mean()
        outside = present[~group_cells].mean().fillna(0)
        ranked = []
        for cell_type, genes in panel.items():
            frac = inside.reindex(genes)
            delta = frac - outside.reindex(genes)
            evidence = (frac >= config['min_marker_pct']) & (delta >= config['min_marker_delta'])
            supported = list(evidence[evidence].index)
            score = float(delta.clip(lower=0).fillna(0).mean())
            ranked.append((score, cell_type, supported))
            for gene in genes:
                feature_rows.append({'cluster': group, 'candidate': cell_type, 'gene': gene,
                                     'gene_available': gene in present.columns,
                                     'fraction_in': frac[gene], 'fraction_out': outside.get(gene),
                                     'delta': delta[gene], 'supports': bool(evidence[gene])})
        ranked.sort(key=lambda item: item[0], reverse=True)
        score, candidate, supported = ranked[0]
        margin = score - ranked[1][0]
        if n_cells < config['min_cluster_cells']:
            reason = 'cluster_too_small'
        elif n_cells == adata.n_obs:
            reason = 'no_comparison_cluster'
        elif len(supported) < config['min_marker_hits']:
            reason = 'insufficient_markers'
        elif margin < config['min_score_margin']:
            reason = 'ambiguous_candidates'
        else:
            reason = 'marker_supported'
        labels.append({'cluster': group, 'cell_type': candidate if reason == 'marker_supported' else 'Unknown',
                       'n_cells': n_cells, 'markers': ', '.join(supported), 'candidate': candidate,
                       'second_candidate': ranked[1][1], 'score': round(score, 4),
                       'margin': round(margin, 4), 'reason': reason})
    adata.obs['cell_type'] = pd.Categorical(pd.Series(clusters).map({r['cluster']: r['cell_type'] for r in labels}))
    return labels, pd.DataFrame(feature_rows, columns=MARKER_EVIDENCE_COLUMNS)


def write_artifacts(adata, out, annotation_profile='pbmc'):
    table = adata.obs.copy()
    table[['umap_1', 'umap_2']] = adata.obsm['X_umap']
    table.to_csv(out / 'cells.tsv', sep='\t', index_label='cell_id')
    if adata.obs.cluster.nunique() > 1 and adata.obs.cluster.value_counts().min() >= 2:
        sc.tl.rank_genes_groups(adata, 'cluster', method='wilcoxon', use_raw=False, n_genes=20)
        sc.get.rank_genes_groups_df(adata, group=None).to_csv(out / 'ranked_markers.tsv', sep='\t', index=False)
    label_title = 'Annotation pending' if annotation_profile == 'exploratory' else 'Provisional cell types'
    plots = [('cluster', 'Leiden clusters'), ('cell_type', label_title)]
    if 'sample_key' in adata.obs and adata.obs['sample_key'].nunique() > 1:
        plots.append(('sample_key', 'Samples (uncorrected)'))
    fig, axes = plt.subplots(1, len(plots), figsize=(5.5 * len(plots), 5), layout='constrained')
    for ax, (key, title) in zip(axes, plots):
        sc.pl.umap(adata, color=key, title=title, ax=ax, show=False, size=10,
                   legend_loc='on data' if key == 'cluster' else 'right margin', frameon=False)
    fig.savefig(out / 'umap.png', dpi=165, facecolor='white')
    plt.close(fig)
    adata.write_h5ad(out / 'annotated.h5ad', compression='gzip')


def prepare_single(args, audit, config, row):
    adata, input_info = load_counts(Path(row['counts_path']))
    files = input_file_records(input_info['parts'], include_hashes=True)
    digest = files[0]['sha256']
    hash_scope = 'single_input_file'
    if len(files) > 1:
        manifest = json.dumps(files, ensure_ascii=False, sort_keys=True, separators=(',', ':'))
        digest = hashlib.sha256(manifest.encode('utf-8')).hexdigest()
        hash_scope = 'canonical_input_file_records_json'
    audit.update(sample_id=row['sample_id'].strip(), source=row.get('source') or '',
                 reference=row.get('reference') or '', n_cells_input=adata.n_obs,
                 n_genes_input=adata.n_vars, counts_sha256=digest, counts_sha256_scope=hash_scope,
                 input_format=input_info['input_format'], n_features_total_input=input_info['n_features_total'],
                 input_files=files)
    detail = '已核对样本表、标识符和原始计数格式。'
    if input_info['n_features_total'] is not None and input_info['n_features_total'] > adata.n_vars:
        detail += f' 保留 {adata.n_vars} 项基因表达特征，其余类型未进入 RNA 分析。'
    duplicate_symbols = input_info['duplicate_gene_symbols']
    if duplicate_symbols:
        detail += f' {duplicate_symbols} 个重名基因特征用唯一基因 ID 区分，保留原始计数。'
    warnings = []
    if input_info['input_encodings']:
        audit['input_encodings'] = input_info['input_encodings']
        audit['mex_feature_columns'] = input_info['feature_columns']
        if any(path.suffix == '.gz' and input_info['input_encodings'][role] == 'plain' for role, path in input_info['parts'].items()):
            warnings.append('部分扩展名为 .gz 的文件实际为明文，已按文件内容读取。')
    if input_info['feature_columns'] == 1:
        warnings.append('单列 MEX 特征表未声明特征类型。按 RNA 计数读取，原标识符保持不变。')
    review(audit, '输入检查', 'WARN' if warnings else 'PASS', ' '.join([detail, *warnings]))
    adata.obs.insert(0, 'sample_id', audit['sample_id'])
    metadata = ('donor_id', 'condition', 'batch', 'species')
    if row['dataset_id'] != 'default' or any(row[field] for field in metadata):
        fields = ('dataset_id', 'sample_key', *metadata)
        audit['sample_metadata'] = {field: row[field] for field in fields}
        for field in fields:
            adata.obs[field] = row[field]
        adata.obs['barcode_raw'] = adata.obs_names.to_numpy()
    return filter_cells(adata, config, args.out, audit)


def run_analysis(args, audit):
    rows = read_manifest(args.samples)
    is_multi = len(rows) > 1
    config = load_config(args.config, getattr(args, 'annotation_profile', None),
                         default_profile='exploratory' if is_multi else 'pbmc')
    profile = config['annotation_profile']
    audit.update(params=config, config_sha256=sha256(args.config), sample_sheet_sha256=sha256(args.samples))
    if is_multi:
        adata = prepare_joint(rows, config, args.out, audit, load_counts=load_counts,
                              calculate_cell_qc=calculate_cell_qc, file_records=input_file_records, review=review)
        review(audit, '多样本联合聚类', 'WARN',
               '采用共同基因上的未校正联合 PCA 和 Leiden 聚类。样本、批次或处理条件仍可影响分组。')
    else:
        adata = prepare_single(args, audit, config, rows[0])
    cluster(adata, config)
    labels, evidence = annotate(adata, config)
    pd.DataFrame(labels).to_csv(args.out / 'clusters.tsv', sep='\t', index=False)
    evidence.to_csv(args.out / 'marker_evidence.tsv', sep='\t', index=False)
    audit['cluster_labels'] = labels
    audit['n_clusters'] = len(labels)
    audit['n_unknown'] = sum(row['n_cells'] for row in labels if row['cell_type'] == 'Unknown')
    if profile == 'exploratory':
        review(audit, '聚类与初步注释', 'WARN',
               f'共 {len(labels)} 个 Leiden 簇。探索性模式关闭细胞类型注释，全部 {adata.n_obs} 个细胞保留为 Unknown，等待适用的标记或参考。')
    else:
        review(audit, '聚类与初步注释', 'WARN' if audit['n_unknown'] else 'PASS',
               f"共 {len(labels)} 个 Leiden 簇，{audit['n_unknown']} 个细胞保留为 Unknown。标签依据是预设 marker 的簇内检出和富集。")
    if is_multi:
        scope_note = '这是多样本探索性分析。簇差异基因用于描述共同数据，供者或条件级比较需另行设计。'
    elif profile == 'exploratory':
        scope_note = '这是单样本探索性聚类。细胞级阈值提供基础筛查。Leiden 簇和簇差异基因为后续注释提供线索。'
    else:
        scope_note = '这是单样本探索性分析。细胞级阈值提供基础筛查，双细胞识别、专家复核和独立标注验证留待后续。'
    review(audit, '解释范围', 'PASS', scope_note)
    write_artifacts(adata, args.out, profile)
    review(audit, '结果归档', 'PASS', '保存逐细胞 QC、注释、证据表、UMAP 和带 counts 层的 H5AD。')
    return adata


def save_audit(out, audit, start):
    mem = psutil.Process().memory_info()
    if hasattr(mem, 'peak_wset'):
        peak_mib = mem.peak_wset / 1048576
    else:
        import resource
        peak = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
        peak_mib = peak / (1048576 if sys.platform == 'darwin' else 1024)
    audit['peak_rss_mb'] = round(peak_mib, 1)
    audit['elapsed_seconds'] = round(time.perf_counter() - start, 2)
    temporary = out / 'audit.json.tmp'
    temporary.write_text(json.dumps(audit, ensure_ascii=False, indent=2) + '\n', encoding='utf-8')
    temporary.replace(out / 'audit.json')
    write_report(out, audit)


def run_network(args, audit, adata):
    if not args.tf_list:
        return 0
    try:
        from grn_backend import run_grn

        audit['network'] = run_grn(adata, args.out / 'grn', tf_list=args.tf_list, ranking_db=args.ranking_db,
                                   motif_annotations=args.motif_annotations, workers=args.grn_workers,
                                   seed=audit['params']['seed'])
    except Exception as exc:
        audit['network'] = {'status': 'BLOCK', 'detail': f'{type(exc).__name__}: {exc}'}
    return 0 if audit['network'].get('status') == 'PASS' else 3


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--samples', type=Path, required=True)
    parser.add_argument('--config', type=Path, default=Path(__file__).with_name('config_pbmc.json'))
    parser.add_argument('--annotation-profile', choices=ANNOTATION_PROFILES,
                        help='Choose PBMC marker annotation or retain exploratory clusters as Unknown')
    parser.add_argument('--out', type=Path, required=True, help='Fresh directory for one execution')
    parser.add_argument('--tf-list', type=Path)
    parser.add_argument('--ranking-db', type=Path)
    parser.add_argument('--motif-annotations', type=Path)
    parser.add_argument('--grn-workers', type=int, default=1)
    args = parser.parse_args()
    if sum(path is not None for path in (args.tf_list, args.ranking_db, args.motif_annotations)) not in (0, 3):
        parser.error('Supply all three GRN references together.')
    if args.grn_workers < 1:
        parser.error('GRN worker count must be positive.')
    try:
        args.out.mkdir(parents=True, exist_ok=False)
    except FileExistsError:
        parser.error('Output directory already exists. Choose a fresh output directory.')
    start = time.perf_counter()
    audit = {'run_id': args.out.name, 'status': 'WARN', 'checks': [],
             'network': {'status': 'SKIP', 'detail': '本次运行范围为 RNA 聚类与注释。'},
             'versions': {package: version(package) for package in
                          ('scanpy', 'anndata', 'numpy', 'pandas', 'scipy', 'scikit-learn', 'pynndescent',
                           'igraph', 'leidenalg')}}
    try:
        adata = run_analysis(args, audit)
    except Exception as exc:
        audit['status'] = 'BLOCK'
        review(audit, '流程停止', 'BLOCK', f'{type(exc).__name__}: {exc}')
        save_audit(args.out, audit, start)
        return 2
    result = run_network(args, audit, adata)
    audit['status'] = 'WARN' if result or any(c['status'] == 'WARN' for c in audit['checks']) else 'PASS'
    save_audit(args.out, audit, start)
    return result


if __name__ == '__main__':
    raise SystemExit(main())
