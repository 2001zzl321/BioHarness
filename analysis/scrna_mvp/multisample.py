"""Read an explicit RNA sample manifest and prepare an uncorrected joint dataset."""

from collections import Counter
import csv
import hashlib
import json
from pathlib import Path
import re
from urllib.parse import quote


SAMPLE_FIELDS = ('dataset_id', 'sample_id', 'sample_key', 'donor_id', 'condition', 'batch', 'species', 'reference', 'source')
QC_FLAGS = ('qc_low_genes', 'qc_high_genes', 'qc_high_mt')
ENSEMBL_GENE = re.compile(r'ENS[A-Z0-9]*G\d+(?:\.\d+)?', re.IGNORECASE)
SPECIES_ALIASES = {'human': 'homo sapiens', 'homo_sapiens': 'homo sapiens', 'hsapiens': 'homo sapiens',
                   '9606': 'homo sapiens', '人': 'homo sapiens', '人类': 'homo sapiens', 'mouse': 'mus musculus',
                   'mus_musculus': 'mus musculus', 'mmusculus': 'mus musculus', '10090': 'mus musculus', '小鼠': 'mus musculus'}
REFERENCE_ALIASES = {'hg38': 'grch38', 'grch38（用户确认）': 'grch38', 'grch38.p14': 'grch38', 'hg19': 'grch37',
                     'mm10': 'grcm38', 'mm39': 'grcm39'}


def read_manifest(path):
    """Return ordered, validated manifest rows with resolved input paths."""
    sheet = Path(path).resolve()
    if sheet.suffix.lower() not in {'.csv', '.tsv'}:
        raise ValueError('样本表须为 CSV 或 TSV。')
    sep = '\t' if sheet.suffix.lower() == '.tsv' else ','
    with sheet.open(encoding='utf-8-sig', newline='') as source:
        reader = csv.DictReader(source, delimiter=sep)
        columns = reader.fieldnames or []
        path_columns = {'path', 'counts_path'}.intersection(columns)
        if (len(columns) != len(set(columns)) or 'sample_id' not in columns or len(path_columns) != 1):
            raise ValueError('样本表应包含唯一的 sample_id 和 path（或 counts_path）列。')
        path_column = path_columns.pop()
        rows = []
        seen_keys = set()
        seen_paths = set()
        for line, source_row in enumerate(reader, start=2):
            if None in source_row or any(value is None or any(ord(c) < 32 for c in value) for value in source_row.values()):
                raise ValueError(f'样本表第 {line} 行的字段数量或内容无效。')
            row = {name: source_row.get(name, '').strip() for name in SAMPLE_FIELDS if name != 'sample_key'}
            stream = source_row[path_column].strip()
            if not row['sample_id'] or not stream:
                raise ValueError(f'样本表第 {line} 行需要非空的样本 ID 和输入路径。')
            row['dataset_id'] = row['dataset_id'] or 'default'
            row['sample_key'] = '|'.join(quote(row[name], safe='') for name in ('dataset_id', 'sample_id'))
            root = (sheet.parent / stream).resolve()
            if root.is_file() and root.name in {'matrix.mtx', 'matrix.mtx.gz'}:
                root = root.parent
            if not (root.is_dir() or (root.is_file() and root.suffix.lower() in {'.h5', '.h5ad'})):
                raise ValueError(f'样本表第 {line} 行的输入应为存在的 10x MEX 目录、H5 或 H5AD。')
            if row['sample_key'] in seen_keys:
                raise ValueError(f'样本表第 {line} 行重复使用同一数据集和样本 ID。')
            if root in seen_paths:
                raise ValueError(f'样本表第 {line} 行重复使用同一计数输入。')
            seen_keys.add(row['sample_key'])
            seen_paths.add(root)
            row['counts_path'] = str(root)
            rows.append(row)
    if not rows:
        raise ValueError('样本表没有样本记录。')
    for field, aliases, name in (('species', SPECIES_ALIASES, '物种'), ('reference', REFERENCE_ALIASES, '基因组版本')):
        values = {row[field].casefold() for row in rows if row[field]}
        if len({aliases.get(value, value) for value in values}) > 1:
            raise ValueError(f'样本表声明了不同{name}，需要分别分析。')
    return rows


def _stable_genes(adata, info, sample_key):
    column = next((key for key in ('gene_ids', 'gene_id', 'ensembl_id') if key in adata.var), None)
    if column:
        declared = adata.var[column]
        if declared.isna().any():
            raise ValueError(f'{sample_key} 的稳定基因 ID 字段含缺失。')
        ids = declared.astype(str).str.strip().tolist()
    else:
        ids = adata.var_names.tolist()
        if not all(ENSEMBL_GENE.fullmatch(item) for item in ids):
            raise ValueError(f'{sample_key} 需提供 gene_ids、gene_id 或 Ensembl 基因 ID 索引以对齐多样本。')
    if not all(ids) or len(set(ids)) != len(ids):
        raise ValueError(f'{sample_key} 的基因 ID 有空值或重复。')
    ensembl = all(ENSEMBL_GENE.fullmatch(item) for item in ids)
    namespace = 'ensembl' if ensembl else ('one_column_literal' if info['feature_columns'] == 1 else 'declared_other_ids')
    return ids, namespace


def _feature_records(features, symbols, common, retained):
    for gene_id in sorted(features):
        names = sorted(symbols[gene_id])
        yield {'gene_id': gene_id, 'gene_symbol': names[0] if len(names) == 1 else '',
               'observed_symbols': json.dumps(names, ensure_ascii=False), 'n_samples_measured': features[gene_id],
               'in_common_intersection': gene_id in common, 'retained': gene_id in retained}


def _save_qc_samples(samples, out):
    import pandas as pd

    fields = [
        {**{key: row.get(key) for key in (*SAMPLE_FIELDS, 'input_format', 'n_cells_input', 'n_cells_qc_pass',
                                         'n_cells_kept', 'n_genes_input', 'qc_retention_fraction', 'mt_metrics_available',
                                         'lost_all_common_features', 'lost_all_retained_features', 'feature_columns')},
         **row['qc_flags'],
         **{f'encoding_{role}': row['input_encodings'].get(role, '') for role in ('matrix', 'barcodes', 'features')}}
        for row in samples
    ]
    pd.DataFrame(fields).to_csv(out / 'sample_qc.tsv', sep='\t', index=False)


def prepare_joint(rows, config, out, audit, *, load_counts, calculate_cell_qc, file_records, review):
    """QC each measured library, align stable gene IDs and retain the common features."""
    import numpy as np
    import pandas as pd
    import scanpy as sc
    from scipy import sparse

    prepared = []
    samples = []
    physical_inputs = []
    features = Counter()
    symbols = {}
    namespaces = set()
    notices = []
    for row in rows:
        key = row['sample_key']
        try:
            adata, info = load_counts(Path(row['counts_path']))
            ids, namespace = _stable_genes(adata, info, key)
        except (OSError, ValueError) as exc:
            raise ValueError(f'样本 {key}：{exc}') from exc
        namespaces.add(namespace)
        features.update(ids)
        for gene_id, symbol in zip(ids, adata.var['gene_symbol'], strict=True):
            symbols.setdefault(gene_id, set()).add(str(symbol))
        for name in SAMPLE_FIELDS:
            adata.obs[name] = row[name]
        adata.obs['barcode_raw'] = adata.obs_names.tolist()
        adata.obs_names = [f'{key}|{quote(cell, safe="")}' for cell in adata.obs_names]
        adata.var_names = pd.Index(ids)
        has_mt = calculate_cell_qc(adata, config)
        qc = adata.obs.copy()
        qc['no_common_feature_counts'] = False
        qc['no_retained_feature_counts'] = False
        qc['joint_included'] = False
        filtered = adata[qc.qc_pass].copy()
        sample_meta = {name: row[name] for name in SAMPLE_FIELDS}
        sample_files = file_records(info['parts'], include_hashes=True)
        physical_inputs.extend({**item, 'dataset_id': row['dataset_id'], 'sample_id': row['sample_id'], 'sample_key': key}
                               for item in sample_files)
        sample = {**sample_meta, 'input_format': info['input_format'], 'n_cells_input': int(adata.n_obs),
                  'n_genes_input': int(adata.n_vars), 'n_cells_qc_pass': int(filtered.n_obs),
                  'n_cells_kept': 0, 'qc_retention_fraction': filtered.n_obs / adata.n_obs,
                  'qc_flags': {name: int(qc[name].sum()) for name in QC_FLAGS}, 'mt_metrics_available': has_mt,
                  'feature_columns': info['feature_columns'], 'input_encodings': info['input_encodings'],
                  'lost_all_common_features': 0, 'lost_all_retained_features': 0}
        samples.append(sample)
        if namespace == 'one_column_literal':
            notices.append(f'{key} 使用单列原始标识符，仅做精确字面匹配。')
        if info['feature_columns'] == 1:
            notices.append(f'{key} 的单列特征表未声明特征类型，按 RNA 计数读取。')
        if any(path.suffix == '.gz' and info['input_encodings'].get(kind) == 'plain' for kind, path in info['parts'].items()):
            notices.append(f'{key} 含扩展名为 .gz 的明文文件，已按实际内容读取。')
        prepared.append((filtered, qc, sample))
        del adata
    if len(namespaces) > 1:
        raise ValueError('样本没有一致的基因 ID 类型。请先统一基因标识，避免将单列基因符号混用为稳定基因 ID。')
    n_inputs = sum(sample['n_cells_input'] for sample in samples)
    n_qc = sum(sample['n_cells_qc_pass'] for sample in samples)
    common_order = sorted(gene_id for gene_id, n_present in features.items() if n_present == len(rows))
    common_set = set(common_order)
    config_digest = hashlib.sha256(json.dumps(physical_inputs, ensure_ascii=False, sort_keys=True,
                                              separators=(',', ':')).encode('utf-8')).hexdigest()
    alignment = {'method': 'exact_common_gene_ids', 'namespace': namespaces.pop(),
                 'n_genes_union_input': len(features), 'n_genes_common_input': len(common_order),
                 'n_genes_symbol_conflict_common': sum(len(symbols[gene_id]) > 1 for gene_id in common_order)}
    audit.update(n_samples=len(rows), input_mode='multi_sample', input_format='RNA manifest',
                 source='本地样本表', reference=next((row['reference'] for row in rows if row['reference']), ''),
                 n_cells_input=n_inputs, n_genes_input=len(common_order), n_cells_qc_pass=n_qc,
                 n_features_total_input=len(features), input_files=physical_inputs, counts_sha256=config_digest,
                 counts_sha256_scope='canonical_multisample_input_records_json', sample_qc=samples,
                 qc_flags={name: sum(sample['qc_flags'][name] for sample in samples) for name in QC_FLAGS},
                 feature_alignment=alignment,
                 integration={'method': 'uncorrected_joint_pca', 'batch_corrected': False,
                              'qc_scope': 'per_sample_full_rna_matrix', 'gene_filter_scope': 'combined_common_features'})
    review(audit, '输入检查', 'WARN' if notices else 'PASS',
           f'已验证 {len(rows)} 份不同的计数输入及其样本标识符。' + (' ' + ' '.join(notices) if notices else ''))

    def archive_intake(retained=()):
        pd.concat([qc for _, qc, _ in prepared]).to_csv(out / 'qc_cells.tsv', sep='\t', index_label='cell_id')
        pd.DataFrame(_feature_records(features, symbols, common_set, set(retained))).to_csv(
            out / 'feature_alignment.tsv', sep='\t', index=False,
        )
        _save_qc_samples(samples, out)

    if len(common_order) < 5:
        archive_intake()
        raise ValueError('精确匹配的共同 RNA 基因少于 5 个，请检查基因标识和参考基因组。')
    matrices = []
    observations = []
    for adata, qc, sample in prepared:
        view = adata[:, common_order]
        measured = np.asarray(view.X.getnnz(axis=1)).ravel() > 0
        qc.loc[adata.obs_names[~measured], 'no_common_feature_counts'] = True
        sample['lost_all_common_features'] = int((~measured).sum())
        matrices.append(sparse.csr_matrix(view.X[measured]))
        observations.append(adata.obs.loc[adata.obs_names[measured]])
    if any(matrix.shape[0] == 0 for matrix in matrices):
        archive_intake()
        raise ValueError('至少一个样本没有同时通过独立质控且在共同基因中有信号的细胞，请检查逐样本 QC 表。')
    gene_names = [next(iter(symbols[gene_id])) if len(symbols[gene_id]) == 1 else gene_id for gene_id in common_order]
    frequencies = Counter(gene_names)
    var_names = [name if frequencies[name] == 1 else f'{name}|{gene_id}'
                 for name, gene_id in zip(gene_names, common_order, strict=True)]
    if len(set(var_names)) != len(var_names):
        var_names = common_order
    var = pd.DataFrame({'gene_ids': common_order, 'gene_symbol': gene_names}, index=var_names)
    joint = sc.AnnData(X=sparse.vstack(matrices, format='csr'), obs=pd.concat(observations), var=var)
    sc.pp.filter_genes(joint, min_cells=config['min_cells_per_gene'])
    retained_features = joint.var['gene_ids'].tolist()
    keep = np.asarray(joint.X.getnnz(axis=1)).ravel() > 0
    for _, qc, sample in prepared:
        matching = joint.obs['sample_key'].eq(sample['sample_key']).to_numpy()
        lost_ids = joint.obs_names[matching & ~keep]
        kept_ids = joint.obs_names[matching & keep]
        qc.loc[lost_ids, 'no_retained_feature_counts'] = True
        qc.loc[kept_ids, 'joint_included'] = True
        sample['lost_all_retained_features'] = len(lost_ids)
        sample['n_cells_kept'] = len(kept_ids)
    archive_intake(retained_features)
    alignment['n_genes_retained'] = len(retained_features)
    audit['n_genes_kept'] = len(retained_features)
    audit['n_cells_kept'] = int(keep.sum())
    audit['qc_retention_fraction'] = audit['n_cells_kept'] / n_inputs
    if not all(sample['n_cells_kept'] for sample in samples):
        raise ValueError('共同基因过滤后至少一个样本没有可用于联合分析的细胞，请检查逐样本 QC 表。')
    if audit['n_cells_kept'] < max(config['n_neighbors'] + 1, 20) or len(retained_features) < 5:
        raise ValueError('联合质控后细胞或共同基因太少，无法建立近邻图。')
    flagged = [sample['sample_key'] for sample in samples if (
        sample['n_cells_kept'] / sample['n_cells_input'] < config['min_qc_retention_fraction']
        or not sample['mt_metrics_available']
    )]
    msg = f'独立质控保留 {n_qc:,}/{n_inputs:,} 个细胞，共同基因过滤后 {audit["n_cells_kept"]:,} 个细胞、{len(retained_features):,} 个基因进入联合分析。'
    if flagged:
        msg += f' {"、".join(flagged)} 需复核低保留率或线粒体指标。'
    review(audit, '样本质控', 'WARN' if flagged or audit['n_cells_kept'] != n_qc else 'PASS', msg)
    return joint[keep].copy() if not keep.all() else joint
