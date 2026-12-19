"""Read-only checks for assays adjacent to the RNA workflow. No labels are exported."""
import csv
from dataclasses import dataclass
from itertools import chain
import json
import math
import os
from pathlib import Path
import re
import sys

if __name__ == '__main__':
    os.environ['HDF5_PLUGIN_PRELOAD'] = '::'
    os.environ['OPENBLAS_NUM_THREADS'] = '1'

import h5py
import numpy as np


MAX_OBS, MAX_FEATURES, MAX_NNZ = 250_000, 500_000, 100_000_000
MIB = 2**20
RNA, PEAK, ADT, OTHER = 1, 2, 4, 8
TAGS = {'Gene Expression': RNA, 'Peaks': PEAK, 'Antibody Capture': ADT}
LABELS = {RNA:'RNA', PEAK:'ATAC peaks', ADT:'抗体标签', OTHER:'其他特征'}
SPOTS = ('barcode','in_tissue','array_row','array_col','pxl_row_in_fullres','pxl_col_in_fullres')


class Invalid(ValueError):
    pass


def require(condition, detail):
    if not condition:
        raise Invalid(detail)


def ratio(n, d):
    return f'{n:,} / {d:,}（{n/d:.1%}）' if d else '无分母'


class Report:
    def __init__(self):
        self.metrics, self.checks = [], []

    def metric(self, label, value):
        self.metrics.append(dict(label=label, value=f'{value:,}' if isinstance(value, int) else str(value)))

    def check(self, title, detail, status='pass'):
        self.checks.append(dict(title=title, detail=detail, status=status))

    def finish(self, modality, summary, methods, *actions):
        return dict(ok=True, modality=modality, summary=summary, metrics=self.metrics, checks=self.checks,
                    methods=methods, next=list(actions))


def member(group, name, cls=h5py.Dataset):
    require(isinstance(name,str) and '/' not in name and isinstance(group.get(name,getlink=True),h5py.HardLink),
            '缺少必要的 HDF5 数据项，或使用了外部链接。请提供自包含的标准文件。')
    obj = group[name]
    require(isinstance(obj,cls), 'HDF5 数据项类型错误，请核对输入格式。')
    if isinstance(obj,h5py.Dataset):
        layout = obj.id.get_create_plist()
        require(not obj.is_virtual and not obj.external and
                (not obj.chunks or math.prod(obj.chunks)*obj.dtype.itemsize <= 32*MIB) and
                all(layout.get_filter(i)[0] in (1,2,3) for i in range(layout.get_nfilters())),
                '请使用本地、普通分块的 HDF5 数据，支持未压缩或 gzip 格式。')
    return obj


def strings(obj, size):
    enc = h5py.check_string_dtype(obj.dtype)
    require(obj.shape==(size,) and enc and (enc.length or 1)<=256, 'HDF5 文本列长度或类型与矩阵不一致。')
    for offset in range(0,size,1024):
        for raw in obj[offset:offset+1024]:
            require(0<len(raw)<=256, '条码或特征标签为空或超过 256 字节。')
            text = raw.decode(enc.encoding)
            require(text.isprintable() and text==text.strip(), '条码或特征标签含空白边界或控制字符。')
            yield text


def numeric(obj, integer=False):
    require(obj.dtype.kind in ('iu' if integer else 'iuf') and obj.dtype.itemsize<=8,
            '矩阵或坐标轴应为标准数值类型。')
    return obj


@dataclass
class Matrix:
    barcodes: dict
    counts: dict

    @property
    def masks(self):
        return sum(self.counts)

    @property
    def title(self):
        return ' + '.join(LABELS[k] for k in self.counts)


def inspect_10x(path):
    with h5py.File(path,'r') as handle:
        m = member(handle,'matrix',h5py.Group)
        shape = numeric(member(m,'shape'),True)
        require(shape.shape==(2,), '缺少 10x 两维矩阵尺寸。')
        nr, nc = map(int,shape[:])
        require(0<nr<=MAX_FEATURES and 0<nc<=MAX_OBS,
                '矩阵为空或超过本机预检上限，请选用至多 50 万行、25 万列的过滤矩阵。')
        data, idx = numeric(member(m,'data')), numeric(member(m,'indices'),True)
        ptr = numeric(member(m,'indptr'),True)
        require(data.ndim==1 and idx.shape==data.shape and 0<len(data)<=MAX_NNZ and ptr.shape==(nc+1,),
                '10x CSC 向量不匹配，或存储值数量不在 1 至 1 亿范围内。')
        starts = ptr[:].astype('int64')
        require(starts[0]==0 and starts[-1]==len(data) and (np.diff(starts)>=0).all(),
                '10x 矩阵列指针越界或次序错误。')
        ids = list(strings(member(m,'barcodes'),nc))
        require(len(set(ids))==nc, '矩阵内有重复条码，不能安全匹配。请先区分文库及条码。')
        features = member(m,'features',h5py.Group)
        for item in ('name','id'):
            require(member(features,item).shape==(nr,), '10x 特征名称或 ID 数量与行数不匹配。')
        labels = strings(member(features,'feature_type'),nr)
        tags = np.fromiter((TAGS.get(t,OTHER) for t in labels), dtype=np.uint8,count=nr)
        counts = {k:int((tags==k).sum()) for k in LABELS if (tags==k).any()}
        # Reduce each CSC column into a modality bit mask in bounded blocks.
        # A column spanning multiple blocks accumulates the union of both masks.
        masks = np.zeros(nc,dtype=np.uint8)
        nonempty = np.flatnonzero(np.diff(starts))
        ends = starts[nonempty+1]
        begins = starts[nonempty]
        step = 512*1024
        for offset in range(0,len(data),step):
            stop = min(offset+step,len(data))
            genes, values = idx[offset:stop],data[offset:stop]
            require(genes.min()>=0 and genes.max()<nr and np.isfinite(values).all() and
                    values.min()>=0 and (values.dtype.kind!='f' or np.equal(values,np.floor(values)).all()),
                    '10x 行索引越界或计数不符合非负整数格式。')
            cols = slice(ends.searchsorted(offset,side='right'),begins.searchsorted(stop))
            start = np.maximum(begins[cols]-offset,0)
            signal = np.where(values>0,tags[genes],np.uint8(0))
            masks[nonempty[cols]] |= np.bitwise_or.reduceat(signal,start)
        return Matrix(dict(zip(ids,masks.tolist())),counts)


def tenx_report(mats):
    report = Report()
    multiple = len(mats)==2
    for i,m in enumerate(mats):
        prefix = ('AB'[i]+' · ') if multiple else ''
        report.metric(prefix+'条码数',len(m.barcodes))
        for bit,n in m.counts.items():
            present = sum(bool(v & bit) for v in m.barcodes.values())
            report.metric(prefix+LABELS[bit]+(' 特征' if bit!=OTHER else ''),n)
            report.check(prefix+LABELS[bit]+' 有非零值的条码',ratio(present,len(m.barcodes)),
                         'block' if not present else 'warn' if present<len(m.barcodes) else 'pass')
    left, right = mats[0], mats[-1]
    flags = left.masks | right.masks
    joint = flags & (RNA|PEAK|ADT)
    if multiple:
        shared = left.barcodes.keys() & right.barcodes.keys()
        matched = len(shared)
        report.metric('同名条码',matched)
        report.check('条码交集',f'A 覆盖 {ratio(matched,len(left.barcodes))}，B 覆盖 {ratio(matched,len(right.barcodes))}。',
                     'warn' if matched else 'block')
        report.check('样本配对待验证','不同文库可能重复使用相同条码。只有样本、文库及条码规则均已确认，才可按交集配对。','warn')
        if left.masks==right.masks:
            report.check('模态组合','两份矩阵包含相同种类的特征，请先确认它们是不同样本还是重复文件。','warn')
    else:
        shared = left.barcodes.keys()
    methods, actions = [], []
    if joint & PEAK:
        methods.append('multiome')
        actions.append('核实参考基因组、峰集与片段文件，再独立复查 ATAC 质量。')
    if joint & ADT:
        methods.append('cite')
        actions.append('确认抗体标签用于表面蛋白还是样本哈希，分别评估背景和对照。')
    if joint & RNA:
        methods.append('qc')
        actions.append('进入 RNA 流程前核对质控阈值，保留原矩阵供其他模态单独分析。')
    if joint.bit_count()>1:
        seen = sum(bool(left.barcodes[b] & joint) and bool(right.barcodes[b] & joint) and
                   (left.barcodes[b] | right.barcodes[b]) & joint == joint for b in shared)
        report.metric('各模态均有信号',ratio(seen,len(shared)))
        report.check('多模态覆盖','仅统计同名条码上每种已识别模态至少一个正计数，且每份矩阵均有信号。尚未做联合降维或标签映射。',
                     'block' if not seen else 'warn' if seen<len(shared) else 'pass')
    if flags & OTHER:
        report.check('其他特征','发现未分类的特征类型，未将其解释为基因、峰或抗体。','warn')
    if multiple:
        actions.insert(0,'先查验两份样本的来源。未配对数据请评估参考映射，避免直接拼接条码。')
    names = ' / '.join(m.title for m in mats)
    return report.finish('10x · '+names,
                         ('已核对两份矩阵的条码交集和模态覆盖。' if multiple else '已核验 10x 计数结构并统计每种特征的非零覆盖。'),
                         methods or ['qc'],*(actions or ['请核对特征类型。']))


def _text(value):
    return value.decode('utf-8') if isinstance(value,bytes) else str(value)


def inspect_anndata(path):
    report = Report()
    with h5py.File(path,'r') as f:
        axes = []
        for key,limit in (('obs',MAX_OBS),('var',MAX_FEATURES)):
            axis = member(f,key,h5py.Group)
            attr = _text(axis.attrs.get('_index','_index'))
            idx = member(axis,attr)
            require(idx.ndim==1 and 0<len(idx)<=limit,'AnnData 索引为空或超过 25 万观测、50 万特征的预检范围。')
            axes.append(len(idx))
        n,d = axes
        x = member(f,'X',(h5py.Group,h5py.Dataset))
        if isinstance(x,h5py.Dataset):
            shape = numeric(x).shape
        else:
            enc = _text(x.attrs.get('encoding-type',''))
            require(enc in ('csr_matrix','csc_matrix'), '仅支持标准 AnnData 稠密、CSR 或 CSC 的 X 矩阵。')
            shape = tuple(x.attrs.get('shape',()))
            pt = numeric(member(x,'indptr'),True)
            values = numeric(member(x,'data'))
            indices = numeric(member(x,'indices'),True)
            require(values.ndim==1 and values.shape==indices.shape and pt.shape==((n if enc=='csr_matrix' else d)+1,)
                    and pt[0]==0 and pt[-1]==len(values),'稀疏 X 矩阵与行列标识不一致。')
        require(shape==(n,d),'AnnData 中 X、obs 和 var 轴长度不一致。')
        report.metric('观测数',n)
        report.metric('特征数',d)
        report.check('AnnData 结构','X 与 obs、var 的维度相符。未把 X 当作原始计数或确定具体组学类型。')
        obsm = member(f,'obsm',h5py.Group) if 'obsm' in f else None
        if obsm is None or 'spatial' not in obsm:
            report.check('空间坐标','没有 obsm/spatial，无法确认存在空间映射。','warn')
            return report.finish('AnnData','已读入 AnnData 结构，未识别空间坐标。',['qc'],
                                 '检查原始计数和分析记录。若为空间数据，请补齐坐标。')
        coords = numeric(member(obsm,'spatial'))
        require(coords.ndim==2 and coords.shape[0]==n and coords.shape[1] in (2,3),
                'obsm/spatial 需要逐观测对应的二维或三维坐标。')
        points = coords[:]
        finite = np.isfinite(points).all(axis=1)
        count = int(finite.sum())
        report.metric('坐标维数',coords.shape[1])
        report.metric('有效坐标',ratio(count,n))
        report.check('坐标完整性',f'{n-count:,} 行含无穷或缺失坐标。','block' if not count else 'warn' if count<n else 'pass')
        if count:
            unique = np.unique(points[finite],axis=0).shape[0]
            report.metric('不同坐标数',unique)
            if unique<count:
                report.check('坐标重复','存在位置重合，请区分切片、细胞与捕获点。','warn')
        attrs = member(f,'uns',h5py.Group) if 'uns' in f else None
        has_spatial = attrs is not None and isinstance(attrs.get('spatial',getlink=True),h5py.HardLink)
        report.check('空间元数据','发现 uns/spatial，尚未核对图像和缩放。' if has_spatial else '未检出 uns/spatial，请核对坐标单位。','warn')
    return report.finish('空间 · AnnData','已核验矩阵维度和空间坐标覆盖。',['spatial'],
                         '核对每张切片的坐标单位、图像方向和比例，再设计空间邻域。')


def _rows(handle, delim):
    def lines():
        while True:
            raw = handle.readline(MIB+1)
            if not raw:
                break
            require(len(raw)<=MIB and '\0' not in raw,'文本单行超过 1 MiB 或含空字符。')
            yield raw
    reader = csv.reader(lines(),delimiter=delim,strict=True)
    for row in reader:
        if not row or (len(row)==1 and not row[0].strip()):
            continue
        require(1<=len(row)<=8192,'每行请控制在 8,192 列以内。')
        yield row


def visium(rows, order, mat):
    seen, inside = set(), set()
    for row in rows:
        require(len(row)>max(order) and len(seen)<MAX_OBS,'坐标表缺列或超过 25 万行。')
        barcode,tissue,r,c,y,x = [row[i].strip() for i in order]
        require(0<len(barcode)<=256 and barcode not in seen and tissue in ('0','1'),
                '坐标表含重复或空条码，或 in_tissue 并非 0 和 1。')
        require(r.isdecimal() and c.isdecimal() and all(math.isfinite(float(v)) for v in (y,x)),
                '坐标表的阵列或像素坐标无效。')
        seen.add(barcode)
        if tissue=='1':
            inside.add(barcode)
    require(seen,'坐标表没有有效组织点。')
    rep = Report()
    rep.metric('空间点数',len(seen))
    rep.metric('组织内点数',len(inside))
    rep.check('坐标格式','已核对条码唯一性、组织标志、阵列行列及像素坐标。')
    if not inside:
        rep.check('组织覆盖','坐标表未标记任何组织内点，请检查切片和组织掩膜。','block')
    if mat is None:
        rep.check('表达矩阵','仅提供坐标表，请同时上传对应 10x H5。','warn')
    else:
        shared = seen.intersection(mat.barcodes)
        captured = inside.intersection(mat.barcodes)
        n = len(mat.barcodes)
        rep.metric('表达矩阵条码',n)
        rep.metric('匹配到坐标',ratio(len(shared),n))
        rep.metric('组织内匹配',ratio(len(captured),len(inside)))
        rep.check('逐条码精确匹配',f'{n-len(shared):,} 个条码缺少坐标，{len(shared)-len(captured):,} 个匹配到组织外。'
                  '未删除条码后缀或自动对齐不同切片。','block' if not captured else 'warn' if n!=len(captured) else 'pass')
        if not mat.masks & RNA:
            rep.check('特征类型','矩阵没有 Gene Expression 特征，不能直接作为 Visium 表达矩阵。','block')
    return rep.finish('空间 · Visium','已读取空间点及组织覆盖，尚未做图像配准或空间聚类。',['spatial'],
                      '确认矩阵和坐标来自同一切片，补齐图像与缩放系数。')


def protein_layout(header):
    fields = [re.sub(r'[ ._-]+',' ',x.strip().lower()) for x in header]
    identities = ['protein ids','protein id','protein group','protein groups','protein','accession',
                  'accessions','majority protein ids','protein accession','uniprot','蛋白编号','蛋白质id','蛋白id']
    id_col = next((fields.index(k) for k in identities if k in fields),None)
    require(id_col is not None,'未识别蛋白 ID 列，请提供 Protein IDs、Protein 或 Accession 与样本定量列。')
    filters = [i for i,f in enumerate(fields) if f in ('reverse','potential contaminant','only identified by site')]
    channels = []
    method = '通用定量'
    for family in ('lfq intensity','ibaq','intensity','abundance'):
        channels = [i for i,f in enumerate(fields) if f.startswith((family+' ',family+':'))]
        if channels:
            method = family.upper()
            break
    if not channels:
        excluded = set(identities+['gene','genes','gene names','symbol','gene name','protein names','description',
                                   'peptides','unique peptides','score','sequence coverage [%]','fasta headers','id',
                                   'intensity','lfq intensity','ibaq','q value','p value','log2fc','fdr','protein name'])
        channels = [i for i,f in enumerate(fields) if f not in excluded and i not in filters]
    require(0<len(channels)<=512 and all(fields[i] for i in channels) and
            len({fields[i] for i in channels})==len(channels),'请提供 1 至 512 列列名唯一的样本定量数据。')
    return id_col, filters, channels, method


def protein_table(header,rows):
    id_col, filters, channels, method = protein_layout(header)
    width = len(channels)
    present,zeros,negative,invalid = np.zeros((4,width),dtype=np.int64)
    seen = set()
    rows_read = flagged = kept = 0
    for row in rows:
        rows_read += 1
        require(len(row)==len(header) and rows_read<=250_000 and rows_read*width<=25_000_000,
                '蛋白表列数不一致，或超过 25 万行、2,500 万个定量值的预检范围。')
        if any(row[i].strip()=='+' for i in filters):
            flagged += 1
            continue
        identifier = row[id_col].strip()
        require(0<len(identifier)<=1024,'蛋白 ID 为空或超过 1,024 字符。')
        seen.add(identifier)
        kept += 1
        for j,i in enumerate(channels):
            token = row[i].strip()
            if token.lower() in ('','null','na','n/a','nan','#n/a','.','-'):
                continue
            try:
                value = float(token)
            except ValueError:
                value = math.nan
            if not math.isfinite(value):
                invalid[j]+=1
                continue
            present[j]+=1
            zeros[j]+=int(value==0)
            negative[j]+=int(value<0)
    require(kept>0 and present.sum()>0,'未发现有效蛋白定量值，请检查样本列和过滤标记。')
    rep = Report()
    rep.metric('可用行数',kept)
    rep.metric('不同蛋白 ID',len(seen))
    rep.metric('样本列数',width)
    rep.metric('缺失占比',ratio(kept*width-int(present.sum()+invalid.sum()),kept*width))
    rep.metric('零值占比',ratio(int(zeros.sum()),kept*width))
    rep.check('定量列选择',f'使用 {method} 列。按反库、污染和位点标记排除 {flagged:,} 行。'
              f'检测到 {kept-len(seen):,} 条重复 ID，未合并。',
              'warn' if kept!=len(seen) or method=='通用定量' else 'pass')
    if invalid.sum() or (present==0).any():
        rep.check('样本列格式',f'{int(invalid.sum()):,} 项无效数值，{int((present==0).sum())} 列没有有效值。请剔除混入的非样本列。','block')
    if negative.sum() or zeros.sum():
        rep.check('定量尺度',f'{int(negative.sum()):,} 项负值。零值单独计数，未自动替换为缺失或进行插补。','warn')
    worst = np.argsort(present,kind='stable')[:8]
    rep.check('样本有效数值覆盖','按原样本列顺序编号，优先列出覆盖较低的至多 8 列。'+
              '，'.join(f'第 {i+1} 列 {present[i]/kept:.1%}' for i in worst)+'。')
    result = rep.finish('蛋白质组 · '+method,'已检查蛋白定量表的缺失、零值及样本覆盖。',['proteomics'],
                        '核对每列的样本、分组、单位及归一化记录，确认零值定义和独立生物学重复。')
    result['quant_columns'] = [i+1 for i in channels]
    return result


MSFIELDS = 'ProteinName PeptideSequence PrecursorCharge FragmentIon ProductCharge IsotopeLabelType Condition BioReplicate Run Intensity'.split()


def msstats_rows(header, rows):
    require(len(set(header))==len(header), '肽段表有重复列名。')
    indices = [header.index(name) for name in MSFIELDS]
    for n,row in enumerate(rows,1):
        require(n<=250000 and len(row)==len(header),'肽段表超过 25 万行或行列数不一致。')
        data = [row[i].strip() for i in indices]
        require(all(len(v)<=256 and v.isprintable() for v in data) and
                all(data[i] and data[i]!='NA' for i in (0,1,2,6,7,8)), '肽段表标识缺失、过长或包含控制字符。')
        require(data[5].lower() in ('l','light') and data[2].isdecimal(), '仅支持无标记轻通道及数字前体电荷。')
        if 'Fraction' in header:
            require(row[header.index('Fraction')].strip() in ('1','1.0'),'仅支持单一 Fraction 1。')
        require(data[-1] in ('NA','') or 0<float(data[-1])<math.inf, 'MSstats 输入强度应为原始正数或 NA。')
        yield data


def msstats_design(header,rows):
    samples, runs, n = {}, {}, 0
    for row in msstats_rows(header,rows):
        cond,bio,run = row[6:9]
        require(runs.setdefault(run,(cond,bio))==(cond,bio), '同一 Run 出现多个样本。')
        require(samples.setdefault(bio,cond)==cond,'请为非配对设计的每个独立样本设置全局唯一 BioReplicate。')
        n += 1
    levels = list(dict.fromkeys(samples.values()))
    require(len(levels)==2 and all(list(samples.values()).count(c)>=3 for c in levels),
            '此处仅支持两个条件，每组至少三个独立生物学重复。')
    rep = Report()
    rep.metric('肽段记录', n)
    rep.metric('运行数',len(runs))
    rep.metric('独立样本数',len(samples))
    rep.check('独立设计','请确认 Condition 首次出现的组为对照，第二组为实验组。','warn')
    return rep.finish('蛋白质组 · MSstats','已核对无标记肽段长表的条件、运行和重复。',['proteomics'],
                      '请使用经 MSstatsConvert 预处理的无标记肽段数据。')


def inspect_table(path, mat=None):
    with path.open('r',encoding='utf-8-sig',newline='') as f:
        first = f.readline(MIB+1)
        f.seek(0)
        rows = _rows(f,'\t' if '\t' in first else ',')
        header = next(rows,None)
        require(header,'表格没有内容。')
        fields = [v.strip().lower() for v in header]
        if all(k in fields for k in SPOTS):
            return visium(rows,[fields.index(k) for k in SPOTS],mat)
        if len(fields)==6 and fields[1] in ('0','1'):
            return visium(chain([header],rows),list(range(6)),mat)
        require(mat is None,'配套的表格需要符合 Visium 六列坐标格式。')
        if all(name in header for name in MSFIELDS):
            return msstats_design(header,rows)
        return protein_table(header,rows)


def probe(payload):
    files = payload.get('files') if isinstance(payload,dict) else None
    require(isinstance(files,list) and len(files) in (1,2),'请选择一份矩阵、两份 10x H5 或 H5 配套的空间坐标表。')
    items = []
    for item in files:
        require(isinstance(item,dict) and isinstance(item.get('name'),str) and isinstance(item.get('path'),str),
                '预检文件信息不完整。')
        path = Path(item['path'])
        suffix = Path(item['name']).suffix.lower()
        require(path.is_absolute() and path.is_file() and not path.is_symlink() and 0<path.stat().st_size<=512*MIB,
                '输入文件不可用、为空或超过 512 MiB。')
        require(suffix in ('.h5','.h5ad','.csv','.txt','.tsv'),'支持 .h5、.h5ad、.csv、.txt、.tsv。')
        items.append((suffix,path))
    if len(items)==2:
        require(not items[0][1].samefile(items[1][1]),'请使用两份不同的文件。')
    if len(items)==1 and items[0][0]=='.h5ad':
        return inspect_anndata(items[0][1])
    matrices = [path for ext,path in items if ext=='.h5']
    tables = [path for ext,path in items if ext in ('.csv','.txt','.tsv')]
    if len(matrices)==len(items):
        return tenx_report([inspect_10x(p) for p in matrices])
    if len(tables)==1 and len(matrices)+1==len(items):
        return inspect_table(tables[0],inspect_10x(matrices[0]) if matrices else None)
    raise Invalid('两文件预检支持两份 10x H5，或一份 10x H5 与对应的 Visium 坐标表。')


def main():
    try:
        raw = sys.stdin.buffer.read(65537)
        require(len(raw)<=65536,'输入描述超过上限。')
        result = probe(json.loads(raw.decode('utf-8-sig')))
    except Invalid as exc:
        result = dict(ok=False,detail=str(exc))
    except Exception:
        result = dict(ok=False,detail='预检无法读取输入，请核对 HDF5 结构、坐标格式或 UTF-8 编码。')
    sys.stdout.buffer.write(json.dumps(result,ensure_ascii=False,allow_nan=False).encode('utf-8'))


if __name__=='__main__':
    main()
