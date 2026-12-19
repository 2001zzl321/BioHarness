"""Stream one 10x library at a time for joint RNA input checks. Never export cell identifiers."""
import gzip
import hashlib
import io
import json
from pathlib import Path
import sys
if __name__ == '__main__':
    sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from backend import skills as sk


class Bounded(io.RawIOBase):
    def __init__(self, source):
        self.source=source
        self.left=1000*1024**2

    def readable(self):
        return True

    def readinto(self, b):
        size=self.source.readinto(b)
        self.left-=size
        if self.left<0:
            raise ValueError('矩阵解压后超过 1000 MiB。')
        return size


def mex(paths):
    import numpy as np
    from scipy.io import mmread
    from threadpoolctl import threadpool_limits
    matrix=paths['matrix']
    lines=iter(sk._mex_lines(matrix,1000*1024**2))
    header=next(lines,b'').lower().split()
    if len(header)!=5 or header[:3]!=[b'%%matrixmarket',b'matrix',b'coordinate'] or header[3] not in {b'integer',b'real'} or header[4]!=b'general':
        raise ValueError('输入应为 Matrix Market 通用稀疏矩阵。')
    shape=next((line for line in lines if line and not line.startswith(b'%')),b'').split()
    if len(shape)!=3 or any(not v.isdigit() or len(v)>9 for v in shape):
        raise ValueError('矩阵尺寸行格式错误。')
    features,cells,total=map(int,shape)
    dims=sk._dimensions(features,cells,total)
    sk._mex_labels(paths['barcodes'],cells)
    mt,declared=sk._mex_labels(paths['features'],features,features=True)
    ids=set()
    mt_rows=[]
    for index,line in enumerate(sk._mex_lines(paths['features'],2*sk._LIMIT_BYTES['features'])):
        fields=line.decode('utf-8-sig' if index==0 else 'utf8').split('\t')
        ids.add(fields[0])
        if fields[min(1,len(fields)-1)].upper().startswith('MT-'):
            mt_rows.append(index)
    opener=gzip.open if sk._uses_gzip(matrix) else Path.open
    with opener(matrix,'rb') as stream,threadpool_limits(limits=2):
        coo=mmread(io.BufferedReader(Bounded(stream)),spmatrix=True)
    if coo.shape!=(features,cells) or coo.nnz!=total or not total:
        raise ValueError('矩阵实际尺寸或存储值数量与声明不符。')
    v=coo.data
    if v.min()<0 or v.max()>sk._MAX_COUNT or not v.max()>0 or (v.dtype.kind=='f' and
            (not np.isfinite(v).all() or np.any(np.floor(v)!=v))):
        raise ValueError('原始计数需要非负整数，至少一个计数应大于 0。')
    x=coo.T.tocsr()
    if x.nnz!=total:
        raise ValueError('存在重复的基因与细胞坐标。')
    del coo,v
    x.eliminate_zeros()
    x.sort_indices()
    preview,digest=profile((x,),mt_rows)
    return {**dims,**preview,'mitochondrial_features':mt,'feature_type_declared':declared,'genome':None},ids,digest


def profile(blocks, mt_rows):
    """The digest is independent of gzip, HDF5 metadata and sparse block boundaries."""
    import numpy as np
    digests=[hashlib.sha256() for _ in range(3)]
    genes=[]
    fractions=[]
    for x in blocks:
        x.eliminate_zeros()
        x.sort_indices()
        n=np.diff(x.indptr)
        genes.append(n)
        for h,values in zip(digests,(n,x.indices,x.data)):
            h.update(np.asarray(values,dtype='<i4').tobytes())
        if mt_rows:
            mt=np.asarray(x[:,mt_rows].sum(axis=1,dtype=np.float64)).ravel()
            total=np.asarray(x.sum(axis=1,dtype=np.float64)).ravel()
            fractions.append(100*mt/np.maximum(1,total))
    ng=np.concatenate(genes)
    pct=np.concatenate(fractions) if fractions else None
    grid={f'{upper}/{cutoff}':int(((ng>=200)&(ng<upper)&((pct<cutoff) if pct is not None else True)).sum())
          for upper in (2500,4000,6000,8000) for cutoff in (5,10,15,20,25)}
    return dict(median_genes=round(float(np.median(ng)),1),
                median_mt=round(float(np.median(pct)),2) if pct is not None else None,
                preset_pass=grid['2500/5'],qc_grid=grid),hashlib.sha256(b''.join(h.digest() for h in digests)).hexdigest()


def inspect(paths):
    if 'h5' not in paths:
        return mex(paths)
    import h5py
    import numpy as np
    from scipy.sparse import csr_matrix
    data=sk._inspect_h5(paths['h5'])
    with h5py.File(paths['h5'],'r') as source:
        m=source['matrix']
        labels=m['features']
        n=data['n_features_total']
        keep=np.array([v=='Gene Expression' for v in sk._h5_strings(labels,'feature_type',n)])
        ids={k for k,v in zip(sk._h5_strings(labels,'id',n),keep) if v}
        names=[k for k,v in zip(sk._h5_strings(labels,'name',n),keep) if v]
        mt_rows=[i for i,name in enumerate(names) if name.upper().startswith('MT-')]
        ptr=m['indptr'][:].astype(np.int64)
        def blocks():
            start=0
            while start<len(ptr)-1:
                # Bound the working set even for unusually dense multiome files.
                end=min(len(ptr)-1,max(start+1,int(np.searchsorted(ptr,ptr[start]+1000000,side='right'))-1))
                lo,hi=int(ptr[start]),int(ptr[end])
                x=csr_matrix((m['data'][lo:hi].astype(np.int32),m['indices'][lo:hi].astype(np.int32),
                              ptr[start:end+1]-lo),shape=(end-start,n))
                yield x[:,keep]
                start=end
        preview,digest=profile(blocks(),mt_rows)
    return {**data,**preview},ids,digest


def batch(items,emit=None):
    import re
    rows=[]
    genomes=set()
    seen={}
    namespaces=set()
    common=None
    for i,item in enumerate(items):
        name=item['sample_id']
        if emit:
            emit({'index':i+1,'count':len(items),'name':name})
        try:
            info,ids,digest=inspect({k:Path(v) for k,v in item['paths'].items()})
            if digest in seen:
                raise ValueError(f'与 {seen[digest]} 的计数矩阵相同。请排除重复样本。')
            seen[digest]=name
            if info['genome'] in ('hg38','grch38','hg19','grch37'):
                genomes.add('hg38' if info['genome'] in ('hg38','grch38') else 'hg19')
            if len(genomes)>1:
                raise ValueError('检测到不同的参考基因组版本，请先统一参考。')
            namespaces.add('ensembl' if all(re.fullmatch(r'ENS[A-Z0-9]*G\d+(?:\.\d+)?',k,re.I) for k in ids) else 'other')
            if len(namespaces)>1:
                raise ValueError('基因标识体系不一致，请统一基因 ID。')
            common=ids if common is None else common.intersection(ids)
            if len(common)<5:
                raise ValueError('共同基因 ID 少于 5 个，检查基因标识和参考版本。')
            rows.append(dict(info,sample_id=name,format='H5' if 'h5' in item['paths'] else 'MEX'))
            if sum(x['n_cells'] for x in rows)>200000 or sum(x['n_stored_values'] for x in rows)>300000000:
                raise ValueError('合计超过 20 万细胞或 3 亿条 RNA 存储值，请缩小范围。')
        except (ValueError,TypeError,OSError,IndexError,EOFError,OverflowError,MemoryError) as e:
            detail=str(e)[:250] if isinstance(e,ValueError) and not isinstance(e,UnicodeError) else '请检查文件完整性、编码和可用内存。'
            raise ValueError(f'样本 {name} 核验失败 · {detail}') from None
    return {'samples':rows,'n_features':len(common)}


if __name__=='__main__':
    try:
        data=batch(json.load(sys.stdin),lambda value: print(json.dumps(value),flush=True))
    except Exception as e:
        data={'error':str(e) if isinstance(e,ValueError) else '无法解析样本。请检查计算环境和文件格式。'}
    print(json.dumps(data,ensure_ascii=False),flush=True)

