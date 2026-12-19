"""Bounded, local-only analysis after assay preflight. Rows are 1-indexed."""
import os
import sys
from pathlib import Path
if __name__ == '__main__':
    for var in ('OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','OMP_NUM_THREADS','NUMBA_NUM_THREADS'):
        os.environ[var]='1'
    os.environ['HDF5_PLUGIN_PRELOAD']='::'
    sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from contextlib import redirect_stdout
import csv
import json
from itertools import chain
import hashlib
import tempfile
import numpy as np
import h5py
from scipy import sparse, stats
from scipy.spatial import cKDTree
from backend import omics_probe as probe
from backend.omics_probe import require, Invalid, RNA, PEAK, ADT
from backend import omics_engines as engines


def number(o, name, default, low, high):
    value = o.get(name,default)
    require(type(value) is int and low<=value<=high, f'{name} 应为 {low} 至 {high} 的整数。')
    return value


def table(stream):
    delim = '\t' if '\t' in stream.readline(probe.MIB+1) else ','
    stream.seek(0)
    rows = probe._rows(stream,delim)
    return next(rows), rows


def matrix(path, needed):
    # Called only after full preflight has validated CSC indices, pointers, types and bounds.
    with h5py.File(path,'r') as f:
        m = f['matrix']
        nr, nc = map(int,m['shape'][:])
        require(nc<=50000 and len(m['data'])<=30000000,'本机分析每份 H5 至多 5 万细胞、3 千万个存储值。')
        ids = list(probe.strings(m['barcodes'],nc))
        tags = np.array([probe.TAGS.get(t,0) for t in probe.strings(m['features/feature_type'],nr)])
        x = sparse.csr_matrix((m['data'][:].astype('float64'),m['indices'][:],m['indptr'][:]),shape=(nc,nr))
        x.sum_duplicates()
        x.eliminate_zeros()
        require(x.nnz and x.data.max()<=2**31,'单项计数过大或没有非零观测。')
        return ids,{t:x[:,tags==t] for t in needed if np.any(tags==t)}


def coordinates(x, tag, dims):
    from sklearn.utils.extmath import randomized_svd
    x = x[:,x.getnnz(axis=0)>0]
    require(x.shape[1]>=2, '每个模态至少需要两个非空特征。')
    if tag==ADT:
        # log(1+x/geometric_mean(1+x)) within each cell.
        scale = np.exp(np.asarray(x.log1p().mean(axis=1)).ravel())
        x = x.multiply((1/scale)[:,None]).tocsr().log1p()
    elif tag==PEAK:
        idf = np.log1p(x.shape[0]/x.getnnz(axis=0))
        x = x.multiply(idf).multiply((1e4/x.sum(axis=1).A1)[:,None]).tocsr().log1p()
    else:
        x = x.multiply((1e4/x.sum(axis=1).A1)[:,None]).tocsr().log1p()
    var = x.power(2).mean(axis=0).A1-x.mean(axis=0).A1**2
    top = np.argsort(-var,kind='stable')[:(15000 if tag==PEAK else 2500)]
    top = top[var[top]>1e-12]
    require(len(top)>=2,'模态内的变异特征过少，无法估计联合坐标。')
    x = x[:,top]
    # Center implicitly using a sparse operator, avoiding a dense cells-by-peaks matrix.
    from scipy.sparse.linalg import LinearOperator, svds
    mean = x.mean(axis=0).A1
    def forward(v):
        v = v.reshape(len(mean),-1)
        return x @ v - mean @ v
    def reverse(v):
        v = v.reshape(x.shape[0],-1)
        return x.T @ v - mean[:,None]*v.sum(axis=0)
    op = LinearOperator(x.shape,matvec=forward,rmatvec=reverse,matmat=forward,rmatmat=reverse,dtype='float64')
    n = min(dims,min(x.shape)-1)
    if min(x.shape)<=2:
        z,s,_ = randomized_svd(x.toarray()-mean, n_components=min(dims,2),random_state=42)
    else:
        z,s,_ = svds(op,k=n,which='LM',random_state=42,maxiter=500)
    order = np.argsort(-s)
    z = z[:,order]*s[order]
    z *= np.where(z[np.argmax(np.abs(z),axis=0),np.arange(z.shape[1])]<0,-1,1)
    return z/np.linalg.norm(z),len(top)


def paired(files,o):
    engine = o.get('engine','native')
    require(engine in ('native','muon','seurat','totalvi'),'联合分析引擎选项无效。')
    require(o.get('partner') in ('adt','atac'),'请选择 RNA 配套的 ATAC 或抗体标签。')
    other = ADT if o['partner']=='adt' else PEAK
    dims = number(o,'components',10,2,30)
    sources = {}
    for n,path in enumerate(files):
        ids,assays = matrix(path,(RNA,other))
        require(assays,'所选 H5 未含需要的特征。')
        for tag,x in assays.items():
            require(tag not in sources,'两份矩阵中有重复模态，请提供配套且互补的 H5。')
            sources[tag] = (ids,x,n)
    require(len(sources)==2,'RNA 与所选模态必须同时存在。')
    left,a,idx = sources[RNA]
    right,b,_ = sources[other]
    lookup = {bc:j for j,bc in enumerate(right)}
    pairs = [(i,lookup[bc]) for i,bc in enumerate(left) if bc in lookup]
    require(pairs,'未找到完全相同的条码。')
    r,s = np.asarray(pairs).T
    use = (a.getnnz(axis=1)[r]>0)&(b.getnnz(axis=1)[s]>0)
    r,s = r[use],s[use]
    require(5<=len(r)<=30000,'需 5 至 30,000 个两模态都有非零计数的配对细胞。')
    a,b = a[r],b[s]
    metrics = {'同名条码':len(pairs),'联合细胞':len(r),'排除空模态':len(pairs)-len(r),
               'RNA 未配对':len(left)-len(pairs),'配套未配对':len(right)-len(pairs),'RNA 文件序号':idx+1}
    if engine=='totalvi':
        require(other==ADT and 100<=len(r)<=4000 and b.shape[1]<=512,'totalVI 试跑仅限 100 至 4,000 个 CITE-seq 细胞且抗体不超过 512。')
        z,version = engines.totalvi(a,b,number(o,'epochs',10,2,50))
        title='scvi-tools · totalVI 潜变量投影'
        note='试跑训练未检验收敛或蛋白背景。'
    else:
        u,p = coordinates(a,RNA,dims)
        v,q = coordinates(b,other,dims)
        metrics.update({'RNA 变异特征':p,'配套变异特征':q,'实际维度':f'{u.shape[1]} + {v.shape[1]}'})
        if engine=='native':
            weight = number(o,'weight',50,1,99)/100
            z = np.column_stack([np.sqrt(weight)*u,np.sqrt(1-weight)*v])
            version='NumPy '+np.__version__
            title='双模态加权主成分投影'
            note=f'RNA 权重 {weight:.0%}，两模态各自按总方差缩放。固定权重，不含批次校正。'
        else:
            k = number(o,'k',15,3,50)
            require(2*k+2<=len(r)<=8000,'WNN 试跑须有至少 2 × k + 2 个配对细胞，上限 8,000。')
            z,version = engines.wnn(u,v,k,engine)
            title=engine.capitalize()+' · WNN 谱投影'
            note=f'每个细胞选取 {k} 个邻居，使用联合图进行二维谱投影。'
    if engine in ('native','totalvi'):
        u,sing,_ = np.linalg.svd(z-z.mean(axis=0),full_matrices=False)
        require(sing[1]>sing[0]*1e-9,'只有一个独立变化方向，不足以显示二维联合投影。')
        z = u[:,:2]*sing[:2]
        metrics['前两轴方差占比'] = f'{(sing[:2]**2).sum()/(sing**2).sum():.1%}'
    require(z.shape==(len(r),2) and np.isfinite(z).all(),'联合坐标无效。')
    rows = [[int(i)+1,int(j)+1,round(float(x),8),round(float(y),8)] for i,j,(x,y) in zip(r,s,z)]
    return dict(title=title,version=version,metrics=metrics,columns=['RNA 列','配套列','轴 1','轴 2'],rows=rows,
                note=note+' 列号按各自 H5 的条码顺序从 1 起。不能用投影位置直接判定细胞身份。')


def spatial(files,o):
    engine = o.get('engine','native')
    require(engine in ('native','squidpy'),'空间引擎选项无效。')
    k = number(o,'k',6,1,30)
    matrix_path = next((p for p in files if p.suffix.lower()=='.h5'),None)
    path = next(p for p in files if p!=matrix_path)
    signal = None
    if path.suffix.lower()=='.h5ad':
        with h5py.File(path,'r') as f:
            if 'uns/spatial' in f and isinstance(f['uns'].get('spatial',getlink=True),h5py.HardLink):
                libs = f['uns/spatial']
                require(not isinstance(libs,h5py.Group) or len(libs)<=1,'检测到多个切片，请按切片拆分。')
            points = f['obsm/spatial'][:].astype(float)
            nums = np.arange(len(points))+1
    else:
        with path.open('r',encoding='utf-8-sig',newline='') as stream:
            hdr,rows = table(stream)
            names = [s.strip().lower() for s in hdr]
            if 'in_tissue' in names:
                order = [names.index(t) for t in probe.SPOTS]
            else:
                order = range(6)
                rows = chain([hdr],rows)
            index = {}
            if matrix_path:
                ids,mats = matrix(matrix_path,(RNA,))
                index = {bc:i for i,bc in enumerate(ids)}
            spots = []
            for n,row in enumerate(rows,1):
                bc,t,_,_,y,x = [row[i].strip() for i in order]
                if t=='1' and (not index or bc in index):
                    spots.append((n,float(x),float(y),index.get(bc)))
        require(spots,'组织内没有匹配的空间点。')
        points = np.array([[s[1],s[2]] for s in spots])
        nums = np.array([s[0] for s in spots])
        if index:
            signal = np.log1p(mats[RNA].sum(axis=1).A1[[s[3] for s in spots]])
    n = len(points)
    require(k<n<=30000 and n*k<=300000,'有效点数必须超过 k 且至多 30,000，点数 × k 至多 30 万。')
    require(np.isfinite(points).all() and np.abs(points).max()<1e12 and len(np.unique(points,axis=0))==n,
            '请先处理无效、过大或重复坐标，并分开不同切片。')
    if engine=='native':
        d,neighbors = cKDTree(points).query(points,k+1)
        neighbors,version = neighbors[:,1:],'SciPy '+engines.version('scipy')
    else:
        neighbors,version = engines.squidpy(points,k)
    d = np.linalg.norm(points[:,None,:]-points[neighbors],axis=-1)
    metrics = {'空间点':n,'有向边':n*k,'中位距离':round(float(np.median(d)),5),'坐标维数':points.shape[1]}
    note='欧氏距离沿用原始单位，图中仅画前两轴。每点连向最近 k 个点，可能跨越组织空洞。'
    if signal is not None:
        dev = signal-signal.mean()
        metrics['测序深度 Moran I'] = (round(float(dev @ dev[neighbors].mean(axis=1)/(dev @ dev)),5)
                                      if np.var(signal)>1e-16 else '常量，未计算')
        note+=' Moran I 使用 log1p 总 RNA 计数，仅作空间测序深度质控，未检验显著性。'
    vals = [[int(nums[i]),*points[i].tolist(),float(np.mean(d[i])),*[int(nums[j]) for j in neighbors[i]]] for i in range(n)]
    columns = ['数据行','X','Y']+(['Z'] if points.shape[1]==3 else [])+['平均距离']+[f'邻居 {j+1}' for j in range(k)]
    return dict(title='单切片空间邻域',metrics=metrics,version=version,note=note,columns=columns,rows=vals)


def differential(path,o,msstats):
    alpha = o.get('alpha',0.05)
    require(type(alpha) in (int,float) and 0<alpha<=0.25,'FDR 阈值应大于 0，不超过 0.25。')
    engine = o.get('engine','native')
    require(engine==('msstats' if msstats else 'native'),'蛋白定量宽表适用 Welch 检验，MSstats 需要标准肽段长表。')
    with path.open('r',encoding='utf-8-sig',newline='') as stream:
        headers,rows = table(stream)
        if msstats:
            results,version = engines.msstats(probe.MSFIELDS,probe.msstats_rows(headers,rows))
            metrics = {}
            title='MSstats · 肽段汇总与组间比较'
            note='Condition 第二组相对首组，使用 MSstats 中位数校正及 TMP 汇总。已排除有问题的拟合。'
        else:
            scale = o.get('scale')
            require(scale in ('raw','log2'),'请确认原始强度或 log2 尺度。')
            idcol,filters,cols,_ = probe.protein_layout(headers)
            design = o.get('groups')
            require(isinstance(design,str) and len(design)==len(cols) and set(design)<=set('AB-') and
                    min(design.count(k) for k in 'AB')>=3,'请按定量列顺序输入 A、B 或 - ，每组至少三个独立样本。')
            mask = np.array(list(design))
            ids,values,seen = [],[],set()
            for row in rows:
                if any(row[i].strip()=='+' for i in filters):
                    continue
                key = row[idcol].strip()
                require(key not in seen and len(key)<=128 and key.isprintable(),'蛋白 ID 重复、超过 128 字符或含不可见字符。请先整理。')
                seen.add(key)
                ids.append(key)
                require(len(ids)<=40000 and len(ids)*len(cols)<=3000000,'本机差异分析至多 4 万个蛋白、300 万项数值。')
                values.append([np.nan if row[i].strip().lower() in ('','null','na','n/a','nan','#n/a','.','-') else float(row[i]) for i in cols])
            x = np.asarray(values)
            require(np.isfinite(x[:,mask!='-']).any(axis=0).all(),'已选列中存在完全缺失的样本。')
            if scale=='raw':
                require(not (x[:,mask!='-']<0).any(), '原始强度列出现负数，请检查尺度。')
                x[x<=0]=np.nan
                x = np.log2(x)
                require(np.isfinite(x[:,mask!='-']).any(axis=0).all(),'已选列中存在完全缺失或强度全为零的样本。')
            a,b = x[:,mask=='A'],x[:,mask=='B']
            na,nb = np.isfinite(a).sum(axis=1),np.isfinite(b).sum(axis=1)
            ok = (na>=3)&(nb>=3)
            ix = np.flatnonzero(ok)
            require(len(ix),'没有蛋白在两组中各有至少 3 个有效定量值。')
            a,b = a[ok],b[ok]
            diff = np.nanmean(b,axis=1)-np.nanmean(a,axis=1)
            va = np.nanvar(a,ddof=1,axis=1)/na[ok]
            vb = np.nanvar(b,ddof=1,axis=1)/nb[ok]
            with np.errstate(divide='ignore',invalid='ignore'):
                df = (va+vb)**2/(va**2/(na[ok]-1)+vb**2/(nb[ok]-1))
                pv = 2*stats.t.sf(np.abs(diff)/np.sqrt(va+vb),df)
            results = [[ids[idx],float(d),float(p),int(na[idx]),int(nb[idx])] for idx,d,p in zip(ix,diff,pv) if np.isfinite(p) and np.isfinite(d)]
            version='SciPy '+engines.version('scipy')
            metrics = {'A 组样本':design.count('A'),'B 组样本':design.count('B'),'未检验蛋白':len(ids)-len(results)}
            title='蛋白差异 · Welch 双侧检验'
            note='B 相对 A 的平均 log2 强度差。未插补或做批次校正。'+('原始尺度下零视为缺失。' if scale=='raw' else '按 log2 尺度，保留零值。')
    require(results,'没有符合要求且方差有效的可检验蛋白。')
    results.sort(key=lambda row:row[2])
    fdr = stats.false_discovery_control([item[2] for item in results],method='bh')
    metrics.update({'检验蛋白':len(results),f'BH ≤ {alpha:g}':int((fdr<=alpha).sum())})
    return dict(title=title,metrics=metrics,version=version,note=note+' BH 校正范围为本次有效检验。请独立复核缺失机制。',
                columns=['蛋白 ID','log2FC','P','BH FDR']+([] if msstats else ['有效 A','有效 B']),
                rows=[[name,d,p,float(q),*counts] for (name,d,p,*counts),q in zip(results,fdr)])


def analyze(payload):
    o = payload.get('options')
    require(isinstance(o,dict) and o.get('confirmed') is True,'请先核实输入配对、切片或分组。')
    report = probe.probe(payload)
    require(not any(c['status']=='block' for c in report['checks']),'请先解决预检中标红的问题。')
    paths = [Path(f['path']) for f in payload['files']]
    mode = o.get('mode')
    if mode=='protein' and 'proteomics' in report['methods']:
        result = differential(paths[0],o,'MSstats' in report['modality'])
    elif mode=='spatial' and 'spatial' in report['methods']:
        result = spatial(paths,o)
    elif mode=='paired' and 'qc' in report['methods'] and all(p.suffix.lower()=='.h5' for p in paths):
        result = paired(paths,o)
    else:
        raise Invalid('文件与分析模式不匹配。')
    digests = []
    for path in paths:
        with path.open('rb') as f:
            digests.append(hashlib.file_digest(f,'sha256').hexdigest())
    return dict(ok=True,options=o,sha256=digests,**result)


def main():
    try:
        raw = sys.stdin.buffer.read(65537)
        require(len(raw)<=65536,'输入描述过长。')
        with redirect_stdout(sys.stderr):
            result = analyze(json.loads(raw.decode('utf8')))
        out = json.dumps(result,ensure_ascii=False,allow_nan=False,separators=(',',':')).encode('utf8')
        require(len(out)<11*probe.MIB,'结果超过 11 MiB，请选择规模更小的样本。')
    except Invalid as exc:
        out=json.dumps(dict(ok=False,detail=str(exc))).encode()
    except Exception:
        out=json.dumps(dict(ok=False,detail='计算失败，请检查矩阵格式、数值范围、安装环境或缩小输入规模。')).encode()
    sys.stdout.buffer.write(out)


if __name__=='__main__':
    main()

