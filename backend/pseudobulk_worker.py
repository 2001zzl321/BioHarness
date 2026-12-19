"""Stream raw counts into donor × arm libraries, then test at donor level."""
from collections import Counter
from pathlib import Path
import json
import os
import subprocess
import warnings

import numpy as np
import pandas as pd
import h5py
import anndata as ad
from scipy import sparse,stats
import matplotlib.pyplot as plt


def aggregate(source,groups,d,cw):
    with h5py.File(source,'r') as h:
        if 'layers/counts' not in h:
            raise cw.InputError('缺少原始 counts，不能将归一化表达当作原始计数。')
        obs=ad.io.read_elem(h['obs'])
        if 'sample_id' not in obs or obs.sample_id.isna().any():
            raise cw.InputError('没有可靠的样本来源，无法进行供体层面分析。')
        _,labels=cw._atlas_membership(obs,groups,'pair',3,[])
        raw_ids=obs.sample_id.astype(str)
        rows=d['rows']
        lookup={r['sample_id']:r for r in rows}
        if set(raw_ids)!=set(lookup) or len(lookup)!=len(rows):
            raise cw.InputError('设计与 RNA 归档的样本编号不匹配。')
        dual=len(groups)==2
        keys=sorted({(arm,r['donor']) for r in rows if r['arm']!='exclude'
                    for arm in ('AB' if dual else r['arm'])})
        index={k:i for i,k in enumerate(keys)}
        by_sample={s:i for i,s in enumerate(lookup)}
        table=np.full((len(rows),3),-1,dtype=int)
        for i,r in enumerate(rows):
            if r['arm']!='exclude':
                for j,arm in enumerate('AB' if dual else r['arm']):
                    table[i,j]=index[arm,r['donor']]
        codes=raw_ids.map(by_sample).to_numpy(dtype=int)
        mapping=table[codes,labels]
        per_sample=np.bincount(codes*3+np.where(labels<0,2,labels),minlength=len(rows)*3).reshape(-1,3)
        n_cells=np.bincount(mapping[mapping>=0],minlength=len(keys))
        eligible={k for k,i in index.items() if n_cells[i]>=d['min_cells']}
        included=[k for k in keys if k in eligible and
                  (not d['paired'] or all((x,k[1]) in eligible for x in 'AB'))]
        n_a=sum(k[0]=='A' for k in included)
        n_b=len(included)-n_a
        if min(n_a,n_b)<3:
            raise cw.InputError(f"每供体每组至少 {d['min_cells']} 个细胞后，A 有 {n_a} 位、B 有 {n_b} 位。每组至少 3 位或 3 对，请检查分组和细胞覆盖。")
        recode=np.full(len(keys)+1,-1,dtype=int)
        recode[[index[k] for k in included]]=np.arange(len(included))
        mapping=recode[mapping]
        audit=[]
        for i,r in enumerate(rows):
            for j,arm in enumerate('AB' if dual else [r['arm']]):
                key=(arm,r['donor'])
                status=('excluded' if r['arm']=='exclude' else 'included' if key in included
                        else 'below_min_cells' if key not in eligible else 'missing_partner')
                audit.append(dict(sample_id=r['sample_id'],donor=r['donor'],arm=arm,
                            n_cells=int(per_sample[i,j]),status=status))
        var=ad.io.read_elem(h['var'])
        symbols=[s.strip().upper() for s in var.get('gene_symbol',var.index).astype(str)]
        names,inverse=np.unique(symbols,return_inverse=True)
        x=h['layers/counts']
        if isinstance(x,h5py.Group):
            if x.attrs.get('encoding-type')!='csr_matrix':
                raise cw.InputError('计数应为 CSR 格式，请检查 RNA 归档。')
            x=ad.io.sparse_dataset(x)
        if x.shape!=(len(obs),len(symbols)) or len(names)*len(included)>16_000_000:
            raise cw.InputError('矩阵维度不匹配或供体数过多，请核对当前设计。')
        sums=np.zeros((len(included),len(symbols)),dtype=np.int64)
        step=max(1,min(1024,4_000_000//len(symbols)))
        for i in range(0,len(obs),step):
            idx=mapping[i:i+step]
            use=idx>=0
            if not use.any():
                continue
            block=sparse.csr_matrix(x[i:i+step])[use]
            v=block.data
            if not np.isfinite(v).all() or np.any(v<0) or np.any(v!=np.floor(v)):
                raise cw.InputError('counts 层有无效计数。')
            block=block.astype(np.int64)
            if np.any(np.asarray(block.sum(axis=1))<=0):
                raise cw.InputError('选群存在空计数细胞。')
            # Compact only the donors present in this block.
            who,inv=np.unique(idx[use],return_inverse=True)
            reduce=sparse.csr_matrix((np.ones(len(inv),dtype=np.int64),(inv,np.arange(len(inv)))),
                                      shape=(len(who),len(inv)))
            sums[who]+=(reduce@block).toarray()
        collapse=sparse.csr_matrix((np.ones(len(symbols),dtype=np.int64),(inverse,np.arange(len(symbols)))),
                                   shape=(len(names),len(symbols)))
        totals=collapse@sums.T
    donors=pd.DataFrame([dict(arm=arm,donor=donor,n_cells=int(n_cells[index[arm,donor]]),
                              library=f'{arm}{i+1:03d}') for i,(arm,donor) in enumerate(included)])
    return totals,names,donors,pd.DataFrame(audit),n_a,n_b


def python_fit(mat,lib,n_a,paired):
    log=np.log2(1e6*(mat+.5)/(lib+1))
    a,b=log[:,:n_a],log[:,n_a:]
    with warnings.catch_warnings():
        warnings.simplefilter('ignore',RuntimeWarning)
        test=stats.ttest_rel(a,b,axis=1) if paired else stats.ttest_ind(a,b,axis=1,equal_var=False)
        ci=test.confidence_interval()
    return pd.DataFrame(dict(log2fc=a.mean(axis=1)-b.mean(axis=1),p_value=test.pvalue,
                             ci_low=ci.low,ci_high=ci.high))


def limma_fit(mat,lib,n_a,n_b,paired,version,out,cw):
    exe=os.getenv('BIOHARNESS_RSCRIPT')
    if not exe or not version:
        raise cw.InputError('未找到已确认的 limma 运行环境。')
    files=[out/f for f in ('counts.tmp','library.tmp','fit.tmp')]
    try:
        np.savetxt(files[0],mat,delimiter='\t',fmt='%d')
        np.savetxt(files[1],lib,fmt='%.16g')
        result=subprocess.run([exe,'--vanilla',str(Path(__file__).with_name('pseudobulk_limma.R').resolve()),
                               version,str(n_a),str(n_b),'paired' if paired else 'independent'],
                              cwd=out,timeout=600,capture_output=True,creationflags=getattr(subprocess,'CREATE_NO_WINDOW',0))
        if result.returncode or not files[2].is_file():
            raise cw.InputError('voom 拟合失败，请检查 limma 版本、低表达过滤和有效供体间变异。未切换检验方法。')
        df=pd.read_csv(files[2],sep='\t')
        if len(df)!=len(mat):
            raise cw.InputError('limma 输出基因数不匹配。')
        return df
    except (OSError,subprocess.TimeoutExpired):
        raise cw.InputError('limma 环境不可用或拟合超时，请检查本机 R。') from None
    finally:
        for f in files:
            f.unlink(missing_ok=True)


def run(req,cw):
    out=Path(req['out'])
    out.mkdir(parents=True,exist_ok=True)
    if any(out.iterdir()):
        raise cw.InputError('分析目录非空。')
    def progress(text):
        tmp=out/'progress.tmp'
        tmp.write_text(json.dumps(dict(tool='pseudobulk',detail=text)),encoding='utf8')
        tmp.replace(out/'progress.json')
    progress('按供体和条件汇总原始计数，核对细胞来源和配对。')
    d=req['design']
    raw,genes,donors,audit,na,nb=aggregate(req['source'],req['groups'],d,cw)
    alerts=[]
    dropped=audit.status.isin(['below_min_cells','missing_partner'])
    if dropped.any():
        alerts.append(f'已剔除低覆盖或配对不完整的 {audit.loc[dropped,"donor"].nunique()} 位供体，详见样本表。')
    if min(na,nb)<5:
        alerts.append('有效供体较少，统计功效有限，请结合置信区间和独立验证。')
    if len(req['groups'])==2:
        alerts.append('两群按供体配对。请复查同一供体内两群的样本来源与选择偏倚。')
    libs=raw.sum(axis=0)
    donors['total_counts']=libs
    if np.any(libs<=0):
        raise cw.InputError('聚合后有空文库。')
    keep=((raw*1e6/libs)>=d['min_cpm']).sum(axis=1)>=min(na,nb)
    if keep.sum()<2:
        raise cw.InputError('达到 CPM 和覆盖要求的基因不足，请核对原始计数和样本分组。')
    # Median of ratios, scaled back to an effective library size for logCPM/voom.
    common=raw[(raw>0).all(axis=1)]
    if len(common)>=20:
        geom=np.exp(np.log(common).mean(axis=1))
        sizes=np.median(common/geom[:,None],axis=0)
        lib=sizes*np.exp(np.log(libs/sizes).mean())
        normalization='median-of-ratios'
    else:
        alerts.append('所有文库共同检出的基因少于 20，改用总文库量校正，请特别检查组成偏倚。')
        lib=libs.astype(float)
        normalization='total-count'
    donors['effective_library_size']=lib
    for arm,g in donors.groupby('arm'):
        if g.n_cells.max()/g.n_cells.sum()>.5:
            alerts.append(f'{arm} 组过半细胞来自单一供体。请核对文库复杂度和组间差异方向。')
    cw.write_table(out,'pseudobulk_samples',audit)
    cw.write_table(out,'pseudobulk_libraries',donors)
    cw.write_table(out,'pseudobulk_counts',pd.DataFrame(raw,index=pd.Index(genes,name='gene'),columns=donors.library).reset_index())
    mat=raw[keep]
    progress('检验供体差异，计算置信区间并进行 BH 多重校正。')
    if d['engine']=='limma':
        method='voom + limma '+req['limma_version']
        df=limma_fit(mat,lib,na,nb,d['paired'],req['limma_version'],out,cw)
    else:
        method='logCPM 配对 t' if d['paired'] else 'logCPM Welch t'
        df=python_fit(mat,lib,na,d['paired'])
        alerts.append('探索性 t 检验未使用 voom 权重或经验贝叶斯收缩，不等同于 limma。')
    df.index=pd.Index(genes[keep],name='gene')
    if not np.isfinite(df.log2fc).all():
        raise cw.InputError('拟合产生了无效效应量，已停止结果输出。')
    ok=np.isfinite(df.p_value)&np.isfinite(df.ci_low)&np.isfinite(df.ci_high)&(df.ci_high>df.ci_low)
    if not ok.any():
        raise cw.InputError('没有可估计的组内变异，无法进行显著性检验。')
    if not ok.all():
        alerts.append(f'{int((~ok).sum())} 个基因变异不足，检验 P 值按 1 处理。')
        df.loc[~ok,'p_value']=1.
        df.loc[~ok,['ci_low','ci_high']]=np.nan
    df['estimable']=ok
    df['p_adj']=stats.false_discovery_control(df.p_value.to_numpy(),method='bh')
    passed=(df.p_adj<=d['fdr'])&(df.log2fc.abs()>=d['log2fc'])&ok
    df['higher']=np.select([passed&(df.log2fc>0),passed&(df.log2fc<0)],['A','B'],default='')
    df=df.sort_values('p_adj',kind='stable')
    cw.write_table(out,'pseudobulk',df.reset_index())
    fig,axes=plt.subplots(1,2,figsize=(10,4.4),gridspec_kw={'width_ratios':[1.6,1]})
    ax=axes[0]
    for tag,color in zip(['','A','B'],['#c3d3da',*cw.COLORS]):
        part=df[df.higher==tag]
        ax.scatter(part.log2fc,-np.log10(part.p_adj.clip(lower=1e-300)),c=color,s=7,alpha=.75,label=tag+' higher' if tag else 'Below cutoffs')
    ax.axhline(-np.log10(d['fdr']),lw=.7,ls='--',color='#64748b')
    for x in [-d['log2fc'],d['log2fc']]:
        ax.axvline(x,lw=.7,ls='--',color='#64748b')
    ax.set(xlabel='log2 fold change (A / B)',ylabel='-log10 BH-adjusted P',title='Pseudobulk expression')
    ax.legend(frameon=False,fontsize=8)
    ax=axes[1]
    if d['paired']:
        ax.plot([0,1],donors.n_cells.to_numpy().reshape(2,na),lw=.8,color='#cfdae2',zorder=0)
    for i,arm in enumerate('AB'):
        y=donors[donors.arm==arm].n_cells
        ax.scatter(np.full(len(y),i),y,color=cw.COLORS[i],s=18,alpha=.8)
    ax.set(xticks=[0,1],xticklabels=[f'A (n={na})',f'B (n={nb})'],xlim=(-.35,1.35),ylabel='Cells',title='Per donor')
    cw.finish_plot(out,'pseudobulk',fig)
    rows=df[df.higher!=''].head(30).reset_index()[['gene','log2fc','p_value','p_adj']].to_dict('records')
    summary=(f"{method} · {'配对' if d['paired'] else '独立'}供体 A {na} / B {nb}。"
             f"检验 {len(df):,} 个基因，A 较高 {(df.higher=='A').sum():,} 个，B 较高 {(df.higher=='B').sum():,} 个。")
    results=[dict(tool='pseudobulk',title='多样本差异表达',summary=summary,image='pseudobulk.png',
                  rows=rows,n_a=na,n_b=nb,normalization=normalization,n_tested=len(df),method=method)]
    if d['ora']:
        progress('使用供体差异结果，在两个方向分别检验 Reactome 通路。')
        results.append(cw.enrichment(out,Path(req['resources']),df,d,alerts))
    alerts.append('当前模型只包含组别和可选的供体配对，未校正额外批次或临床协变量。置信区间为逐基因 95% 区间。')
    return dict(ok=True,results=results,warnings=alerts)

