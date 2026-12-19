"""Local adapter for the audited Cell Workbench joint sample runner."""
import csv
import json
import math
import os
from pathlib import Path, PurePosixPath
import re
import shutil
import subprocess
import sys
from . import skills as sk

MEX=re.compile(r'^(.*?)(matrix\.mtx|(?:features|genes|barcodes)\.tsv)(?:\.gz)?$',re.I)
GENERIC=re.compile(r'^(?:filtered|raw)_(?:gene|feature)_bc_(?:matrix|matrices)(?:_h5)?$',re.I)
LABELS={'matrix':'matrix.mtx','features':'features.tsv 或 genes.tsv','barcodes':'barcodes.tsv'}


def group(files,resolve):
    if not files:
        raise ValueError('未找到原始计数文件。选择 10x H5，或包含三件套的样本目录。')
    groups={}
    for item in files:
        role=item['kind']
        fp=PurePosixPath(item.get('relative_path',item['name']))
        parent=fp.parent
        alias=parent.name
        if role=='h5ad':
            raise ValueError('RNA 聚类入口支持 10x H5 和 MEX 原始计数。空间 H5AD 请从多组学分析导入。')
        if role=='h5':
            name=alias if alias and GENERIC.fullmatch(fp.stem) else fp.stem
            key=('h5',str(fp).casefold())
        else:
            match=MEX.fullmatch(fp.name)
            prefix=match[1].rstrip('_. -') if match else ''
            if GENERIC.fullmatch(alias) and parent.parent.name:
                alias=parent.parent.parent.name if parent.parent.name.lower()=='outs' and parent.parent.parent.name else parent.parent.name
            name=prefix or alias or 'S01'
            key=('mex',str(parent).casefold(),prefix.casefold())
        name=name.strip()
        if not name or len(name)>100 or name[0] in '=+-@' or any(ord(c)<32 for c in name):
            raise ValueError('样本名须为 1 到 100 个字符，且不能以 =、+、-、@ 开头。请在导入列表改名。')
        row=groups.setdefault(key,dict(sample_id=name,paths={}))
        if role in row['paths']:
            raise ValueError(f'{name} 重复提供 {role} 文件。请按样本分文件夹或选定一套矩阵。')
        path=resolve(item['relative'])
        if not path.is_file() or path.stat().st_size!=item['size'] or sk._sha(path)!=item['sha256']:
            raise ValueError(f'{name} 的 {role} 文件缺失或发生变化，请更换输入。')
        row['paths'][role]=path
    if len(groups)>48:
        raise ValueError('单次联合分析最多 48 个样本。')
    names=set()
    rows=[]
    for row in groups.values():
        name,paths=row['sample_id'],row['paths']
        if set(paths) not in ({'h5'},set(LABELS)):
            missing='、'.join(LABELS[k] for k in LABELS if k not in paths)
            raise ValueError(f'{name} 缺少 {missing}。请把同一样本的三件套放在同一目录并使用一致前缀。')
        if name.casefold() in names:
            raise ValueError(f'样本名 {name} 重复，请在导入列表为不同样本设置唯一名称。')
        names.add(name.casefold())
        rows.append(row)
    if len(rows)==1:
        return rows[0]['paths']
    return sorted(rows,key=lambda row:row['sample_id'].casefold())


def identify(items,root=None):
    result=[]
    seen={}
    for item in items:
        paths=sk._paths(item['paths'],root)
        ids=sk._input_files(paths)
        source=ids.get('matrix') or ids['h5']
        name=item['sample_id']
        if source['sha256'] in seen:
            raise ValueError(f'{name} 与 {seen[source["sha256"]]} 使用同一计数矩阵，请移除重复样本。')
        seen[source['sha256']]=name
        result.append(dict(sample_id=name,files=ids))
    return result


def record(path,**fields):
    if not path:
        return
    try:
        path=Path(path)
        tmp=path.with_suffix('.tmp')
        tmp.write_text(json.dumps(fields,ensure_ascii=False),'utf8')
        os.replace(tmp,path)
    except OSError:
        pass


def verify(items,config):
    if not 2<=len(items)<=48:
        raise ValueError('联合分析需要 2 到 48 个样本。')
    identity=identify(items,config.get('source_root'))
    progress=config.get('progress')
    command=[str(config.get('python') or sys.executable),'-B','-X','utf8',str(Path(__file__).with_name('batch_probe.py'))]
    request=json.dumps(items,default=str,ensure_ascii=True)
    # The only progress messages are per-library records from a trusted local worker.
    try:
        import threading
        with subprocess.Popen(command,env=sk._execution_env(),stdin=subprocess.PIPE,stdout=subprocess.PIPE,
                              stderr=subprocess.DEVNULL,encoding='utf-8',creationflags=getattr(subprocess,'CREATE_NO_WINDOW',0)) as proc:
            timer=threading.Timer(1200,proc.kill)
            timer.daemon=True
            timer.start()
            try:
                proc.stdin.write(request)
                proc.stdin.close()
                result=None
                for line in proc.stdout:
                    row=json.loads(line)
                    if 'index' in row:
                        record(progress,**row,detail='正在检查样本矩阵、条码和基因 ID')
                    else:
                        result=row
                proc.wait()
            finally:
                timer.cancel()
    except (OSError,UnicodeError,json.JSONDecodeError):
        raise ValueError('多样本核验进程未返回有效结果，请检查本地计算环境。') from None
    if proc.returncode or not result:
        raise ValueError('联合预检超时或被系统停止，请核对可用内存和样本数量。')
    if 'error' in result:
        raise ValueError(result['error'])
    samples=result['samples']
    n=sum(x['n_cells'] for x in samples)
    entries=sum(x['n_stored_values'] for x in samples)
    estimate=sk._h5_resource_estimate(n,entries,sum(f['bytes'] for i in identity for f in i['files'].values()))
    total,available=sk._system_memory()
    warnings=['按样本独立质控，按共同基因 ID 合并，联合 PCA 和 Leiden 未校正批次。请确认样本物种、参考基因组及来源一致。']
    if available:
        estimate['available_ram_mib']=available//sk._MIB
        if estimate['available_ram_mib']<estimate['estimated_ram_mib']:
            warnings.append(f"按过滤前规模估算需 {estimate['estimated_ram_mib']:,} MiB 内存，目前可用 {estimate['available_ram_mib']:,} MiB。请关闭其他大型任务，先检查预计保留率。")
    if total:
        estimate['total_ram_mib']=total//sk._MIB
    if any(s.get('rna_projection')=='gene_expression_only' for s in samples):
        warnings.append('含多模态 H5。本流程仅取 Gene Expression 部分。')
    if any(not s['mitochondrial_features'] for s in samples):
        warnings.append('部分样本未找到 MT- 基因，线粒体比例无法评估。')
    if any(s.get('preset_pass',s['n_cells'])<s['n_cells']*.5 for s in samples):
        warnings.append('部分样本按预设阈值预计保留不足一半。建议先审查各样本分布，必要时修订计划。')
    return dict(status='WARN',stage='input_validation',actual_analysis=False,format='10x_joint',
                detail=f"已核验 {len(samples)} 个样本，合计 {n:,} 个细胞，{result['n_features']:,} 个共同基因。",
                rules=['rna.input.format.v1'],files=identity,input_sha256=sk._fingerprint(identity),
                n_samples=len(samples),n_cells=n,n_stored_values=entries,resources=estimate,warnings=warnings,**result)


def stage_joint(items,ids,expected,stage,python,progress):
    if [v['sample_id'] for v in items]!=[v['sample_id'] for v in expected['samples']]:
        raise ValueError('选定样本和核验清单不一致。')
    records=[]
    for i,(item,ident,info) in enumerate(zip(items,ids,expected['samples'],strict=True)):
        record(progress,index=i+1,count=len(items),name=item['sample_id'],detail='复核计数文件摘要并准备联合输入')
        folder=stage/f's{i+1:02}'
        folder.mkdir()
        source=sk._stage_inputs(item['paths'],ident['files'],folder)
        source,_=sk._stage_h5_projection(source,{'accepted_input':info},python,folder)
        records.append([item['sample_id'],str(source),'joint','local'])
    sheet=stage/'joint.csv'
    with sheet.open('w',encoding='utf-8',newline='') as fh:
        w=csv.writer(fh)
        w.writerow(['sample_id','counts_path','dataset_id','source'])
        w.writerows(records)
    record(progress,index=len(items),count=len(items),name='',detail='正在逐样本质控并按共同基因进行联合降维、聚类和标记基因分析')
    return sheet


def check_result(output,expected,audit,review):
    samples=audit.get('sample_qc',[])
    shape=[(s['sample_id'],s['n_cells']) for s in expected['samples']]
    if (len(samples)!=expected['n_samples'] or shape!=[(s['sample_id'],s['n_cells_input']) for s in samples]
        or any(not s['n_cells_kept'] for s in samples)
        or sum(s['n_cells_kept'] for s in samples)!=audit['n_cells_kept']
        or expected['n_features']!=audit['n_genes_input']
        or audit.get('integration',{}).get('batch_corrected') is not False):
        raise ValueError('逐样本质控或共同基因记录与计划不一致。')
    for fname in ('sample_qc.tsv','feature_alignment.tsv','cells.tsv'):
        if not (output/fname).is_file():
            raise ValueError(f'联合分析缺少 {fname}。')
    from collections import Counter
    counts=Counter()
    seen=set()
    with (output/'cells.tsv').open(encoding='utf-8-sig',newline='') as stream:
        for row in csv.DictReader(stream,delimiter='\t'):
            if not row['barcode_raw'] or row['cell_id'] in seen:
                raise ValueError('细胞身份重复或条码丢失。')
            seen.add(row['cell_id'])
            counts[row['sample_id']]+=1
    if dict(counts)!={s['sample_id']:s['n_cells_kept'] for s in samples}:
        raise ValueError('细胞和样本归属不完整。')
    review.update(n_samples=len(samples),sample_qc=samples,feature_alignment=audit['feature_alignment'],integration=audit['integration'])
    # Do not leave a manifest pointing at deleted staging paths.
    (output/'samples.csv').unlink(missing_ok=True)

