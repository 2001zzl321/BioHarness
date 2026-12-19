import React,{useEffect,useMemo,useRef,useState} from 'react'
import {ArrowRight,Check,CircleAlert,FileText,FlaskConical,FolderOpen,Layers3,Plus,UploadCloud,Workflow,X} from 'lucide-react'
import {Motif} from './studio'
import {droppedFiles,fileSize} from './view'
import {addFiles,compareMatrices,duplicateChecks,initialInput,inspectInput,MAX_SAMPLES} from './rnaInput'
import './RNAImport.css'

function FileList({items,disabled,onRemove,bundle}){
  return <ul className="files chosen-files" aria-label="已选择的文件">{items.map((item,i)=>{
    const alias=bundle?.[i]?.path
    return <li className="file-entry" key={i}><FileText size={14}/><span>
      <strong title={item.path}>{item.path}</strong><small>{fileSize(item.file.size)}</small>
      {alias && alias!==item.path && <small title={alias}>→ {alias}</small>}</span>
      <button type="button" className="icon-button" aria-label={'移除 '+item.path} disabled={disabled} onClick={()=>onRemove(i)}><X size={14}/></button></li>
  })}</ul>
}

function Sample({sample,index,edit,disabled,remove,addParts}){
  const {name,format,enabled,entries,errors,size,bundle}=sample
  const needsParts=errors.some(e=>e.startsWith('缺少'))
  return <div className={'rna-sample'+(enabled?(errors.length?' has-issue':''):' excluded')}>
    <div className="rna-sample-line">
      <input type="checkbox" checked={enabled} disabled={disabled} aria-label={'纳入样本 '+name} onChange={e=>edit({enabled:e.target.checked})}/>
      <input aria-label={'样本 '+(index+1)+' 名称'} title="修改样本名会更新提交路径，原文件不变" type="text" maxLength={100}
        value={name} placeholder="填写样本名" disabled={disabled||!enabled} onChange={e=>edit({name:e.target.value})}/>
      <span className="rna-format">{format==='H5'?'10x H5':'MEX '+entries.length+'/3'}</span>
      <small>{fileSize(size)}</small>
      <span className="rna-status">{enabled?(errors.length?<><CircleAlert size={13}/>需处理</>:<><Check size={14}/>已齐全</>):'已排除'}</span>
      <button className="icon-button" title="从清单移除此样本" aria-label={'移除样本 '+name} type="button" disabled={disabled} onClick={remove}><X size={15}/></button>
    </div>
    {enabled&&errors.length>0&&<div className="rna-sample-errors">
      <span>{errors.join('　')}</span>{needsParts&&<button type="button" className="button small" disabled={disabled} onClick={addParts}>补文件</button>}
    </div>}
    <details className="rna-parts">
      <summary title={entries[0].path}>查看文件　{entries[0].path}{entries.length>1&&' 等 '+entries.length+' 件'}</summary>
      <FileList items={entries} bundle={bundle} disabled={disabled} onRemove={i=>entries.length===1?remove():edit({entries:entries.filter((_,j)=>j!==i)})}/>
    </details>
  </div>
}

function summaryTitle(rows) {
  const active=rows.filter(x=>x.enabled)
  const accession=active[0].entries[0].path.match(/GSE\d+/i)?.[0]
  if(active.length===1)return (active[0].format==='H5'?active[0].entries[0].file.name:active[0].name+' · RNA 分析').slice(0,100)
  const name=accession&&active.every(g=>g.entries[0].path.toLowerCase().includes(accession.toLowerCase()))?accession.toUpperCase():'RNA'
  return name+' · '+active.length+' 个样本联合分析'
}

function UploadStatus({value}){
  const ratio=value.bytes/value.total
  return <div className="rna-progress" role="status">
    <div><strong>{value.stage}{value.parts>1&&' · 第 '+value.part+' / '+value.parts+' 批'}</strong>
      <small>{fileSize(value.bytes)} / {fileSize(value.total)}　{Math.floor(ratio*100)}%</small>
    </div>
    <progress value={value.bytes} max={value.total} aria-label="上传进度"/>
  </div>
}

export function NewRun({onCreate,onDemo,busy,online,demoAvailable,reportError,replacement}){
  const fileInput=useRef(null),folderInput=useRef(null),partsInput=useRef(null),target=useRef(null)
  const [title,setTitle]=useState(replacement?.title||'')
  const [question,setQuestion]=useState(replacement?.question||'')
  const [profile,setProfile]=useState(replacement?.options?.params?.annotation_profile==='pbmc'?'pbmc':'exploratory')
  const [reviewPlan,setReviewPlan]=useState(replacement?.options?.approve_plan!==false)
  const [selection,setSelection]=useState(initialInput)
  const [over,setOver]=useState(false),depth=useRef(0)
  const [reading,setReading]=useState(false),[upload,setUpload]=useState(null)
  const [issueFilter,setIssueFilter]=useState(false)
  const [checked,setChecked]=useState(null)
  const checks=useMemo(()=>duplicateChecks(selection.groups),[selection.groups])
  const comparing=checks.length>0&&checked?.forChecks!==checks
  const info=useMemo(()=>inspectInput(selection,checks.length&&!comparing?checked?.duplicates:undefined),[selection,checks,checked,comparing])
  const disabled=busy||reading
  const visible=issueFilter&&info.incomplete.length?info.incomplete:info.groups
  const hasInput=selection.groups.length+selection.notes.length>0
  const canSubmit=info.valid&&online&&!disabled&&!comparing
  useEffect(()=>{
    if(!checks.length)return
    const ctrl=new AbortController()
    compareMatrices(checks,ctrl.signal).then(duplicates=>{
      if(!ctrl.signal.aborted)setChecked({forChecks:checks,duplicates})
    }).catch(()=>{
      if(!ctrl.signal.aborted)setChecked({forChecks:checks,failed:true})
    })
    return ()=>ctrl.abort()
  },[checks])
  function add(items,id){
    reportError('');setIssueFilter(false)
    setSelection(s=>addFiles(s,items,id))
  }
  function pick(event,id=null){
    const files=[...event.target.files]
    event.target.value=''
    if(files.length)add(files.map(file=>({file,path:file.webkitRelativePath||file.name})),id)
  }
  async function drop(event){
    event.preventDefault()
    depth.current=0;setOver(false)
    if(disabled)return
    setReading(true)
    try {add(await droppedFiles(event.dataTransfer.items,event.dataTransfer.files))}
    catch {reportError('未能读取拖入的目录，请改用“选择文件夹”。')}
    finally {setReading(false)}
  }
  function changeGroups(update){
    setSelection(s=>({...s,groups:update(s.groups)}))
  }
  async function submit(event){
    event.preventDefault()
    if(!canSubmit)return
    const description=question.trim()||(info.count>1?
      '请核对各样本的质量和保留率，合并后统一聚类，检查不同样本在各簇的分布并复核结果。':'对这批单细胞 RNA 数据进行质控、聚类和结果复核。')
    try {
      await onCreate({title:title.trim()||summaryTitle(info.groups),question:description,
        options:{approve_plan:reviewPlan,params:{...replacement?.options?.params,annotation_profile:profile}}},
        info.entries,setUpload)
    } finally {setUpload(null)}
  }
  return <main className="main-content new-run rna-import" id="main-content" tabIndex={-1}>
    <div className="new-run-inner">
      <div className="studio-intro"><div><span><Workflow size={15}/> RNA 研究工作区</span>
        <h1>{replacement?'更换输入文件':'开始单细胞分析'}</h1>
        <p>{replacement?'新建任务并沿用原来的分析设置。之前的记录仍可查看。':'导入一个或多个样本，核对清单后统一聚类。'}</p></div><Motif/></div>
      <form className="create-form" onSubmit={submit}>
        <div className={'dropzone'+(over?' dropping':'')}
          onDragEnter={e=>{e.preventDefault();if(++depth.current===1)setOver(true)}} onDragOver={e=>e.preventDefault()}
          onDragLeave={()=>{depth.current=Math.max(0,depth.current-1);if(!depth.current)setOver(false)}} onDrop={drop}>
          <span className="upload-icon"><UploadCloud size={24} strokeWidth={1.6}/></span>
          <div><strong>{reading?'正在读取目录…':'拖入 GEO 总目录、样本文件夹或文件'}</strong>
            <p>可多次添加不同位置的样本。支持 10x H5 和 MEX 三件套，含 .gz 和样本前缀。</p></div>
          <div className="pick-buttons">
            <button className="button small" type="button" disabled={disabled} onClick={()=>folderInput.current?.click()}><FolderOpen size={15}/>选择文件夹</button>
            <button className="button small" type="button" disabled={disabled} onClick={()=>fileInput.current?.click()}><Plus size={14}/>选择文件</button>
          </div>
          <input ref={fileInput} onChange={e=>pick(e)} type="file" multiple hidden aria-label="添加输入文件"/>
          <input ref={folderInput} onChange={e=>pick(e)} type="file" multiple webkitdirectory="" hidden aria-label="添加输入文件夹"/>
          <input ref={partsInput} onChange={e=>pick(e,target.current)} type="file" multiple hidden aria-label="补充此样本的文件"/>
        </div>
        {selection.ignored.length>0&&<details className="rna-skip">
          <summary>本次跳过 {selection.ignored.length} 个非计数文件{!hasInput?'，尚未识别到 10x 样本':''}</summary>
          <p>目录中仅收集 RNA 计数文件。样本表或研究资料请通过“选择文件”另加。H5AD 和整包 ZIP 暂不适用于此入口。</p>
          <p>{selection.ignored.slice(0,10).join('、')}{selection.ignored.length>10?' 等':''}</p>
        </details>}
        {hasInput&&<section className="rna-manifest" aria-label="样本清单">
          <header>
            <div aria-live="polite"><Layers3 size={16}/><strong>{info.count>1?'联合分析':'样本清单'}</strong>
              <span>已选 {info.count} / {info.groups.length} 个样本 · {info.entries.length} 件 · {fileSize(info.size)}</span></div>
            <div>{info.groups.length>1&&<button type="button" className="text-button" disabled={disabled}
              onClick={()=>changeGroups(rows=>rows.map(g=>({...g,enabled:info.count!==info.groups.length})))}>
              {info.count===info.groups.length?'取消全选':'全选'}</button>}
              <button type="button" className="text-button" disabled={disabled} onClick={()=>{setSelection(initialInput());setIssueFilter(false)}}>清空</button>
            </div>
          </header>
          {info.groups.length>0&&<>
            <div className="rna-summary">
              <span>{info.count>1?'按样本保留来源，合并后统一聚类。请排除同一文库的重复导出。':'可编辑样本名或继续添加文件夹。'}</span>
              {info.incomplete.length>0&&<button className="text-button" type="button" onClick={()=>setIssueFilter(!issueFilter)}>
                {issueFilter?'查看全部':'仅看需处理的 '+info.incomplete.length+' 个样本'}</button>}
            </div>
            <div className="rna-rows">
              {visible.map(g=><Sample key={g.id} sample={g} index={info.groups.indexOf(g)} disabled={disabled}
                edit={patch=>changeGroups(rows=>rows.map(row=>row.id===g.id?{...row,...patch}:row))}
                remove={()=>changeGroups(rows=>rows.filter(row=>row.id!==g.id))}
                addParts={()=>{target.current=g.id;partsInput.current?.click()}}/>)}
            </div>
          </>}
          {selection.notes.length>0&&<div className="rna-context"><small>本地参考附件</small>
            <FileList items={selection.notes} disabled={disabled} onRemove={i=>setSelection(s=>({...s,notes:s.notes.filter((_,j)=>i!==j)}))}/></div>}
          {info.problems.length>0&&<div role="alert" className="rna-errors">{info.problems.slice(0,3).join(' ')}</div>}
          {comparing&&<div role="status" className="rna-summary">正在对比同等大小的矩阵内容…</div>}
          {!comparing&&checks.length>0&&checked?.failed&&<div className="rna-errors">本地快速去重未完成，提交后将由服务校验。</div>}
        </section>}
        <details className="rna-guide">
          <summary>如何准备多个样本？　每次最多 {MAX_SAMPLES} 个</summary>
          <p>每个样本一个文件夹，放入 matrix.mtx、features.tsv（或 genes.tsv）和 barcodes.tsv。也可在同一目录放入以不同样本名开头的三件套，例如 A_matrix.mtx.gz、A_features.tsv.gz、A_barcodes.tsv.gz。</p>
          <p>多个单独的 H5 文件可同时选取。普通同名三件套请按样本分次添加，或直接选择上层目录。请核对样本均来自同一物种、可兼容的基因参考。合并聚类不等于批次校正。</p>
          <p>单样本 MEX 矩阵最多 200 MiB，10x H5 最多 280 MiB。总量接近 1 GiB 时自动分批传输。联合分析上限为 20 万个细胞和 3 亿个稀疏存储值。</p>
        </details>
        <div className="rna-options">
          <label className="field project-title" htmlFor="run-title"><span>任务名称</span>
            <input id="run-title" value={title} onChange={e=>setTitle(e.target.value)} placeholder={info.count?summaryTitle(info.groups):'自动按样本命名'} maxLength={100} disabled={disabled}/></label>
          <label className="field" htmlFor="profile"><span>初步注释</span>
            <select id="profile" value={profile} onChange={e=>setProfile(e.target.value)} disabled={disabled}>
              <option value="exploratory">探索聚类</option><option value="pbmc">人类 PBMC 标记</option>
            </select>
          </label>
        </div>
        <label className="field" htmlFor="research-question"><span>研究问题</span><textarea id="research-question" rows={2} maxLength={5000} value={question} disabled={disabled}
          onChange={e=>setQuestion(e.target.value)} placeholder="例如，检查各样本的质量并联合聚类，复核上皮细胞注释后再分析拟时序。"/></label>
        {upload&&<UploadStatus value={upload}/>}
        <div className="create-actions">
          <label className="plan-check"><input type="checkbox" checked={reviewPlan} onChange={e=>setReviewPlan(e.target.checked)} disabled={disabled}/>分析前复核方案</label>
          <button className="button primary" disabled={!canSubmit}>{upload?'正在提交…':info.count>1?'合并 '+info.count+' 个样本并分析':'创建分析任务'}<ArrowRight size={17}/></button>
        </div>
      </form>
      <div className="example-row"><span className="file-icon"><FlaskConical size={19}/></span>
        <div><strong>公开 PBMC3k 示例</strong><p>{online&&!demoAvailable?'本地示例尚未就绪。':'使用随包样本体验完整流程。'}</p></div>
        <button className="text-button" disabled={!online||!demoAvailable||disabled} onClick={onDemo}>运行示例<ArrowRight size={15}/></button>
      </div>
    </div>
  </main>
}

