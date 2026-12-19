import React, {useEffect, useRef, useState} from 'react'
import {ArrowLeftRight, Check, CircleAlert, ClipboardList, Download, History, Play, RotateCcw, SlidersHorizontal} from 'lucide-react'
import {Modal} from './panels'
import {api} from './client'
import {date, number} from './view'
import './Pseudobulk.css'

const fields = {
  min_cells: ['每供体每组最少细胞',20,3,5000,1],
  min_cpm: ['最低 CPM',1,0.01,100,'any'],
  fdr: ['FDR 上限',0.05,0.001,0.25,'any'],
  log2fc: ['最低 |log₂FC|',0.5,0,5,'any']
}
const arms = {A:'A',B:'B',both:'纳入两群',exclude:'排除'}
const states = {queued:'等待资源',running:'计算中',completed:'已完成',failed:'失败',cancelled:'已取消'}
const running = job => ['running','queued'].includes(job?.status)
const engineName = (key,paired) => key==='limma'?'voom + limma':paired?'logCPM 配对 t 检验':'logCPM Welch 检验'
const donorPattern = /^[\p{L}\p{N}][\p{L}\p{N}._-]{0,63}$/u
const donorKey = id => id.trim().toLowerCase()

function compatible(a,b) {
  if (!a || !b || a.id===b.id) return false
  if (a.subset_job || b.subset_job) return a.subset_job===b.subset_job
  return !a.clusters.some(c=>b.clusters.includes(c))
}
function cells(sample,group) {
  if (!group) return null
  if (group.subset_job) return sample.subs?.[group.id] ?? null
  if (!sample.clusters) return null
  return group.clusters.reduce((n,id)=>n+(sample.clusters[id]||0),0)
}

function makeDesign(data,initial={}) {
  const mismatch=initial.binding && initial.binding!==data.binding
  const choices=mismatch ? [] : (initial.groups||[]).map(x=>typeof x==='string'?x:x.id)
  const dual=choices.length===2
  const groups=(dual?choices:[choices[0]]).map(id=>data.groups.some(g=>g.id===id)?id:'')
  const rows=data.samples.map(({sample_id})=>{
    const record=!mismatch && initial.rows?.find(r=>r.sample_id===sample_id)
    return {sample_id,donor:record?.donor||'',arm:record?.arm||(dual?'both':'')}
  })
  const values=Object.fromEntries(Object.entries(fields).map(([k,f])=>[k,initial[k]??initial.params?.[k]??f[1]]))
  return {...values,binding:data.binding,groups,rows,paired:dual||!!initial.paired,ora:!!initial.ora,
    engine:data.engines.includes(initial.engine)?initial.engine:data.engines.includes('limma')?'limma':'welch'}
}

// Show the actual number of donor-level replicates after summing technical
// replicates. The worker checks counts and repeats this validation at execution.
function inspect(data,design) {
  const {rows,paired,min_cells}=design
  const groups=design.groups.map(id=>data.groups.find(g=>g.id===id))
  const dual=groups.length===2
  const sides=['A','B']
  const donors=new Map()
  const included=rows.filter(r=>r.arm!=='exclude')
  const invalid=included.filter(r=>!donorPattern.test(r.donor.trim()))
  const pending=rows.filter(r=>!r.arm).length
  const counts=data.samples.map(s=>groups.map(g=>cells(s,g)))
  let missing=false
  rows.forEach(({donor,arm},i)=>{
    if (!donorPattern.test(donor.trim()) || !arm || arm==='exclude') return
    const key=donorKey(donor)
    if (!donors.has(key)) donors.set(key,{})
    const value=donors.get(key)
    for (const k of dual?sides:[arm]) {
      const n=counts[i][dual?sides.indexOf(k):0]
      if (n==null) missing=true
      value[k]=(value[k]||0)+(n??0)
    }
  })
  const retained={A:0,B:0}
  const removed=new Set()
  let overlap=false, incomplete=false
  for (const [d,counts] of donors) {
    if (paired && (counts.A==null || counts.B==null)) incomplete=true
    if (!paired && counts.A!=null && counts.B!=null) overlap=true
    const use=sides.filter(side=>counts[side]>=Number(min_cells))
    if (!use.length || (paired && use.length!==2)) removed.add(d)
    else use.forEach(k=>retained[k]++)
  }
  const invalidField=Object.entries(fields).find(([key,[,,lo,hi,step]])=>{
    const v=Number(design[key])
    return design[key]==='' || !Number.isFinite(v) || v<lo || v>hi || (step===1 && !Number.isInteger(v))
  })
  let error=''
  if (!groups.every(Boolean)) error=dual?'选择两组互不重叠的细胞。':'请选择要比较的细胞群。'
  else if (dual&&!compatible(...groups)) error='细胞群重叠或亚簇版本不同，请重新选择。'
  else if (invalidField) error=invalidField[1][0]+' 超出范围，请核对参数。'
  else if (rows.length<(paired&&dual?3:6)) error=dual?'双群配对至少需要 3 位供体。':'单群两条件至少需要 6 份样本。'
  else if (pending) error='还有 '+pending+' 份样本待分组，请指定条件或排除。'
  else if (invalid.length) error='请核对 '+invalid.length+' 份样本的供体编号。用字母或数字开头，可含 . _ -，最长 64 字。'
  else if (incomplete) error='条件配对需为每位供体同时填写 A、B 条件。请补齐或排除未配对样本。'
  else if (overlap) error='同一供体出现在两组。请切换到配对设计或核对编号。'
  else if (missing) error='样本内细胞数缺失，请刷新选群后重试。'
  else if (Math.min(retained.A,retained.B)<3) error=paired?'过滤后至少需要 3 对完整供体。':'过滤后 A、B 组各需至少 3 位独立供体。'
  return {groups,dual,counts,retained,removed,pending,error,missing,excluded:rows.length-included.length}
}

function GroupPicker({value,groups,label,other,onSelect}) {
  const selected=groups.find(x=>x.id===value)
  const sections=new Map()
  for (const g of groups) {
    const header=g.subset_job?'重聚类 '+g.subset_job.slice(0,8)+' · '+g.parent_names.join(' / '):
      {type:'细胞类型',subtype:'细胞亚型',cluster:'原始簇'}[g.kind]
    if (!sections.has(header)) sections.set(header,[])
    sections.get(header).push(g)
  }
  return <label>{label}
    <select aria-label={label} value={value} onChange={e=>onSelect(e.target.value)}>
      <option value="">请选择细胞群或亚簇</option>
      {[...sections].map(([title,list])=><optgroup label={title} key={title}>
        {list.map(g=><option key={g.id} value={g.id} disabled={!!other&&!compatible(g,other)}>
          {g.name} · {number(g.n_cells)} 个{g.subset_job?' · '+g.subset_job.slice(0,8):''}
        </option>)}
      </optgroup>)}
    </select>
    {selected&&<small>{selected.source} · 原始簇 {selected.clusters.join('、')}{selected.subset_job&&' · 版本 '+selected.subset_job.slice(0,8)}</small>}
  </label>
}

function PasteDesign({rows,dual,apply}) {
  const [buffer,set]=useState('')
  const [error,fail]=useState('')
  const [note,show]=useState('')
  function importTable() {
    const table=new Map()
    const lines=buffer.split(/\r?\n/).filter(x=>x.trim())
    if (lines.length && /^sample_id[\t,]/i.test(lines[0].trim())) lines.shift()
    for (const line of lines) {
      const [sample_id,donor,group,extra]=line.split(line.includes('\t')?'\t':',').map(x=>x.trim())
      const arm={A:'A',B:'B',BOTH:'both',EXCLUDE:'exclude','排除':'exclude'}[group?.toUpperCase() || (dual?'BOTH':'')]
      if (!rows.some(r=>r.sample_id===sample_id)) return fail('找不到样本 '+sample_id+'。请核对编号。')
      if (table.has(sample_id)) return fail('样本 '+sample_id+' 出现多次，请保留一行。')
      if (extra!=null || !(dual?['both','exclude']:['A','B','exclude']).includes(arm)) return fail('请检查 '+sample_id+' 的条件和列数。')
      if (arm!=='exclude'&&!donorPattern.test(donor||'')) return fail('请核对 '+sample_id+' 的匿名供体编号。')
      table.set(sample_id,{sample_id,donor:arm==='exclude'?'':donor,arm})
    }
    if (!table.size) return fail('请先粘贴分组表。')
    apply(rows.map(r=>table.get(r.sample_id)||r))
    set('');fail('');show('已更新 '+table.size+' 份样本。其余样本保持原样。')
  }
  return <details className="pb-paste"><summary><ClipboardList size={14}/> 从表格粘贴供体和条件</summary>
    <p>按样本编号匹配，列用制表符或逗号隔开。{dual?'双群配对可省略第 3 列，填 exclude 排除。':'条件填 A、B 或 exclude。'} 可省略表头。</p>
    <textarea aria-label="粘贴分组表" rows={3} value={buffer} placeholder={'sample_id\tdonor\tarm\nS01\tD01\t'+(dual?'both':'A')+'\nS02\tD02\t'+(dual?'both':'B')}
      onChange={e=>{set(e.target.value);fail('');show('')}}/>
    <button className="button small" type="button" onClick={importTable}>应用分组表</button>
    <span role="status">{error||note}</span>
  </details>
}

function SampleTable({data,design,preview,change}) {
  const {counts,dual,removed,missing}=preview
  const {rows}=design
  function edit(i,fields) {
    change({rows:rows.map((r,j)=>i===j?{...r,...fields}:r)})
  }
  function autofill() {
    change({rows:rows.map((r,i)=>({...r,donor:r.arm==='exclude'?'':'D'+String(i+1).padStart(2,'0')}))})
  }
  const hints=data.donor_hints
  const repeated=hints&&hints.donors<rows.length
  const hasIds=rows.some(r=>r.donor)
  const split=!!hints&&rows.some((r,i)=>r.arm!=='exclude'&&r.donor&&rows.slice(0,i).some(o=>
    o.arm!=='exclude'&&o.donor&&hints.by_sample[o.sample_id].donor===hints.by_sample[r.sample_id].donor&&donorKey(o.donor)!==donorKey(r.donor)))
  function useGeo(){
    change({rows:rows.map(r=>({...r,donor:r.arm==='exclude'?'':hints.by_sample[r.sample_id].donor}))})
  }
  return <>
    <div className="pb-line">
      <h3><span>02</span> 样本与供体</h3>
      <small>{rows.length} 份样本 · 排除 {preview.excluded} 份</small>
      {hasIds?<button type="button" className="text-button" onClick={()=>change({rows:rows.map(r=>({...r,donor:''}))})}>清空供体编号</button>:
        hints?<button type="button" className="text-button" onClick={useGeo}>带入 GEO 供体编号</button>:
        <button type="button" className="text-button" onClick={autofill} disabled={design.paired&&!dual}>每样本独立供体 · 自动编号</button>}
    </div>
    <p>同一供体的技术重复请填写相同编号，系统按供体与{dual?'细胞群':'条件'}合并原始计数。{design.paired&&'配对须同时填写两侧。任一侧细胞不足时排除整对。'}</p>
    {hints&&<details className="pb-geo">
      <summary>{hints.accession} · {rows.length} 份 RNA 样本匹配 {hints.donors} 个供体编号{repeated?' · 存在同一供体的多份样本':''}</summary>
      <p>按本机缓存的 GEO RNA 标题逐一匹配。请核对来源和取样关系。带入后可编辑，不会指定研究条件。</p>
      <div>{Object.entries(hints.by_sample).map(([sid,h])=><a key={sid} href={'https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc='+h.gsm} target="_blank" rel="noreferrer">{sid} → {h.donor} · {h.gsm}</a>)}</div>
    </details>}
    {split&&<p className="pb-warn" role="alert">同一 GEO 供体被分成不同编号。请核对原始记录，避免把重复取样当作独立供体。</p>}
    <PasteDesign key={dual?'dual':'single'} rows={rows} dual={dual} apply={rows=>change({rows})}/>
    <div className="pb-scroll" tabIndex={0} aria-label="分组表">
      <table><thead><tr><th>样本编号</th><th>{dual?'A / B 细胞':'目标细胞'}</th><th>匿名供体</th><th>{dual?'参与配对':'样本条件'}</th></tr></thead>
        <tbody>{rows.map(({sample_id,donor,arm},i)=>{
          const skipped=arm==='exclude'
          const filtered=!skipped&&!missing&&removed.has(donorKey(donor))
          return <tr key={sample_id} className={skipped?'skipped':filtered?'filtered':''}>
            <td>{sample_id}{hints&&<small>GEO · {hints.by_sample[sample_id].donor}</small>}{filtered&&<small>预估会被过滤</small>}</td>
            <td>{counts[i].map(n=>n==null?'—':number(n)).join(' / ')}</td>
            <td><input aria-label={sample_id+' 供体'} value={donor} type="text" disabled={skipped} placeholder="如 D01" maxLength={64}
              aria-invalid={!skipped&&!!donor&&!donorPattern.test(donor.trim())} onChange={e=>edit(i,{donor:e.target.value})}/></td>
            <td><div className="pb-seg" role="group" aria-label={sample_id+' 条件'}>
              {(dual?['both','exclude']:['A','B','exclude']).map(k=><button key={k} type="button" aria-pressed={arm===k}
                aria-label={sample_id+' '+arms[k]} data-arm={k} onClick={()=>edit(i,{arm:k})}>{arms[k]}</button>)}
            </div></td>
          </tr>
        })}</tbody>
      </table>
    </div>
  </>
}

function Designer({data,design,set,run,busy,error}) {
  const [verified,confirm]=useState(false)
  const preview=inspect(data,design)
  const {groups,dual,retained,removed}=preview
  const {paired,rows}=design
  function change(part) {
    confirm(false)
    set({...design,...part})
  }
  function mode(two) {
    if (two===dual) return
    change({groups:two?[design.groups[0],'']:[design.groups[0]],paired:two,
      rows:rows.map(r=>({...r,arm:r.arm==='exclude'?'exclude':two?'both':''}))})
  }
  function submit() {
    if (!verified||busy||preview.error) return
    const params=Object.fromEntries(Object.keys(fields).map(k=>[k,Number(design[k])]))
    run({...design,...params,rows:rows.map(r=>({...r,donor:r.arm==='exclude'?'':r.donor.trim()}))})
  }
  return <>
    <fieldset disabled={busy} className="pb-design">
      <section>
        <div className="pb-line"><h3><span>01</span> 比较对象</h3>
          <div className="pb-seg">
            <button type="button" aria-pressed={!dual} onClick={()=>mode(false)}>单群 · 两种条件</button>
            <button type="button" aria-pressed={dual} onClick={()=>mode(true)}>双群 · 供体内配对</button>
          </div>
        </div>
        <p>{dual?'在同一供体内比较两个不重叠的群。两亚簇需来自同一次重聚类。':'在同一个细胞群内比较 A 和 B 条件。请按研究设计填写每份样本的分组。'}</p>
        <div className="pb-groups">
          <GroupPicker label={dual?'A · 目标群':'目标细胞群'} value={design.groups[0]} groups={data.groups}
            onSelect={id=>change({groups:dual?[id,compatible(data.groups.find(g=>g.id===id),groups[1])?design.groups[1]:'']:[id]})}/>
          {dual?<><button type="button" className="icon-button" disabled={!groups.every(Boolean)} aria-label="交换两群" onClick={()=>change({groups:[...design.groups].reverse()})}><ArrowLeftRight size={15}/></button>
            <GroupPicker label="B · 对照群" value={design.groups[1]} groups={data.groups} other={groups[0]}
              onSelect={id=>change({groups:[design.groups[0],id]})}/></>:
            <label>研究设计<select value={paired?'paired':'independent'} onChange={e=>change({paired:e.target.value==='paired'})}>
              <option value="independent">独立供体 · 两组不同人</option>
              <option value="paired">同一供体 · 两个条件配对</option>
            </select><small>{paired?'同一个人的 A、B 样本填相同供体编号。':'A、B 条件之间不能出现同一供体。'}</small></label>}
        </div>
        {groups.some(g=>g?.source==='候选待核'||g?.parent_sources?.includes('候选待核'))&&<p className="pb-warn">所选对象含未确认标签，请先核对细胞身份。</p>}
        <SampleTable data={data} design={design} preview={preview} change={change}/>
      </section>
      <aside>
        <h3><span>03</span> 供体预检</h3>
        <div className="pb-coverage">
          {['A','B'].map(side=><div key={side}><span>{side} 组</span><strong>{preview.missing?'—':retained[side]}</strong> 位</div>)}
          <small>{paired?'两侧均过线才计入，至少 3 对供体。':'每组至少 3 位供体。'}{removed.size>0&&!preview.missing&&'预计剔除 '+removed.size+' 位。'}</small>
        </div>
        <p>按已填写的分组和细胞下限预估。实际纳入数以原始计数核验为准。</p>
        <h3><SlidersHorizontal size={15}/> 统计方法与阈值</h3>
        <label>分析引擎<select value={design.engine} onChange={e=>change({engine:e.target.value})}>
          {data.engines.map(e=><option value={e} key={e}>{engineName(e,paired)}</option>)}
        </select></label>
        <p>{design.engine==='limma'?'使用本机 R 进行建模。':'探索性分析，低重复数时谨慎解读。'}正 log₂FC 表示 A 组较高。</p>
        <p>原始计数按供体汇总。基因需在至少较小组供体数的文库中达到最低 CPM。阈值均为可改的探索设置。</p>
        <div className="pb-fields">{Object.entries(fields).map(([k,[label,,lo,hi,step]])=>
          <label key={k}>{label}<input type="number" min={lo} max={hi} step={step} value={design[k]} onChange={e=>change({[k]:e.target.value})}/>
            <small>{lo} – {hi}</small></label>)}</div>
        <button className="text-button" type="button" onClick={()=>change(Object.fromEntries(Object.entries(fields).map(([k,v])=>[k,v[1]])))}>
          <RotateCcw size={13}/> 恢复默认阈值</button>
        <label className="pb-check"><input type="checkbox" checked={design.ora} onChange={e=>change({ora:e.target.checked})}/>联动人类 Reactome 功能富集</label>
        <p>差异检验做 BH 校正。选择富集后，以入检基因为背景，按 A、B 两个方向分别计算。</p>
      </aside>
    </fieldset>
    <footer>
      <div>{error&&<p className="pb-warn" role="alert">{error}</p>}
        {preview.error?<div role="status" className="pb-reason"><CircleAlert size={15}/>{preview.error}</div>:
          <label className="pb-check"><input type="checkbox" checked={verified} disabled={busy} onChange={e=>confirm(e.target.checked)}/>
            已核对供体编号、组别与比较方向，技术重复已归入同一供体。</label>}
      </div>
      <button type="button" className="button primary" disabled={busy||!verified||!!preview.error} onClick={submit}>
        <Play size={14}/>{busy?'正在提交…':design.ora?'运行差异与富集':'运行多样本差异'}</button>
    </footer>
  </>
}

const fmt=n=>typeof n==='number'?String(+n.toPrecision(4)):n??'—'
function Report({job,runId,data,reuse,cancel}) {
  const [index,select]=useState(0)
  const design=job.design
  const link=name=>'/api/runs/'+encodeURIComponent(runId)+'/tools/'+job.id+'/file?name='+encodeURIComponent(name)
  const result=job.results?.[index]
  const image=job.files?.find(f=>f.name===(result?.image||result?.tool+'.png'))
  return <section className="pb-report">
    <div className="pb-line">
      <h3>{job.reused?'已复用 · ':''}{states[job.status]}</h3>
      <small>{date(job.created_at)} · {job.id.slice(0,8)}</small>
      {running(job)?<button type="button" className="button small" onClick={cancel}>取消计算</button>:
        <button type="button" className="button small" disabled={!design||job.binding!==data.binding} onClick={reuse}>调整设计再算</button>}
    </div>
    <p role="status">{job.progress?.detail || job.detail} {running(job)&&'可关闭面板继续工作，稍后从结果记录查看。'}</p>
    {job.binding!==data.binding&&<p className="pb-warn">RNA 或注释版本已改变，历史结果仅供查看。</p>}
    {design&&<details><summary>{job.groups.map(g=>g.name).join(' / ')} · {engineName(design.engine,design.paired)} · 查看设计</summary>
      <p>{design.paired?'供体内配对':'独立供体'} · FDR ≤ {design.fdr} · |log₂FC| ≥ {design.log2fc} · CPM ≥ {design.min_cpm} · 每供体每组 ≥ {design.min_cells} 个细胞</p>
      <div className="pb-scroll"><table><thead><tr><th>样本</th><th>匿名供体</th><th>分组</th></tr></thead><tbody>
        {design.rows.map(r=><tr key={r.sample_id}><td>{r.sample_id}</td><td>{r.donor||'—'}</td><td>{arms[r.arm]}</td></tr>)}
      </tbody></table></div>
    </details>}
    {job.warnings?.length>0&&<details className="pb-warn"><summary>{job.warnings.length} 项提醒 · {job.warnings[0]}</summary>
      {job.warnings.slice(1).map((w,i)=><p key={i}>{w}</p>)}</details>}
    {result&&<>
      <div className="pb-seg">{job.results.map((r,i)=><button type="button" key={r.tool} aria-pressed={i===index} onClick={()=>select(i)}>{r.tool==='pseudobulk'?'差异表达':'功能富集'}</button>)}</div>
      <h3>{result.summary}</h3>
      <div className="pb-charts">
        {image&&<a href={link(image.name)} download={image.name} title="下载结果图"><img src={link(image.name)} alt="差异分析结果图"/></a>}
        <div className="pb-scroll"><table><thead><tr>{(result.tool==='pseudobulk'?['基因','log₂FC','P 值','FDR']:result.columns).map(c=><th key={c}>{c}</th>)}</tr></thead>
          <tbody>{result.rows.map((r,i)=><tr key={i}>{(Array.isArray(r)?r:[r.gene,r.log2fc,r.p_value,r.p_adj]).map((v,j)=><td key={j}>{fmt(v)}</td>)}</tr>)}</tbody></table>
          {!result.rows.length&&<p>没有达到阈值的条目，完整统计见下载表。</p>}
        </div>
      </div>
      <h3><Download size={14}/> 导出与复现</h3>
      <div className="pb-links">{job.files.map(f=><a className="button small" key={f.name} href={link(f.name)} download={f.name}>{f.name}</a>)}</div>
    </>}
  </section>
}

function Session({runId,initial,onUpdated}) {
  const [data,load]=useState(null)
  const [design,set]=useState(null)
  const [error,fail]=useState('')
  const [busy,wait]=useState(false)
  const [jobId,choose]=useState('')
  const [job,show]=useState(null)
  const [attempt,retry]=useState(0)
  const [history,view]=useState(!!initial?.job)
  const action=useRef(initial)
  const callback=useRef(onUpdated)
  callback.current=onUpdated
  useEffect(()=>{
    const ctrl=new AbortController()
    fail('')
    api.pseudobulk(runId,ctrl.signal).then(cat=>{
      if(ctrl.signal.aborted)return
      const init=action.current||{}
      load(cat)
      set(makeDesign(cat,init))
      choose(init.job?.id||init.job||cat.jobs[0]?.id||'')
      if(init.binding&&init.binding!==cat.binding) fail('原计划的 RNA 或注释版本已更新，请重新选群。')
    }).catch(e=>{if(!ctrl.signal.aborted) fail(e.message)})
    return ()=>ctrl.abort()
  },[runId,attempt])

  const active=running(job)
  useEffect(()=>{
    if(!jobId||(!history&&!active)||(!active&&job?.id===jobId))return
    let stopped=false
    let timer
    async function poll(){
      try{
        const next=await api.cellStatus(runId,jobId)
        if(stopped)return
        show(next)
        fail('')
        if (running(next)) timer=setTimeout(poll,1600)
        else {
          load(prev=>({...prev,jobs:prev.jobs.map(j=>j.id===next.id?next:j)}))
          if(active&&next.status==='completed') callback.current?.(next)
        }
      }catch(e){if(!stopped)fail(e.message)}
    }
    poll()
    return ()=>{stopped=true;clearTimeout(timer)}
  },[runId,jobId,history,active,job?.id])

  async function submit(payload) {
    wait(true);fail('')
    try {
      const answer=await api.submitPseudobulk(runId,payload)
      load(prev=>({...prev,jobs:[answer,...prev.jobs.filter(j=>j.id!==answer.id)]}))
      show(answer); choose(answer.id); view(true)
      if(answer.status==='completed') callback.current?.(answer)
    } catch(e) { fail(e.message) }
    finally { wait(false) }
  }
  async function cancel() {
    try {await api.cellCancel(runId,jobId)}
    catch(e){fail(e.message)}
  }
  if(!data) return <section className="pb-loading">{error?<><p role="alert">{error}</p><button className="button small" onClick={()=>retry(n=>n+1)}>重新读取</button></>:
    <p role="status">核验 RNA 归档与各样本的细胞数…</p>}</section>
  return <>
    <nav className="pb-nav">
      <div className="pb-seg">
        <button type="button" aria-pressed={!history} onClick={()=>view(false)}><SlidersHorizontal size={14}/> 分组设计</button>
        <button type="button" aria-pressed={history} onClick={()=>view(true)}><History size={14}/> 结果记录 · {data.jobs.length}</button>
      </div>
      <small><Check size={14}/> 本机运行 · 供体级汇总</small>
    </nav>
    {history?<div className="pb-history">
      {error&&<p className="pb-warn" role="alert">{error}</p>}
      {data.jobs.length>0?<select aria-label="选择多样本比较记录" value={jobId}
        onChange={e=>{fail('');show(null);choose(e.target.value)}}>
        {data.jobs.map(j=><option key={j.id} value={j.id}>{date(j.created_at)} · {j.groups.map(g=>g.name).join(' / ')} · {states[j.status]} · {j.id.slice(0,8)}</option>)}
      </select>:<p>本任务还没有多样本差异结果，请先完成分组设计。</p>}
      {job&&<Report key={job.id} job={job} runId={runId} data={data} cancel={cancel}
        reuse={()=>{set(makeDesign(data,job.design));fail('');view(false)}}/>}
    </div>:<Designer data={data} design={design} error={error} set={next=>{set(next);fail('')}} busy={busy} run={submit}/>}
  </>
}

export function Pseudobulk({runId,initial,onClose,onUpdated}) {
  return <Modal title="多样本差异表达" className="pb-modal" onClose={onClose}>
    <Session key={runId} runId={runId} initial={initial} onUpdated={onUpdated}/>
  </Modal>
}
