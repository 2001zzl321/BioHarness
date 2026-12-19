import React,{useState} from 'react'
import {Activity,ChartNoAxesCombined,ChevronDown,CircleAlert,GitBranch,PanelRight} from 'lucide-react'
import {number} from './view'
import './SampleSummary.css'

const fmt=n=>Number.isFinite(n)?number(n):'—'
const pct=r=>Number.isFinite(r)?new Intl.NumberFormat('zh-CN',{style:'percent',maximumFractionDigits:1}).format(r):'—'
const count=n=>Number.isInteger(n)&&n>=0
const result=(run,name)=>run.stages?.find(s=>s.id===name)?.result

function SampleProgress({progress,stage}){
  const {index,count:total,name,detail}=progress
  const step=count(index)&&index>0&&index<=total
  return <div className="sample-progress" role="status">
    <div><Activity size={15}/><strong>{stage==='verify'?'核验输入':'联合分析'}</strong>
      {step&&<span>{name?'第 '+index+' / '+total+' 个样本':'共 '+total+' 个样本'}</span>}
      {name&&<b>{name}</b>}
    </div>
    {detail&&<p>{detail}</p>}
    {step&&(name?<progress aria-label="已完成的样本数" value={index-1} max={total}/>:<progress aria-label="正在联合分析"/>)}
  </div>
}

// Match the original sample identifiers rather than array positions. A missing
// receipt, bad denominator or duplicated key must not be plotted as a zero.
function retentionRows(samples,receipts,actual){
  const byId=new Map()
  for(const row of receipts)byId.set(row.sample_id,byId.has(row.sample_id)?null:row)
  return samples.map(sample=>{
    const row=byId.get(sample.sample_id)
    const n=sample.n_cells
    const value=actual?(row&&row.n_cells_input===n?row.n_cells_kept:null):sample.preset_pass
    const kept=count(value)&&count(n)&&value<=n?value:null
    return {...sample,kept,ratio:kept!==null&&n>0?kept/n:null}
  })
}

export function SampleSummary({run,onRevise,onInspector,busy=false}){
  const [showPreset,setPreset]=useState(false)
  const [upper,setUpper]=useState(2500)
  const [mt,setMT]=useState(5)
  const [lowOnly,filter]=useState(false)
  const [expanded,expand]=useState(true)
  const input=result(run,'verify'),rna=result(run,'rna'),plan=result(run,'plan')
  const samples=Array.isArray(input?.samples)?input.samples:[]
  const progress=run.status==='running'?run.progress:null
  if(samples.length<2){
    return progress?.count>1?<section className="sample-summary"><SampleProgress progress={progress} stage={run.stage}/></section>:null
  }
  const review=rna?.qc_review
  const receipts=Array.isArray(review?.sample_qc)?review.sample_qc:[]
  const actual=receipts.length>0&&!showPreset
  const settings=rna?.runtime?.effective_params||plan?.qc
  const grid=samples.every(s=>count(s.qc_grid?.[upper+'/'+mt]))
  const rows=retentionRows(grid&&!actual?samples.map(s=>({...s,preset_pass:s.qc_grid[upper+'/'+mt]})):samples,receipts,actual)
  const compare=grid&&!actual&&(upper!==2500||mt!==5)
  const baseline=samples.reduce((sum,s)=>sum+(s.preset_pass??0),0)
  const hasPreset=samples.some(row=>count(row.preset_pass))
  const missing=rows.filter(row=>row.ratio===null).length
  const available=rows.length-missing
  const cutoff=result(run,'review')?.params?.min_qc_retention_fraction
  const line=Number.isFinite(cutoff)&&cutoff>0&&cutoff<=1?cutoff:.5
  const low=row=>row.ratio!==null&&row.ratio<line
  const flagged=rows.filter(low)
  const filtered=lowOnly&&flagged.length>0
  const shown=filtered?flagged:rows
  const total=input.n_cells
  const n=rows.reduce((sum,row)=>sum+row.n_cells,0)
  const kept=rows.reduce((sum,row)=>sum+(row.kept??0),0)
  const complete=!missing&&n===total&&total>0&&(!actual||review.n_cells_kept==null||review.n_cells_kept===kept)
  const resources=input.resources
  const hasMT=samples.some(row=>count(row.preset_pass)&&row.median_mt==null)
  const label=actual?'实际保留':'预估通过'
  return <section className="sample-summary" aria-label="多样本质控">
    {progress&&<SampleProgress progress={progress} stage={run.stage}/>}
    <button type="button" className="sample-heading" aria-expanded={expanded} onClick={()=>expand(!expanded)}>
      <ChartNoAxesCombined size={16}/><strong>{actual?'逐样本质控':'样本预检'}</strong>
      <span>{rows.length} 个样本 · {fmt(total)} 个细胞 · {fmt(input.n_features)} 个共同基因</span>
      <ChevronDown size={15}/>
    </button>
    {expanded&&<>
      <div className="sample-tabs">
        {hasPreset&&receipts.length>0&&<div role="group" aria-label="质控口径">
          <button type="button" aria-pressed={actual} onClick={()=>{setPreset(false);filter(false)}}>实际质控</button>
          <button type="button" aria-pressed={!actual} onClick={()=>{setPreset(true);filter(false)}}>预检估算</button>
        </div>}
        {complete?<b>{label} {fmt(kept)} 个 · {pct(kept/total)}</b>:<span>{actual?'实测':'预估'}覆盖 {available} / {rows.length} 个样本</span>}
        {flagged.length>0&&<button className="sample-filter" type="button" aria-pressed={filtered}
          onClick={()=>filter(!filtered)}><CircleAlert size={13}/>{filtered?'查看全部':flagged.length+' 个低于 '+pct(line)}</button>}
      </div>
      {grid&&!actual&&<div className="sample-grid" role="group" aria-label="质控阈值试算">
        <strong>阈值试算</strong>
        <label>200 ≤ 检出基因 &lt; <select value={upper} onChange={e=>{setUpper(Number(e.target.value));filter(false)}}>{[2500,4000,6000,8000].map(v=><option key={v} value={v}>{fmt(v)}</option>)}</select></label>
        <label>MT &lt; <select value={mt} onChange={e=>{setMT(Number(e.target.value));filter(false)}}>{[5,10,15,20,25].map(v=><option key={v} value={v}>{v}%</option>)}</select></label>
        {compare&&<><b>较预设 {kept>=baseline?'+':''}{fmt(kept-baseline)} 个</b>
        <button type="button" onClick={()=>{setUpper(2500);setMT(5);filter(false)}}>还原</button></>}
      </div>}
      <div className="sample-table" tabIndex={0} role="region" aria-label={label+'明细'}>
        <table>
          <thead><tr><th scope="col">样本</th><th scope="col">输入细胞</th>
            <th scope="col">{actual?'剔除细胞':'检出中位数'}</th><th scope="col">{label}</th>
            <th scope="col">{actual?'保留率':'预估通过率'}</th></tr></thead>
          <tbody>{shown.map(row=><tr key={row.sample_id} className={low(row)?'sample-low':''}>
            <th scope="row">{row.sample_id}<small>{row.format}</small></th>
            <td>{fmt(row.n_cells)}<small>{fmt(row.n_features)} 基因</small></td>
            <td>{actual?fmt(row.kept==null?null:row.n_cells-row.kept):
              Number.isFinite(row.median_genes)?<>{fmt(row.median_genes)} 基因<small>{Number.isFinite(row.median_mt)?'MT '+fmt(row.median_mt)+'%':'MT 未测'}</small></>:'—'}</td>
            <td>{fmt(row.kept)}</td>
            <td><strong>{low(row)&&<CircleAlert aria-label="低保留" size={12}/>} {pct(row.ratio)}</strong>
              {row.ratio!==null&&<span className="sample-meter"><i style={{width:(row.ratio*100)+'%'}}/></span>}
            </td>
          </tr>)}</tbody>
        </table>
      </div>
      <div className="sample-explain">
        {actual?<p><b>实际质控</b>　{[settings?.min_genes,settings?.max_genes,settings?.max_mt_pct].every(Number.isFinite)?
          '检出基因 ≥ '+fmt(settings.min_genes)+' 且 < '+fmt(settings.max_genes)+'，线粒体比例 < '+fmt(settings.max_mt_pct)+'%。':'按本次归档参数计算。'}</p>
          :hasPreset?<p><b>预检估算</b>　按各样本原始矩阵，检出基因 ≥ 200 且 &lt; {fmt(upper)}，线粒体比例 &lt; {mt}%。{hasMT&&'无 MT 记录时只检查基因数。'}{missing>0&&'缺少估算值的样本显示为 —。'}试算只比较通过数，不改变任务。降低过滤强度可能引入低质量细胞，请结合样本背景复核。</p>
          :<p>当前记录没有预估通过率，RNA 分析完成后可查看各样本的实际保留数。</p>}
        {!actual&&Number.isFinite(resources?.estimated_ram_mib)&&<p className={resources.available_ram_mib<resources.estimated_ram_mib?'sample-alert':''}>
          按过滤前规模，预计需要约 {(resources.estimated_ram_mib/1024).toFixed(1)} GiB 内存
          {Number.isFinite(resources.available_ram_mib)&&'，核验时可用 '+(resources.available_ram_mib/1024).toFixed(1)+' GiB'}
          {resources.available_ram_mib<resources.estimated_ram_mib?'。建议先关闭其他大型任务再运行。':'。'}
        </p>}
        {actual&&!complete&&<p className="sample-alert">部分样本的质控记录缺失或与输入合计不符，请核对原始报告。</p>}
        {flagged.length>0&&<p className="sample-alert">低于 {pct(line)} 的样本建议复核基因数和线粒体比例。提醒线仅供筛查，不会自动剔除样本。</p>}
      </div>
      {(onRevise||onInspector)&&<div className="sample-actions">
        {onInspector&&<button type="button" className="text-button" onClick={()=>onInspector()}><PanelRight size={13}/>查看阶段证据</button>}
        {onRevise&&<button type="button" className="button small" disabled={busy||run.status==='running'} onClick={()=>onRevise(compare?{min_genes:200,max_genes:upper,max_mt_pct:mt}:null)}><GitBranch size={13}/>{compare?"带入试算值并修订":"修订质控阈值"}</button>}
      </div>}
    </>}
  </section>
}

