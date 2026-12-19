import React,{useEffect,useState} from 'react'
import {ArrowRight,ChartNoAxesCombined,Download,Layers,Orbit,Play} from 'lucide-react'
import {api} from './client'
import './statistics.css'

export const engines=['快速筛查','本机分层置换','LIANA+','CellChat']
const details=['检出率与共表达分数','在样本内打乱群标签','CellPhoneDB 方法','人类库 · triMean']
const fmt=n=>n==null?'—':Number(n.toPrecision(4)).toString()
export function StatPlan({params,pick,cat,count,cells}){
  const id=+params.lr_engine
  return <div className="stat-plan">
    <div className="ct-title"><span>03</span> 统计检验 <small>可选 · 单次运行一个引擎</small></div>
    <div className="stat-engines">{engines.map((s,i)=><button key={s} aria-pressed={id===i} onClick={()=>pick('lr_engine',i)}>
      <b><Orbit size={14}/>{s}</b><small>{details[i]}</small></button>)}</div>
    {id>0&&<>
    <div className="ct-fields">{['lr_perms','fdr','seed'].map(k=>{
      const [label,,min,max,step]=cat.fields[k]
      return <label key={k}>{label}<input type="number" value={params[k]} min={min} max={max} step={step} onChange={e=>pick(k,e.target.value)}/></label>})}</div>
    <div className="ct-info">最小经验 P 值约 {fmt(1/(1+Number(params.lr_perms)))}，全部受检方向联合做 BH 校正。
      {id===3?' 使用本机 R 中的 CellChat。其统计量与下方共表达图采用不同数据库。':id===2?' 使用随包 LIANA+ 和本地配体受体库。':' 若归档没有 sample_id，将按单一样本处理。'}
      {id!==1&&' 请逐样本运行。'}{id===3&&count>0&&' 当前规模最多 '+Math.min(9999,Math.floor(6000/count),Math.floor(4000000/cells))+' 次置换。'}
    </div></>}
  </div>
}

export function EvidenceTable({stats}){
  const [show,open]=useState(false)
  return <div className="stat-review">
    <div><b><ChartNoAxesCombined size={17}/> {stats.engine}　{stats.version}</b>
    <button className="text-button" aria-expanded={show} onClick={()=>open(!show)}>{show?'收起明细':'查看统计明细'} <ArrowRight size={13}/></button></div>
    <p>{stats.summary}</p><small>{stats.sample_summary} {stats.permutations} 次置换 · 最小经验 P {fmt(stats.minimum_p)}。{stats.at_floor>0 && <strong>有 {stats.at_floor} 项达标配对落在置换下限，无法按 P 值区分强弱。 </strong>}统计表与共表达筛查独立解读。</small>
    {show&&<><p>按校正值排序，预览前 {stats.rows.length} 行。完整配对见 lr_stats.csv。</p>
      <div className="ct-table"><table><thead><tr>{stats.columns.map(c=><th key={c}>{c}</th>)}</tr></thead><tbody>{stats.rows.map((r,i)=><tr key={i}>{r.map((v,j)=><td key={j}>{v}</td>)}</tr>)}</tbody></table></div></>}
  </div>
}

function save(report){
  const el=document.createElement('a')
  el.href=URL.createObjectURL(new Blob([JSON.stringify(report,null,2)],{type:'application/json'}))
  el.download='BioHarness_cohort.json';el.click();setTimeout(()=>URL.revokeObjectURL(el.href),30000)
}
export function Cohort({openAtlas}){
  const [choices,load]=useState(null),[entries,change]=useState([]),[metric,measure]=useState('score'),[paired,match]=useState(false)
  const [confirmed,agree]=useState(false),[fdr,adjust]=useState(0.05),[result,set]=useState(null),[error,fail]=useState(''),[busy,wait]=useState(false)
  useEffect(()=>{const ctrl=new AbortController();api.cohort(ctrl.signal).then(v=>load(v.choices)).catch(e=>{if(!ctrl.signal.aborted)fail(e.message)});return()=>ctrl.abort()},[])
  const n=entries.filter(e=>e.condition==='A').length
  function clear(){set(null);agree(false);fail('')}
  function edit(id,values){change(entries.map(v=>v.job===id?{...v,...values}:v));clear()}
  async function run(e){
    e.preventDefault()
    wait(true);fail('');set(null)
    try{set(await api.compareCohort({entries,metric,paired,confirmed,fdr:Number(fdr)}))}
    catch(err){fail(err.message)}finally{wait(false)}
  }
  return <div className="ct-results"><div className="ct-title"><Layers size={17}/> 多样本比较 <small>比较已归档网络的共同方向 · B − A</small></div>
    <p className="ct-info">每份网络须来自一个独立样本。相同名称须代表相同类型，检出率、最低细胞数、群内配对与参考库须一致。这里比较共表达图的方向汇总值，不比较单个配对的 P 值。</p>
    {!choices&&!error&&<p>读取任务记录…</p>}
    {choices&&<form onSubmit={run}><fieldset className="stat-cohort" disabled={busy}>
      <div className="ct-title">选择网络 <small>已选 {entries.length} 份 · A 组 {n}　B 组 {entries.length-n}</small></div>
      <div className="ct-table"><table><thead><tr><th>纳入</th><th>任务 / 时间</th><th>来源与参数</th><th>匿名供体编号</th><th>条件</th></tr></thead>
      <tbody>{choices.map(c=>{
        const row=entries.find(v=>v.job===c.job)
        return <tr key={c.job}><td><input type="checkbox" aria-label={'纳入 '+c.title+' '+c.job.slice(0,5)} checked={!!row} onChange={e=>{
          change(e.target.checked?[...entries,{run:c.run,job:c.job,donor:'',condition:'A'}]:entries.filter(v=>v.job!==c.job));clear()
        }}/></td><td>{c.title}<small>{new Date(c.when).toLocaleString()} · {c.job.slice(0,5)}</small></td><td>{c.groups} 群 · {c.labels.join(' / ')}<small>至少 {c.minimum} 个 · {fmt(c.min_pct*100)}% · {c.self_pairs?'含':'无'}群内配对</small></td>
        <td><input disabled={!row} placeholder="如 D01" required pattern="[a-zA-Z0-9_\-]{1,32}" value={row?.donor||''} onChange={e=>edit(c.job,{donor:e.target.value})}/></td>
        <td><select disabled={!row} value={row?.condition||'A'} onChange={e=>edit(c.job,{condition:e.target.value})}><option>A</option><option>B</option></select></td></tr>})}</tbody></table></div>
      {new Set(choices.map(c=>c.run)).size<2&&<p className="ct-warn">至少需要两份独立任务。请分别打开不同样本，按已命名细胞类型生成互作网络。<button type="button" className="text-button" onClick={openAtlas}>生成当前网络 →</button></p>}
      <div className="ct-fields"><label>研究设计<select value={+paired} onChange={e=>{match(e.target.value==='1');clear()}}><option value="0">独立供体</option><option value="1">同一供体配对</option></select></label>
        <label>比较指标<select value={metric} onChange={e=>{measure(e.target.value);clear()}}><option value="score">共表达总分</option><option value="count">候选配对数</option></select></label>
        <label>BH 校正上限<input type="number" min="0.000001" max="1" step="any" value={fdr} onChange={e=>{adjust(e.target.value);clear()}}/></label></div>
      <label className="ct-notes"><input type="checkbox" checked={confirmed} onChange={e=>agree(e.target.checked)}/>已核实每项只含一个样本，分组、供体与标签可比，未把技术重复当成新供体。</label>
      <button type="submit" className="button primary" disabled={!confirmed||!n||n===entries.length||busy}><Play size={14}/>{busy?'计算中…':'比较共同方向'}</button>
    </fieldset></form>}
    {error&&<p role="alert" className="ct-warn">{error}</p>}
    {result&&<><div className="ct-title">{result.method} <button className="button small" onClick={()=>save(result)}><Download size={15}/>下载对比与来源</button></div>
      <p className="ct-info">共同方向 {result.rows.length} 个，缺少对应群体或未检验的 {result.omitted} 个方向已排除，不补零。{result.trials>0&&('置换 '+result.trials+' 次，通过校正 '+result.passed+' 个。')}差值可能受测序深度、群大小和批次影响。请在关闭前下载。</p>
      <div className="ct-table"><table><thead><tr>{['方向','A 平均','B 平均','B − A','P','BH',...result.columns].map(c=><th key={c}>{c}</th>)}</tr></thead><tbody>{result.rows.map((r,i)=><tr key={i}><td>{r.source} → {r.target}</td>{[r.a,r.b,r.delta,r.p,r.q,...r.values].map((v,j)=><td key={j}>{fmt(v)}</td>)}</tr>)}</tbody></table></div></>}
  </div>
}
