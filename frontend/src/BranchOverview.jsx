import React, {useEffect, useRef, useState} from 'react'
import {Boxes, ChevronRight, GitBranch, LoaderCircle, Play} from 'lucide-react'
import {api} from './client'
import './BranchOverview.css'

const n=x=>x.toLocaleString('zh-CN')

// Keep an entry for each analysis branch even after newer tools finish.
export function BranchOverview({item,onAction}){
  const batches=item.subset_runs||[]
  const [id,pick]=useState('')
  const current=batches.find(x=>x.id===id)||batches[0]
  if(!current)return item.unavailable?.length?<p className="branch-missing">亚簇映射校验未通过。请在结果记录核对原始重聚类，修复后再比较。</p>:null
  const open=(tools,groups=[])=>onAction({id:'open-tools',plan:{
    subset_mode:true,subset_job:current.id,binding:item.binding,groups,tools,params:{},warnings:[]
  }})
  return <section className="branch-card" aria-label="已保存的亚簇">
    <header><span><GitBranch size={15}/>重聚类结果</span>
      {batches.length>1?<select aria-label="切换重聚类记录" value={current.id} onChange={e=>pick(e.target.value)}>
        {batches.map(x=><option key={x.id} value={x.id}>{x.parents.join(' + ')} · {x.children.length} 簇 · {x.id.slice(0,8)}</option>)}
      </select>:<small>版本 {current.id.slice(0,8)}</small>}
    </header>
    <div className="branch-identity"><b>{current.parents.join(' + ')}</b>
      <span>{n(current.n_cells)} 个细胞　·　{current.children.length} 个亚簇　·　分辨率 {current.resolution??'—'}</span>
    </div>
    <div className="branch-tags">{current.children.slice(0,12).map(g=>
      <button title="在选群分析中设为 A 群" key={g.id} type="button" onClick={()=>open([],[g.id])}>亚簇 {g.tag}<small>{n(g.n)}</small></button>)}
      {current.children.length>12&&<button type="button" onClick={()=>open([])}>另 {current.children.length-12} 个</button>}
    </div>
    <footer><button className="text-button" type="button" onClick={()=>open([])}><Boxes size={14}/>查看亚簇与标记</button>
      <button className="button small" type="button" onClick={()=>open(['de','ora'])}>选两个亚簇做富集<ChevronRight size={14}/></button></footer>
    {item.unavailable?.length>0&&<p className="branch-missing">有 {item.unavailable.length} 个版本的映射未通过校验，已暂停复用。</p>}
  </section>
}

// Only user-confirmed, fully resolved sibling comparisons can skip the editor.
// The server revalidates the archived mapping, version and all parameters.
export function QuickComparison({runId,plan,onAction}){
  const [pending,setPending]=useState(false)
  const [job,setJob]=useState(null)
  useEffect(()=>{
    if(!job||!['queued','running'].includes(job.status))return
    let disposed=false
    const timer=setTimeout(()=>api.cellStatus(runId,job.id)
      .then(value=>{if(!disposed)setJob(value)})
      .catch(()=>{if(!disposed)setJob(null)}),2200)
    return ()=>{disposed=true;clearTimeout(timer)}
  },[job,runId])
  const [error,setError]=useState('')
  const live=useRef(true)
  const sending=useRef(false)
  useEffect(()=>{live.current=true;return ()=>{live.current=false}},[])
  if(!plan?.quick_submit||!plan.subset_job||plan.job||plan.groups?.length!==2||!plan.tools?.length||
     !plan.tools.every(t=>['de','ora'].includes(t)))return null
  async function launch(){
    if(sending.current)return
    if(job&&['queued','running','completed'].includes(job.status)){
      onAction({id:'open-tools',plan:{...plan,job:job.id}})
      return
    }
    sending.current=true;setPending(true);setError('')
    try{
      const {binding,groups,tools,params}=plan
      const job=await api.cellSubmit(runId,{binding,groups,tools,params,scope:'pair'})
      if(live.current){
        setJob(job)
        onAction({id:'open-tools',plan:{...plan,job:job.id}})
      }
    }catch(e){if(live.current)setError(e.message)}
    finally{sending.current=false;if(live.current)setPending(false)}
  }
  return <><button type="button" className="button primary small" disabled={pending} onClick={launch}>
    {pending?<LoaderCircle size={14}/>:<Play size={14}/>}
    {job?.status==='completed'?'查看比较结果':job&&['queued','running'].includes(job.status)?'查看计算进度':plan.tools.includes('ora')?'运行差异与富集':'运行差异分析'}
  </button>{error&&<small role="alert" className="branch-missing">{error}</small>}</>
}
