import React, { useEffect, useRef, useState } from 'react'
import { ArrowRight, Check, ChevronDown, CircleAlert, ListChecks, LoaderCircle, Pause, Play, RefreshCw, Waypoints } from 'lucide-react'
import { api } from './client'
import './TaskPlan.css'

const captions = {
  pending:'等待前置步骤', complete:'已完成', ready:'可运行', manual:'人工核对',
  running:'运行中', failed:'需处理', paused:'已暂停', awaiting_approval:'待确认', select:'待核对'
}

export function TaskPlan({run,dialog,messages,busy,onAction,onPlan,onInspector,onApprove,onRun,onCompleted}) {
  const [plan,setPlan] = useState(null)
  const [open,toggle] = useState(true)
  const [error,fail] = useState('')
  const [refresh,update] = useState(0)
  const [sending,setSending] = useState(false)
  const section = useRef(null)
  const latest = messages.at(-1)?.answer?.task_plan_id
  const sequence=plan?.sequence
  const running=!!sequence?.running
  const standalone=messages.length>0&&!latest&&!busy&&!running
  const completed=useRef('')
  useEffect(()=>{
    if (busy || dialog || sending) return
    const ac = new AbortController()
    let timer
    async function load() {
      try {
        const {plan:value} = await api.taskPlan(run.id,ac.signal)
        if (ac.signal.aborted) return
        setPlan(value)
        if (value?.active||value?.sequence?.running) timer=setTimeout(load,1700)
      } catch(e) {
        if(!ac.signal.aborted) fail(e.message)
      }
    }
    load()
    return ()=>{ac.abort();clearTimeout(timer)}
  },[run.id,run.status,run.updated_at,latest,busy,dialog,sending,refresh])

  useEffect(()=>{
    if (latest && latest===plan?.id) {
      toggle(true)
      fail('')
      requestAnimationFrame(()=>section.current?.scrollIntoView({block:'nearest'}))
    }
  },[latest,plan?.id,busy])
  useEffect(()=>{
    if(standalone) toggle(false)
  },[standalone,messages.length])
  useEffect(()=>{
    const keys=plan?.steps?.filter(s=>s.status==='complete').map(s=>s.action?.plan?.job).filter(Boolean).join(',')
    if(keys&&keys!==completed.current) onCompleted?.()
    completed.current=keys
  },[plan])

  function act(item) {
    if (item.id!=='base') {onAction(item);return}
    if (run.status==='awaiting_approval') onApprove()
    else if (run.status==='failed') onRun({action:'replay',stage:run.stage})
    else if (run.status==='paused') onRun({action:'resume'})
    else if (run.status==='ready') onRun({action:'advance'})
    else onInspector()
  }

  async function useResult(job) {
    setSending(true); fail('')
    try {setPlan((await api.useResult(run.id,{job,plan:plan.id})).plan)}
    catch(e){fail(e.message)}
    finally {setSending(false)}
  }

  async function dispatch(action) {
    if(!sequence?.ticket||sending||busy) return
    setSending(true)
    fail('')
    try {
      const {plan:current}=await api.taskControl(run.id,{action,ticket:sequence.ticket})
      setPlan(current)
    } catch(e) { fail(e.message) }
    finally { setSending(false) }
  }

  if(!plan) return <div className="tp-start">
    <button className="button small" disabled={busy} onClick={()=>onPlan('请规划完整分析流程，核对质控、精细注释和全体细胞类型互作')}><Waypoints size={15}/>规划分析流程</button>
    <small>{error || '可直接说先做什么、用哪些细胞、再做什么。'}</small>
    {error&&<button className="text-button" onClick={()=>{fail('');update(n=>n+1)}}>重试</button>}
  </div>
  const done=plan.steps.filter(item=>item.status==='complete').length
  const next=plan.steps.find(s=>s.status!=='complete')
  const remaining=plan.steps.filter(s=>s.status!=='complete')
  const approved=remaining.slice(0,sequence?.count||0)
  const blocked=remaining[approved.length]
  const risk=plan.steps.some(s=>!!s.risks?.length)
  return <section className="tp-card" aria-label="当前分析计划" ref={section}>
    <div className="tp-head">
      <button type="button" aria-expanded={open} onClick={()=>toggle(!open)}><ListChecks size={17}/>
        {running?'连续执行中':standalone?'之前的分析计划':'分析计划'} <span>{done} / {plan.steps.length}</span>
        <small>{plan.mode==='hybrid'?'模型规划 · 本机核验':'本地规划'}</small><ChevronDown size={15}/></button>
      <button className="icon-button" aria-label="刷新计划进度" disabled={sending||busy} onClick={()=>{fail('');update(n=>n+1)}}><RefreshCw size={14}/></button>
    </div>
    {open&&<>
      <progress className="tp-meter" value={done} max={plan.steps.length} aria-label="计划完成进度"/>
      <ol>{plan.steps.map((row,i)=><li key={row.id} data-state={row.status} aria-current={next===row?'step':undefined}>
        <span className="tp-step">{row.status==='complete'?<Check size={13}/>:row.status==='running'?<LoaderCircle size={13}/>:i+1}</span>
        <div><strong>{row.title}</strong><span className="tp-label">{row.conditional?'重聚类后核对':captions[row.status]||row.status}</span>
          <p>{row.detail}</p>{row.params&&<small>{row.params}</small>}
          {row.choices?.map(v=><div key={v.id}><small>{v.detail}</small>
            <button className="text-button" onClick={()=>onAction({id:'pseudobulk',plan:{job:v.id,binding:plan.binding}})}>查看设计</button>
            <button className="text-button" disabled={busy||sending||running} onClick={()=>useResult(v.id)}>使用此结果</button></div>)}
          {row.outcome&&<p className="tp-outcome">{row.outcome}</p>}
          {row.risks?.map((v,k)=><p key={k} className="tp-warning">{v}</p>)}</div>
        {row.action&&<button className="text-button" disabled={busy||sending||(running&&!['complete','running'].includes(row.status))} onClick={()=>act(row.action)}>{row.action.label}<ArrowRight size={12}/></button>}
      </li>)}</ol>
      <div className="tp-bottom">
        {plan.notice&&latest!==plan.id&&<small>{plan.notice}</small>}
        {error&&<p className="tp-error" role="alert"><CircleAlert size={14}/>{error}</p>}
        {sequence?.message&&<p role="status">{sequence.message}</p>}
        {running?<div role="status"><span>第 {sequence.position} / {sequence.total} 项 · {plan.steps.find(s=>s.id===sequence.tool)?.title}，切换任务后仍在本机执行。</span>
          <button className="button small" disabled={sending||busy} onClick={()=>dispatch('pause')}><Pause size={14}/>暂停后续步骤</button></div>
        :approved.length>0?<div>
          <div className="tp-route"><strong>{approved.map(s=>s.title).join(' → ')}</strong>
            <small>{blocked?'将在「'+blocked.title+'」前暂停。':'完成后自动核验并归档结果。'}遇到异常或版本变化会暂停。</small>
          </div>
          <button className="button small primary" onClick={()=>dispatch('start')} disabled={busy||sending}>
            <Play size={13}/>{risk?'已复核，继续':done>1?'确认继续':'确认运行'} {approved.length} 项</button>
        </div>:!plan.active&&next?.action&&<small>下一步请点「{next.action.label}」。返回后会自动更新进度。</small>}
      </div>
    </>}
  </section>
}
