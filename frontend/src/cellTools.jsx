import React, { useEffect, useMemo, useRef, useState } from 'react'
import { Activity, ArrowLeftRight, ArrowUpRight, BookOpen, Boxes, Check, ChevronRight, Download, FlaskConical, GitFork, History, Layers3, MessageSquareText, Network, Play, Search, SlidersHorizontal } from 'lucide-react'
import { Modal } from './panels'
import { api } from './client'
import './cellTools.css'
import './trajectory.css'
import {EvidenceTable,Cohort,engines} from './Statistics'
import {AtlasPlan,AtlasView} from './atlas'
import {BatchSelector,RelatedBatches,SubclusterList,subclusterBatches,subclusterContext} from './Subclusters'

const descriptors = {
  de: ['差异表达','比较 A 与 B 的表达量，正值表示 A 较高',Activity],
  ora: ['功能富集','按差异方向检索人类 Reactome 通路',Layers3],
  lr: ['细胞互作','筛查 A ⇄ B 的配体受体共表达',Network],
  subcluster: ['亚群重聚类','一群即可 · 重建邻居图与 UMAP',Boxes],
  dpt: ['拟时序','一群即可 · 可指定起点簇',GitFork]
}
const states = { queued: '排队中', running: '计算中', completed: '已完成', failed: '失败', cancelled: '已取消' }
const isBusy = job => ['queued','running'].includes(job?.status)
const paramsFor = (cat, values) => Object.fromEntries(Object.entries(cat.fields).map(([k,v]) => [k,values?.[k] ?? v[1]]))
const date = v => new Date(v).toLocaleString('zh-CN',{ month:'2-digit',day:'2-digit',hour:'2-digit',minute:'2-digit' })
const href = (job, name) => '/api/runs/'+job.run_id+'/tools/'+job.id+'/file?name='+encodeURIComponent(name)

export function Methods({ tools }) {
  const [data,set] = useState(null)
  const [query,search] = useState('')
  const [notes,include] = useState(false)
  const [error,fail] = useState('')
  useEffect(() => {
    const controller = new AbortController()
    const timer = setTimeout(() => {
      api.methods(query,query.trim() ? [] : tools,notes,controller.signal).then(res => { set(res); fail('') })
        .catch(e => { if (!controller.signal.aborted) fail(e.message) })
    },220)
    return () => { clearTimeout(timer); controller.abort() }
  },[tools,query,notes])
  return <section className="ct-methods">
    <div className="ct-title"><BookOpen size={16}/> 方法依据 <small>{data?.library.curated_count || 0} 张来源卡</small></div>
    <label className="ct-search"><Search size={15}/><input placeholder="检索方法或文献，如 DPT" value={query} onChange={e => search(e.target.value)} /></label>
    <label className="ct-notes"><input type="checkbox" checked={notes} onChange={e=>include(e.target.checked)} />包含本地笔记 · {data?.library.notes_count ?? 0} 段</label>
    {notes && <div className="ct-info">放入 PDF 论文或 UTF-8 的 .md、.txt 文件。笔记仅供本地检索，未自动发送给模型。<br/>{data?.library.directory}{data?.library.skipped>0 && <p>已跳过 {data.library.skipped} 个不可用文件。</p>}</div>}
    {error && <p>{error}</p>}
    {data?.cards.length===0 && <p>未命中，请试用工具名或关键词。</p>}
    {data?.cards.map((c,i) => <details key={c.id} open={i===0} className="ct-card">
      <summary><ChevronRight size={14}/><span>{c.title}<small>{c.kind==='note' ? '个人笔记 · 未核验' : [c.source,c.year].filter(Boolean).join(' · ')}</small></span></summary>
      <p>{c.summary}</p>{c.parameters && <p><b>{c.parameters}</b></p>}
      {c.scope && <p>{c.scope}</p>}{c.limitations && <p>{c.limitations}</p>}
      {c.locator && <small>{c.locator} {c.version}</small>}
      {c.kind==='curated' && /^https:\/\//.test(c.url) && <a target="_blank" rel="noreferrer" href={c.url}>查阅原文 <ArrowUpRight size={13}/></a>}
    </details>)}
  </section>
}

function Review({ job, settings }) {
  const [data,set] = useState(null)
  const [loading,load] = useState(false)
  const [error,fail] = useState('')
  async function check(send) {
    load(true); fail('')
    try { set(await api.cellReview(job.run_id,job.id,send ? settings : null)) }
    catch(e) { fail(e.message) } finally { load(false) }
  }
  return <details className="ct-review" onToggle={e=>{ if (e.currentTarget.open && !data && !loading) check(false) }}>
    <summary><FlaskConical size={15}/> 参数复核与模型建议 <small>先查本地意见，展开后可选发给模型</small></summary>
    {data && <>
      {data.advice.map(a=><p key={a}>{a}</p>)}
      <details><summary>预览拟发送的 {data.cards.length} 张证据卡</summary>
        {data.cards.map(c=><p key={c.id}><b>{c.title} · {c.id}</b>　{c.detail}</p>)}
      </details>
      {settings?.api_key ? <button className="button small" disabled={loading} onClick={()=>check(true)}>发送以上汇总给 {settings.model || '已配置模型'} 复核</button> :
        <small>配置审阅模型后可选择发送汇总，原始矩阵和细胞名称留在本机。</small>}
      {data.findings?.map((a,i)=><p key={i}><b>模型建议</b>　{a.text}<small>依据 · {a.source_ids.join(' / ')}</small></p>)}
      {data.missing?.map((a,i)=><p key={i}>需补证据　{a}</p>)}
      {data.findings && !data.findings.length && !data.missing.length && <p>模型未提出可核验的建议。</p>}
    </>}
    {loading && <p>核查证据中…</p>}{error && <p role="alert">{error}</p>}
  </details>
}

function Results({ job, cat, choose, cancel, reuse, settings, batch, focusSub, useBatch, chooseSub, selected, showMap }) {
  const [index,select] = useState(0)
  useEffect(()=>{
    if(!showMap)return
    const i=job?.results?.findIndex(r=>r.tool==='subcluster')
    if(i>=0)select(i)
  },[showMap,job?.id])
  const [zoom,setZoom] = useState(false)
  if (!job) return <p className="ct-info">当前任务还没有选群分析记录。请先选择细胞群并确认分析。</p>
  const result = job.results?.[index]
  const parentJobs=[...new Set(job.groups.map(g=>g.subset_job).filter(id=>id&&cat.groups.some(g=>g.subset_job===id)))]
  const network=result?.network
  const showChildren=result?.tool==='subcluster'&&batch
  const counts=showChildren&&job.groups.length===2?new Map(result.rows.map(row=>[String(row[0]),[row[2],row[3]]])):null
  const pic = job.files?.find(f => f.name===(result?.tool==='subcluster' ? 'subclusters' : result?.tool)+'.png')
  return <>
    <div className="ct-title"><History size={16}/> 分析记录 <small>{cat.jobs.length} 次</small></div>
    <div className="ct-history">
      <select aria-label="历史分析" value={job.id} onChange={e=>choose(e.target.value)}>
        {cat.jobs.map(j=><option key={j.id} value={j.id}>{date(j.created_at)} · {j.scope==='focus'?'焦点 · '+j.groups[0].name+' 与其他 '+(j.groups.length-1)+' 群':j.groups.length>3?(j.scope==='all'?'全体':'自选')+' · '+j.groups.length+' 群':j.groups.map(g=>g.name).join(' / ')} · {j.tools.map(t=>descriptors[t][0]).join(' + ')} · {j.params?.lr_engine?engines[j.params.lr_engine]+" · ":""}{states[j.status]} · {j.id.slice(0,8)}</option>)}
      </select>
      {isBusy(job) ? <button className="button small" onClick={cancel}>取消计算</button> :
        <button className="button small" onClick={reuse} disabled={job.binding!==cat.binding}>调整参数再算</button>}
    </div>
    {parentJobs.length>0&&<div className="sub-origin"><small>来自重聚类</small>
      {parentJobs.map(id=><button type="button" className="text-button" key={id} onClick={()=>choose(id,true)}><GitFork size={13}/>查看来源 {id.slice(0,8)}<ArrowUpRight size={13}/></button>)}
    </div>}
    <div className="ct-info" role="status">
      <b>{job.reused && '已复用 · '}{states[job.status]}</b>　{job.progress?.detail || job.detail}
      {isBusy(job) && <><div className="ct-loading"></div>可关闭此面板继续工作。请保持桌面程序运行。</>}
      {job.binding!==cat.binding && <p>此记录属于较早的 RNA 或注释版本，当前只能查看。</p>}
    </div>
    {network?<details className="atlas-meta"><summary>{result.summary}　查看选群和参数</summary><div className="ct-param-line">{job.groups.map(g=><span key={g.id}>{g.name} · {g.n_cells} 个 · {g.source}</span>)}</div></details>:
    <div className="ct-param-line">{job.groups.map((g,i)=><b key={g.id}>{job.scope&&job.scope!=='pair'?i+1:i?'B':'A'}　{g.name} · {g.n_cells.toLocaleString()} 个 · {g.subset_job?'重聚类 '+g.subset_job.slice(0,8)+' · ':''}原始簇 {g.clusters.join(', ')}</b>)}</div>}
    <div className="ct-param-line">{Object.entries(job.params).map(([k,v])=><span key={k}>{cat.fields[k][0]} {k==='lr_engine'?engines[v]:k==='dpt_root'&&v<0?'自动':v}</span>)}</div>
    {job.warnings?.length>0 && <details className="ct-warn"><summary>{job.warnings.length} 项解读提醒 · {job.warnings[0]}</summary>{job.warnings.slice(1).map((w,i)=><p key={i}>{w}</p>)}</details>}
    {result && <>
      <Review job={job} settings={settings}/>
      {!network&&<><div className="ct-switch">{job.results.map((r,i)=><button className={i===index?'active':''} onClick={()=>select(i)} key={r.tool}>{descriptors[r.tool][0]}</button>)}</div>
      <div className="ct-title">{result.title}</div><p>{result.summary}</p></>}
      {result.tool==='subcluster'&&job.binding===cat.binding&&cat.unavailable?.includes(job.id)&&<p className="ct-warn">亚簇映射未通过核验，暂时无法选用。请复查导出文件或重新计算。</p>}
      {result.trajectory && <section className="ct-trace" aria-label="拟时序覆盖">
        <div><small>起点 · {result.trajectory.root_policy==='cluster'?'指定簇':'自动'}</small><b>原始簇 {result.trajectory.root_cluster}</b></div>
        <div><small>候选细胞</small><b>{result.trajectory.root_candidates.toLocaleString()}</b></div>
        <div><small>起点可达</small><b>{result.trajectory.reachable_cells.toLocaleString()} / {result.trajectory.total_cells.toLocaleString()}</b></div>
        <div><small>扩散分量数</small><b>{result.trajectory.n_dcs}</b></div>
        <p>星号标出最接近候选细胞主成分质心的根细胞。dpt.csv 中 root 为 True 的行可定位起点。拟时序仅表示相对顺序。
          {result.trajectory.valid_cells<result.trajectory.total_cells && <strong> {result.trajectory.total_cells-result.trajectory.valid_cells} 个细胞无有效值，图中显示为灰色，导出值留空。</strong>}</p>
      </section>}
      {result.statistics&&<EvidenceTable stats={result.statistics}/>}
      {network?<AtlasView result={result}/>:<div className={'ct-report'+(showChildren?' sub-map':'')}>
        {pic && <button aria-label="放大结果图" onClick={()=>setZoom(true)}><img alt={result.title} src={href(job,pic.name)}/></button>}
        {!showChildren&&<div className="ct-table"><table><thead><tr>{result.columns.map(c=><th key={c}>{c}</th>)}</tr></thead><tbody>
          {result.rows.map((row,i)=><tr key={i}>{row.map((v,j)=><td key={j}>{v ?? '—'}</td>)}</tr>)}
        </tbody></table>{!result.rows.length && <p>没有符合条件的条目，请结合阈值和检出率复核。</p>}</div>}
      {showChildren&&<div className="sub-result">
        <div className="sub-result-heading"><Boxes size={15}/> {batch.label}<small>分辨率 {batch.resolution} · 版本 {batch.id.slice(0,8)}</small></div>
        <SubclusterList batch={batch} onChoose={chooseSub} selected={selected} onFocus={focusSub} onUse={useBatch} counts={counts}/>
      </div>}
      </div>}
      {zoom && pic && <Modal title={result.title} className="celltools" onClose={()=>setZoom(false)}><img className="ct-full" alt={result.title} src={href(job,pic.name)}/></Modal>}
      <div className="ct-title"><Download size={16}/> 导出与复现 <small>analysis.json 含选群、参数与方法出处</small></div>
      <div className="ct-exports">{job.files.map(f=><a key={f.name} download={f.name} href={href(job,f.name)}>{f.name}</a>)}</div>
    </>}
  </>
}

export function CellTools({ run, plan, settings, onClose, onCompose, onBulk }) {
  const [cat,setCat] = useState(null)
  const [tools,setTools] = useState([])
  const [groups,setGroups] = useState([])
  const [params,setParams] = useState({})
  const [extraGroup,includeGroup] = useState(false)
  const [job,setJob] = useState(null)
  const [tab,setTab] = useState('plan')
  const [networkPlan,prepare]=useState(null)
  const [error,fail] = useState('')
  const [message,hint] = useState('')
  const [sending,submit] = useState(false)
  const [source,setSource] = useState(null)
  const toolsHeading=useRef(null)
  const targetHeading=useRef(null)
  const [showMap,setShowMap] = useState('')
  const batches=useMemo(()=>subclusterBatches(cat),[cat])
  const previous=(cat?.jobs||[]).filter(j=>j.binding!==cat.binding&&j.status==='completed'&&j.tools.includes('subcluster'))
  const batch=batches.find(b=>b.id===source?.id)
  function display(value) {
    if (value.status==='completed' && value.tools.includes('subcluster') && !batches.some(b=>b.id===value.id)) {
      api.cellOptions(run.id).then(data=>setCat(old=>old.binding===data.binding?
        {...old,groups:data.groups,unavailable:data.unavailable}:old)).catch(e=>fail(e.message))
    }
    setJob(value)
    setCat(current=>({...current,jobs:[value,...current.jobs.filter(j=>j.id!==value.id)].sort((a,b)=>b.created_at.localeCompare(a.created_at))}))
  }
  function populate(data,input) {
    if(input.scope && input.scope!=='pair') {prepare(input);setTab('atlas');setParams(paramsFor(data,{}));setTools(['de','ora']);return}
    setTab(input.cohort?'cohort':'plan')
    const context=subclusterContext(data,input)
    setSource(context.source)
    setGroups(context.ids)
    const selected=input.tools||[]
    setTools(selected.includes('ora')&&!selected.includes('de')?['de',...selected]:selected)
    includeGroup(Boolean(context.ids[1]))
    setParams(paramsFor(data,input.params))
    hint([...(input.warnings||[]),context.warning].filter(Boolean).join(' '))
  }
  useEffect(()=>{
    const ac = new AbortController()
    api.cellOptions(run.id,ac.signal).then(data=>{
      setCat(data)
      const stale = plan?.binding && plan.binding!==data.binding
      populate(data,stale ? {} : plan || data.draft)
      if (stale) hint('注释版本已切换，请重新选群。')
      const active = data.jobs.find(isBusy)
      const jid = plan?.job || active?.id || data.jobs[0]?.id
      if (jid) return api.cellStatus(run.id,jid).then(value=>{
        if (ac.signal.aborted) return
        setJob(value)
        if (plan?.job || !plan && active) setTab('history')
      })
    }).catch(e=>{ if (!ac.signal.aborted) fail(e.message) })
    return ()=>ac.abort()
  },[run.id,plan])
  useEffect(()=>{
    if (!isBusy(job)) return
    let closed=false, timer
    const poll=()=>api.cellStatus(run.id,job.id).then(res=>{ if (!closed) { display(res); fail('') } })
      .catch(e=>{ if (!closed) { fail(e.message); timer=setTimeout(poll,3500) } })
    timer=setTimeout(poll,1400)
    return ()=>{closed=true; clearTimeout(timer)}
  },[job,run.id])
  const needPair=tools.some(k=>['de','ora','lr'].includes(k))
  const showPair=needPair||extraGroup
  const pair = (showPair?[0,1]:[0]).map(i=>cat?.groups.find(g=>g.id===groups[i]))
  const siblings=pair[0]?.subset_job&&pair[0].subset_job===pair[1]?.subset_job
  const overlap = Boolean(pair[0]&&pair[1]&&(pair[0].id===pair[1].id ||
    (!siblings&&pair[0].clusters.some(c=>pair[1].clusters.includes(c)))))
  const mismatch=pair.some(g=>g&&(source?g.subset_job!==batch?.id:!!g.subset_job))
  const candidate=pair.some(g=>g?.source==='候选待核'||g?.parent_sources?.includes('候选待核'))
  const associated=batches.filter(b=>b.parents.some(id=>pair.some(g=>g?.id===id)))
  const fields = Object.entries(cat?.fields || {}).filter(([,s])=>s[5].some(t=>tools.includes(t)))
  const valid = fields.every(([k,s])=>params[k]!=='' && params[k]>=s[2] && params[k]<=s[3] && (s[4]!==1 || Number.isInteger(+params[k])))
  const count=pair.reduce((sum,g)=>sum+(g?.n_cells||0),0)
  const roots=pair[0]?.clusters.filter(c=>/^\d+$/.test(c)) || []
  const rootSize=c=>pair[0]?.subset_job?pair[0].source_counts?.[c]:cat.groups.find(g=>g.id==='c'+c)?.n_cells
  const dpt=tools.includes('dpt')
  const invalidRoot=dpt && params.dpt_root>=0 && !roots.includes(String(params.dpt_root))
  const graph=tools.some(k=>['subcluster','dpt'].includes(k))
  const reason=source&&!batch?'请选择母群和重聚类版本':mismatch?'请重新选择同一版亚簇':
    !tools.length?'请选择分析工具':!pair[0]?(source?'请选择目标亚簇':'请选择目标群'):showPair&&!pair[1]?(source?'请选择 B 亚簇':'请选择 B 群'):
    overlap?'两群有重叠，请更换细胞群':invalidRoot?'起点簇不属于目标群，请重新选择':
    pair.some(g=>g.n_cells<3)?'每群至少需要 3 个细胞':graph&&count<20?'重建邻居图至少需要 20 个细胞':
    graph&&+params.n_neighbors>=count?'邻居数须小于细胞总数':!valid?'请核对参数范围':''
  const ready = !reason
  function changeGroups(a,b) {
    if(a!==groups[0])setParams(prev=>({...prev,dpt_root:-1}))
    setGroups([a,b])
    fail('');hint('')
  }
  function chooseMode(dual) {
    includeGroup(dual)
    if(!dual) {
      changeGroups(groups[0],null)
      setTools(prev=>prev.filter(k=>['dpt','subcluster'].includes(k)))
    }
  }
  const busy = cat?.jobs.some(isBusy)
  function toggle(k) {
    fail('')
    if (['dpt','subcluster'].includes(k) && !tools.includes(k) && !groups[1] && needPair) {
      chooseMode(false)
      setTools(prev=>[...prev,k])
      return
    }
    setTools(prev=>{
      const next = new Set(prev)
      if (next.has(k)) { next.delete(k); if (k==='de') next.delete('ora') }
      else { next.add(k); if (k==='ora') next.add('de') }
      return Object.keys(descriptors).filter(t=>next.has(t))
    })
  }
  async function start(custom){
    if ((!ready && !custom) || sending || busy) return
    submit(true); fail('');setShowMap('')
    try {
      const item=await api.cellSubmit(run.id,custom||{groups:pair.map(g=>g.id),tools,binding:cat.binding,
        params:Object.fromEntries(fields.map(([k])=>[k,Number(params[k])]))})
      display(item); setTab('history')
    } catch(e) {fail(e.message)} finally { submit(false) }
  }
  function focusSub(g) {
    const outside=cat.groups.filter(x=>!x.clusters.some(c=>g.clusters.includes(c)))
    const types=outside.filter(x=>x.kind==='type')
    const others=types.length?types:outside.filter(x=>x.kind==='cluster')
    prepare({scope:'focus',groups:[g.id,...others.map(x=>x.id)],
      warnings:types.length?[]:['没有可用的其他命名类型，请核对自动列出的外部原始簇。']})
    setTab('atlas')
  }
  function openJob(id,map=false){
    setShowMap(map?id:'')
    api.cellStatus(run.id,id).then(value=>{display(value);setTab('history')}).catch(e=>fail(e.message))
  }
  function switchSource(value) {
    setSource(value)
    changeGroups(null,null)
    setParams(prev=>({...prev,dpt_root:-1}))
    includeGroup(false)
    setTab('plan')
  }
  function enterBatch(b){
    if(source?.id!==b.id){
      switchSource({family:b.family,id:b.id})
      if(tab==='history'){setTools([]);setParams(paramsFor(cat,{}))}
    }else setTab('plan')
  }
  function backToParents(b) {
    const parent=batches.find(v=>v.groups.some(g=>g.id===b.parents[0]))
    setSource(parent?{family:parent.family,id:parent.id}:null)
    changeGroups(...b.parents)
    includeGroup(b.parents.length>1)
  }
  function chooseSub(g,target){
    const b=batches.find(v=>v.id===g.subset_job)
    if(!b)return
    const same=source?.id===b.id
    setSource({family:b.family,id:b.id})
    if(target==='dpt'||target==='subcluster'){
      setTools([target])
      includeGroup(false)
      changeGroups(g.id,null)
      if(tab==='history')setParams(paramsFor(cat,{}))
    }else{
      const ids=same?[groups[0],showPair?groups[1]:null]:[null,null]
      ids[target]=ids[target]===g.id?null:g.id
      changeGroups(...ids)
      if(ids[1])includeGroup(true)
      if(!same&&tab==='history'){
        setTools([])
        setParams(paramsFor(cat,{}))
      }
    }
    setTab('plan')
  }
  function choosePairTools(){
    setTools(['de','ora'])
    includeGroup(true)
    setParams(prev=>({...prev,dpt_root:-1}))
    fail('');hint('')
  }
  function useSubclusters(){
    const available=associated.length?associated:batches
    const family=available.length&&new Set(available.map(b=>b.family)).size===1?available[0].family:''
    switchSource({family,id:available.length===1?available[0].id:''})
  }
  return <Modal className="celltools" title="选群分析" onClose={onClose}>
    <div className="ct-bar"><div className="ct-switch">
      <button className={tab==='plan'?'active':''} onClick={()=>setTab('plan')}><SlidersHorizontal size={14}/> 选群与阈值</button>
      <button className={tab==='atlas'?'active':''} onClick={()=>setTab('atlas')}><Network size={14}/> 互作网络</button>
      <button className={tab==='cohort'?'active':''} onClick={()=>setTab('cohort')}><Network size={14}/>多样本通讯</button>
      <button disabled={!cat} onClick={()=>onBulk({binding:cat.binding,groups:tab==='plan'?pair.filter(Boolean).map(g=>g.id):[],params:{fdr:params.fdr,log2fc:params.log2fc},ora:tools.includes('ora')})}><Layers3 size={14}/>多样本差异</button>
      <button className={tab==='history'?'active':''} onClick={()=>setTab('history')}><History size={14}/> 结果记录 · {cat?.jobs.length || 0}{busy && ' · 运行中'}</button>
    </div><span>{run.title}</span></div>
    {error && <p role="alert" className="ct-warn">{error}</p>}
    {!cat && !error && <p className="ct-info">读取当前 RNA 和标签版本…</p>}
    {cat && tab==='cohort' && <Cohort openAtlas={()=>setTab('atlas')}/>}
    {cat && tab==='atlas' && <AtlasPlan cat={cat} initial={networkPlan} busy={busy} sending={sending} onStart={start} Methods={Methods}
      showActive={()=>{const a=cat.jobs.find(isBusy);api.cellStatus(run.id,a.id).then(display).catch(e=>fail(e.message));setTab('history')}}/>}
    {cat && tab==='history' && <div className="ct-results"><Results key={job?.id} job={job} cat={cat} settings={settings} focusSub={focusSub}
      batch={batches.find(b=>b.id===job?.id)} chooseSub={chooseSub} selected={source?.id===job?.id?groups:[]}
      useBatch={enterBatch} showMap={showMap===job?.id} choose={openJob}
      cancel={()=>api.cellCancel(run.id,job.id).then(display).catch(e=>fail(e.message))}
      reuse={()=>{populate(cat,{...job,groups:job.groups.map(g=>g.id),warnings:[]})}} /></div>}
    {cat && tab==='plan' && <>
      <div className="ct-plan"><div className="ct-core">
        <div className="ct-title sub-anchor" ref={targetHeading}><span>01</span> 分析对象 <button className="text-button" onClick={()=>setTab('atlas')}><Network size={14}/>全体或亚簇互作 →</button></div>
        {previous.length>0&&<details className="ct-info" open={!batches.length}>
          <summary style={{cursor:'pointer'}}>有 {previous.length} 份重聚类来自其他注释或 RNA 版本</summary>
          <p>可查看原图和导出表。当前细胞归属可能已变，请按当前注释重新选群，或在版本页核对原记录。</p>
          {previous.map(j=><button key={j.id} type="button" className="text-button" onClick={()=>openJob(j.id,true)}>
            <History size={14}/>查看历史亚簇 · {j.groups.map(g=>g.name).join(' / ')} · {j.id.slice(0,8)}
          </button>)}
        </details>}
        <div className="sub-toolbar">
          <div className="sub-level" role="group" aria-label="分组来源">
            <button type="button" aria-pressed={!source} onClick={()=>{if(source)switchSource(null)}}>细胞类型与原始簇</button>
            <button type="button" aria-pressed={!!source} onClick={()=>{if(!source)useSubclusters()}}>重聚类亚簇 <span>{batches.length} 版</span></button>
          </div>
          <div className="ct-switch" role="group" aria-label="分析范围">
            <button type="button" className={!showPair?'active':''} aria-pressed={!showPair} onClick={()=>chooseMode(false)}>单群探索</button>
            <button type="button" className={showPair?'active':''} aria-pressed={showPair} onClick={()=>chooseMode(true)}>{needPair?'双群比较':'联合两群'}</button>
          </div>
        </div>
        {source&&<BatchSelector batches={batches} batch={batch} source={source} onSelect={switchSource} onParent={backToParents}
          onCreate={()=>{switchSource(null);setTools(['subcluster'])}}/>}
        {(!source||batch)&&<>
          <div className={'ct-pair'+(showPair?'':' ct-single')}>
            {pair.map((g,i)=><React.Fragment key={i}>
              {i===1 && <button className="icon-button" aria-label="交换两群" onClick={()=>changeGroups(groups[1],groups[0])}><ArrowLeftRight size={17}/></button>}
              <div className={'ct-group g'+i}><label>{i?needPair?'B · 对照群':'B · 共同建图':showPair?'A · 目标群':'目标细胞群'}
                <select value={groups[i]||''} onChange={e=>i?changeGroups(groups[0],e.target.value):changeGroups(e.target.value,groups[1])}>
                  <option value="">{source?'选择亚簇':'选择细胞群'}</option>
                  {source?batch.groups.map(x=><option key={x.id} value={x.id} disabled={x.id===pair[1-i]?.id}>亚簇 {x.subcluster} · {x.n_cells.toLocaleString()} 个细胞</option>):
                  ['type','subtype','cluster'].map((kind,n)=><optgroup key={kind} label={['细胞类型','细胞亚型','Leiden 簇'][n]}>
                    {cat.groups.filter(x=>x.kind===kind).map(x=>{
                      const related=batches.filter(b=>b.parents.includes(x.id)).length
                      return <option key={x.id} value={x.id}>{x.name}{x.label?' · '+x.label:''} · {x.n_cells.toLocaleString()}{related?' · 有亚簇':''}</option>
                    })}
                  </optgroup>)}
                </select></label>
                <small>{g ? g.subset_job?batch.label+' · '+batch.id.slice(0,8):g.source+' · 簇 '+g.clusters.join(', ') :
                  source?'只能选择同一版本下的不同亚簇':showPair?'同一细胞不能重复进入两组':'可按类型、亚型或原始 Leiden 簇选择'}</small>
              </div>
            </React.Fragment>)}
          </div>
          <small className="sub-range">{needPair?'切换到单群会移除需要对照的工具。':!tools.length?'选择工具后会自动调整范围。':showPair?'两群共同建图，拟时序从 A 群出发。':'只分析所选细胞，无需对照。'}</small>
        </>}
        {(message || mismatch || overlap || candidate) && <p className="ct-warn">{mismatch?'选群版本不一致，请重新选择。':overlap?'两群有重复细胞，请重新选择。':message || '选群或母群中含候选标签，请先复核细胞身份。'}</p>}
        {Boolean(cat.unavailable?.length)&&<p className="ct-warn">部分亚簇记录未通过文件核验，请查看结果记录。</p>}
        {batch&&<div className="sub-active">
          <div className="sub-shortcuts">
            <button className="button small" type="button" disabled={batch.groups.length<2} onClick={choosePairTools}><Layers3 size={14}/>两亚簇功能富集</button>
            <button className="button small" type="button" disabled={batch.groups.length<2} onClick={()=>{
              prepare({scope:'multi',groups:batch.groups.map(g=>g.id)});setTab('atlas')
            }}><Network size={14}/>本版亚簇互作网络</button>
            {onCompose&&siblings&&!overlap&&!mismatch&&<button className="button small sub-compose" type="button"
              title="将所选亚簇和富集需求填入对话，编辑后再发送"
              onClick={()=>onCompose('对版本 '+batch.id.slice(0,8)+' 的亚簇 '+pair[0].subcluster+' 和 '+pair[1].subcluster+' 进行功能富集')}>
              <MessageSquareText size={14}/>带回对话
            </button>}
            <small>{tools.includes('ora')?'已联动差异表达和富集':'快捷选择会切换工具，确认后运行'}</small>
          </div>
          <SubclusterList key={batch.id} batch={batch} selected={pair.map(g=>g?.id)} onFocus={focusSub}
            onChoose={chooseSub} onOpen={id=>openJob(id,true)}/>
        </div>}
        <RelatedBatches batches={associated} active={!!source} onUse={enterBatch} onChoose={chooseSub} onFocus={focusSub} onOpen={id=>openJob(id,true)}/>
        <div className="ct-title sub-anchor" ref={toolsHeading}><span>02</span> 分析工具 <button type="button" className="text-button" onClick={()=>targetHeading.current?.scrollIntoView({block:'start'})}>返回选群</button> <small>多选可联合运行 · 富集自动联动差异表达</small></div>
        <div className="ct-grid">{Object.entries(descriptors).map(([k,[title,desc,Icon]])=>
          <button type="button" key={k} aria-pressed={tools.includes(k)} onClick={()=>toggle(k)}><Icon size={17}/><span>{title}<small>{desc}</small></span>{tools.includes(k)&&<Check size={15}/>}</button>)}</div>
        <div className="ct-title"><span>03</span> 参数设置 <button className="text-button" onClick={()=>setParams(paramsFor(cat,{}))}>恢复探索默认值</button>
          {tools.includes('de') && <button className="text-button" title="仅调整最低检出比例和 log₂FC。互作共用检出比例。" onClick={()=>setParams({...params,min_pct:0.01,log2fc:0.1})}>参考 Seurat 数值</button>}</div>
        <div className="ct-fields">{fields.map(([k,[title,base,min,max,step]])=>k==='dpt_root'?
          <label key={k}>拟时序起点
            <select value={params.dpt_root??-1} disabled={!pair[0]} onChange={e=>{setParams({...params,dpt_root:Number(e.target.value)});hint('');fail('')}}>
              <option value={-1}>自动 · {showPair?'A 群':'群内'}代表细胞</option>
              {invalidRoot&&<option disabled value={params.dpt_root}>簇 {params.dpt_root} · 请重新选择</option>}
              {roots.map(c=><option key={c} value={c}>原始 Leiden 簇 {c}{rootSize(c)?' · '+rootSize(c).toLocaleString()+' 个':''}</option>)}
            </select>
            <small>{pair[0]?showPair?'仅可选择 A 群内的原始簇':'可指定目标群内的原始簇':'先选择目标细胞群'}</small>
          </label>:
          <label key={k}>{title}<input type="number" min={min} max={max} step={step} value={params[k]??''} onChange={e=>setParams({...params,[k]:e.target.value})}/><small>默认 {base} · {min} 至 {max}</small></label>)}</div>
        {!valid && <p className="ct-warn">请核对数值范围，邻居数和种子须为整数。</p>}
        <p className="ct-info">数值供探索筛选，方法依据见右侧。{tools.includes('de') && '本地按细胞比较，不能替代按供体重复的验证。Seurat 参考仅替换两项阈值。'}{tools.includes('lr') && '互作与差异共用检出比例，共表达仅代表候选关系。'}{tools.includes('dpt') && '从指定簇或目标群中选取离其主成分质心最近的细胞作为起点。请核对生物学起点与谱系连续性，拟时序不代表真实时间。'}</p>
      </div><Methods tools={tools}/></div>
      <div className="ct-footer sub-footer"><small>{batch&&<strong>{batch.label} · {pair.map((g,i)=>g?(i?'B':'A')+' 亚簇 '+g.subcluster:'').filter(Boolean).join(' / ')||'待选亚簇'}　</strong>}{tools.length>0?tools.map(t=>descriptors[t][0]).join(' + '):'未选工具'} · {count.toLocaleString()} 个细胞 · <span role="status">{reason || '保留原始结果'}</span></small>
        <button type="button" className="text-button sub-jump" onClick={()=>toolsHeading.current?.scrollIntoView({block:'start'})}><SlidersHorizontal size={13}/>工具与参数</button>
        {busy ? <button className="button primary" onClick={()=>{const a=cat.jobs.find(isBusy); api.cellStatus(run.id,a.id).then(display).catch(e=>fail(e.message)); setTab('history')}}>查看运行进度</button> :
        <button className="button primary" disabled={!ready||sending} onClick={()=>start()}><Play size={14}/>{sending?'正在提交':'确认并在本机运行'}</button>}</div>
    </>}
  </Modal>
}
