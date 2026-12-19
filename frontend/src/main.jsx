import React, { useCallback, useEffect, useRef, useState } from 'react'
import { createRoot } from 'react-dom/client'
import {
  Activity, ArrowDown, ArrowUpRight, Check, ChevronRight, CircleAlert, CircleHelp,
  Dna, FileChartColumn, FileText, FlaskConical, FolderOpen, GitBranch, ListTree, MessageSquare,
  PanelRight, Pause, Play, Plus, RefreshCw, Send, Settings2, Trash2, X,
} from 'lucide-react'
import { api } from './client'
import { NewRun } from './RNAImport'
import { clearUploads, uploadRNA } from './rnaInput'
import { AnnotationWorkspace, canAnnotate } from './annotation'
import { Pseudobulk } from './Pseudobulk'
import { CellTools } from './cellTools'
import { Blocks, BookOpen, Network, Layers3 } from 'lucide-react'
import { MethodLibrary, Omics, LatestAnalysis } from './studio'
import { ModelSettings, modelError } from './modelSettings'
import { Empty, Feedback, Inspector, Modal, Status } from './panels'
import { date, fileSize, readable, stageNames } from './view'
import { ResponseDetails, ResponseMode } from './workspaceChat'
import { SampleSummary } from './SampleSummary'
import { TaskPlan } from './TaskPlan'
import './style.css'
import './workspace.css'
import './studio.css'

const parameters = [
  ['min_genes', '最低基因数', 'integer'], ['max_genes', '最高基因数', 'integer'],
  ['max_mt_pct', '最高线粒体比例（%）', 'decimal'], ['resolution', 'Leiden 分辨率', 'decimal'],
]
const descriptions = {
  confirm: '确认后会记录此次人工决定。',
  rollback: '从此版本恢复流程状态。已经归档的操作仍可查阅。',
  replay: '在当前数据上重新运行此阶段，并保留操作记录。',
}

function readHash() {
  try { return decodeURIComponent(location.hash.slice(1)) } catch { return '' }
}

function modelFields(settings) {
  return Object.fromEntries(Object.entries(settings).map(([key, value]) => [key, value.trim()]).filter(([, value]) => value))
}

function Logo() {
  return <div className="brand"><span className="brand-icon"><Dna size={24} strokeWidth={1.8} /></span><div><strong>BioHarness</strong><span>单细胞工作台</span></div></div>
}

function FileEntry({ item, remove }) {
  const name = item.path || item.relative_path || item.name
  return <li className="file-entry"><FileText size={16} /><span><strong title={name}>{name}</strong><small>{fileSize(item.size)}</small></span>
    {remove && <button className="icon-button" onClick={remove} type="button" aria-label={`移除 ${name}`}><X size={15} /></button>}
  </li>
}

function Sidebar({ runs, selected, onSelect, onNew, onDemo, onDelete, busy, online, demoAvailable, onLibrary, onOmics }) {
  return <aside className="sidebar" aria-label="任务列表">
    <Logo />
    <div className="sidebar-actions">
      <button className="button new-task" onClick={onNew}><Plus size={17} />新建任务</button>
      <button className="button demo-side" onClick={onOmics}><Layers3 size={16}/>多组学分析<ArrowUpRight size={14}/></button>
      <button className="button demo-side" onClick={onLibrary}><BookOpen size={16}/>方法与文献<ArrowUpRight size={14}/></button>
      <button className="button demo-side" onClick={onDemo} disabled={busy || !online || !demoAvailable}><FlaskConical size={16} />运行公开示例<ArrowUpRight size={14} /></button>
    </div>
    <div className="history-head"><h2>运行记录</h2><span>{runs.length}</span></div>
    <nav className="run-list" aria-label="最近任务">
      {runs.map((run) => <div className="task-row" key={run.id}>
        <button className={`run-item${selected === run.id ? ' selected' : ''}`} onClick={() => onSelect(run.id)} aria-current={selected === run.id ? 'page' : undefined}>
          <span className="run-item-icon"><MessageSquare size={15} /></span><span className="run-item-label"><strong>{run.title || 'RNA 分析任务'}</strong><small>{date(run.updated_at || run.created_at)}</small></span><Status value={run.status} compact />
        </button>
        <button className="icon-button task-remove" type="button" disabled={!online || run.status === 'running' || run.pause_requested} title={run.status === 'running' || run.pause_requested ? '运行结束后可删除' : '删除任务'} aria-label={`删除任务 ${run.title || 'RNA 分析任务'}`} onClick={() => onDelete(run)}><Trash2 size={14} /></button>
      </div>)}
      {!runs.length && <p className="sidebar-empty">计算任务会保存在这里。</p>}
    </nav>
    <div className="sidebar-foot"><span className="sidebar-foot-line" /><span><Activity size={14} />本地工作区　v0.1.10</span></div>
  </aside>
}

function RunActionBar({ run, busy, onAction, onApprove }) {
  const stage = run.stage || undefined
  if (run.status === 'running') return <button className="button small" disabled={busy || run.pause_requested} onClick={() => onAction({ action: 'pause' })}><Pause size={15} />{run.pause_requested ? '等待阶段结束' : '申请暂停'}</button>
  if (run.status === 'paused') return <button className="button primary small" disabled={busy} onClick={() => onAction({ action: 'resume' })}><Play size={15} />恢复运行</button>
  if (run.status === 'awaiting_approval') return <button className="button primary small" disabled={busy} onClick={onApprove}><Check size={15} />复核并批准</button>
  if (run.status === 'failed') return <button className="button small" disabled={busy} onClick={() => onAction({ action: 'replay', stage })}><RefreshCw size={14} />重放当前阶段</button>
  if (run.status === 'ready') return <button className="button primary small" disabled={busy} onClick={() => onAction({ action: 'advance' })}><Play size={15} />推进工作流</button>
  return null
}

function Chat({ run, compose, consumed, messages, busy, dialog, actionBusy, canUseModel, onSend, onAction, setConfirm, onInspector, onRevise, onFailure, onReplace, onAnnotation, onChatAction, onChatSource }) {
  const [question, setQuestion] = useState('')
  const [analysisRevision,refreshAnalysis]=useState(0)
  const composer=useRef(null)
  useEffect(()=>{
    if(compose?.runId!==run.id)return
    setQuestion(old=>old.trim()?old.trim()+'\n'+compose.text:compose.text)
    consumed(null)
    requestAnimationFrame(()=>composer.current?.focus())
  },[compose,consumed,run.id])
  const [modelPlan, setModelPlan] = useState(canUseModel)
  useEffect(()=>{setModelPlan(canUseModel)},[canUseModel])
  const stage = (run.stages || []).find((item) => item.id === run.stage)
  const tail = useRef(null)
  useEffect(() => { if(messages.length||busy)tail.current?.scrollIntoView({ block: 'nearest' }) }, [messages.length, busy])

  function followUp(text) {
    if (!busy) { setQuestion(''); onSend(text, canUseModel && modelPlan) }
  }

  function send(event) {
    event.preventDefault()
    const text = question.trim()
    if (!text || busy) return
    setQuestion('')
    onSend(text, canUseModel && modelPlan)
  }

  return <main className="main-content current-run" id="main-content" tabIndex={-1}>
    <div className="run-header"><span className="breadcrumb">项目任务<ChevronRight size={13} />当前运行</span>
      <div className="run-title-row"><h1>{run.title || 'RNA 分析任务'}</h1><Status value={run.status} /></div>
      <div className="run-toolbar"><span><ListTree size={15} />{stageNames[run.stage] || stage?.title || '分析工作流'}</span><div>{canAnnotate(run) && <><button className="button small" onClick={onAnnotation}><Dna size={15} />精细注释</button>
        <button className="button small" onClick={() => onChatAction({ id:'open-tools' })}><Blocks size={15}/>选群分析</button>
        <button className="button primary small" onClick={() => onChatAction({id:'open-tools',plan:{scope:'all'}})}><Network size={15}/>互作网络</button>
        <button className="button small" onClick={()=>onChatAction({id:'pseudobulk'})}><Layers3 size={15}/>多样本差异</button></>}<button className="button small" disabled={actionBusy || run.status === 'running'} onClick={()=>onRevise()}><GitBranch size={15} />修订</button>
        <RunActionBar run={run} busy={actionBusy} onAction={onAction} onApprove={() => setConfirm({ type: 'approve', stage: run.stage })} /></div></div>
    </div>
    <div className="chat-scroll">
      <div className="conversation" aria-label="当前对话" aria-live="polite">
        <section className="chat-message initial-question"><span className="avatar user-avatar">研究</span><div><div className="message-header"><strong>研究问题</strong><time>{date(run.created_at)}</time></div><p>{run.question || '单细胞 RNA 分析'}</p>
          {run.files?.length > 0 && <details open={run.files.length<=6}><summary style={{cursor:'pointer',color:'var(--muted)',fontSize:'12px'}}>本机输入 · {run.files.length} 个文件</summary><ul className="files uploaded-files">{run.files.map((item) => <FileEntry key={item.id || item.name} item={item} />)}</ul></details>}</div></section>
        {canAnnotate(run)&&<LatestAnalysis run={run} refresh={analysisRevision} onAction={onChatAction} paused={dialog==='tools'||dialog==='pseudobulk'}/>}
        <SampleSummary key={run.id} run={run} onRevise={onRevise} onInspector={onInspector} busy={actionBusy}/>
        {run.status === 'awaiting_approval' && <section className="approval-card"><span className="file-icon"><CircleAlert size={19} /></span><div><strong>{stageNames[run.stage] || stage?.title || '当前阶段'}需要人工复核</strong><p>检查运行记录和支持证据后，记录批准决定。</p></div><button className="button small" onClick={onInspector}><PanelRight size={15} />查看依据</button></section>}
        {run.status === 'failed' && <section className="approval-card failure-card"><span className="file-icon"><CircleAlert size={19} /></span><div><strong>{stageNames[run.stage] || '当前阶段'}未通过</strong><p>查看流程记录中的检查结果和处理办法。</p></div><div className="failure-actions"><button className="button small" onClick={onFailure}><PanelRight size={15} />查看检查记录</button>{run.stage === 'verify' && <button className="button small" onClick={onReplace}><FolderOpen size={15} />更换输入</button>}</div></section>}
        {run.status === 'complete' && <section className="approval-card complete-card"><span className="file-icon"><Check size={19} /></span><div><strong>流程已归档</strong><p>可以查看质量指标并打开分析产物。</p></div><button className="button small" onClick={onInspector}><FileChartColumn size={15} />查看结果</button></section>}
        {messages.map((item, index) => <section className={`chat-message ${item.role}`} key={`${index}-${item.role}`}><span className={`avatar ${item.role === 'user' ? 'user-avatar' : 'assistant-avatar'}`}>{item.role === 'user' ? '你' : <Dna size={19} />}</span>
          <div><div className="message-header"><strong>{item.role === 'user' ? '你' : item.role === 'error' ? '请求状态' : '分析助手'}</strong><ResponseMode mode={item.answer?.mode} /></div>
            <p>{readable(item.text)}</p>{item.answer && <ResponseDetails runId={run.id} answer={item.answer} onAction={onChatAction} onFollowUp={followUp} onSource={onChatSource} latest={index === messages.length - 1 && !busy} />}</div></section>)}
        <TaskPlan run={run} onCompleted={()=>refreshAnalysis(n=>n+1)} dialog={dialog} messages={messages} busy={busy || actionBusy} onAction={onChatAction} onPlan={followUp}
          onInspector={onInspector} onApprove={()=>setConfirm({type:'approve',stage:run.stage})} onRun={onAction}/>
        {busy && <p className="muted message-progress" role="status"><Activity size={15} />正在核对任务、可用工具和分析依据…</p>}
        {!messages.length && !busy && canAnnotate(run) && <div className="chat-empty-prompts" aria-label="常用问题">
          <button type="button" className="button small" onClick={()=>setQuestion('请根据当前任务规划精细注释、目标细胞群重聚类、拟时序和细胞互作分析')}><ListTree size={15}/>规划后续任务</button>
          <button type="button" className="button small" onClick={() => followUp('构建所有细胞类型的互作网络，每群至少10个细胞')}><Network size={15} />全体细胞互作</button>
          <button type="button" className="button small" onClick={() => followUp('生成初步注释，并准备手工精细注释')}><Dna size={15} />准备注释</button>
          <button type="button" className="button small" onClick={() => followUp('查看注释结果和 UMAP 图')}><FileChartColumn size={15} />查看注释和 UMAP</button>
          <button type="button" className="button small" onClick={() => followUp('哪些质控指标需要复核？')}><Activity size={15} />复核质控</button>
          <button type="button" className="button small" onClick={() => setQuestion('对簇 0 和簇 1 做差异表达与功能富集，FDR 0.05')}><Blocks size={15}/>比较两个簇</button>
        </div>}
        <div ref={tail} />
      </div>
    </div>
    <form className="chat-composer" onSubmit={send}><label htmlFor="chat-question" className="visually-hidden">向当前任务提问</label>
      <textarea ref={composer} id="chat-question" rows={2} maxLength={1500} value={question} onChange={(event) => setQuestion(event.target.value)} placeholder={canAnnotate(run) ? '例如，对 T 细胞的亚簇 0 和 1 做功能富集，FDR 0.05' : '例如，帮我规划从联合聚类到精细注释和拟时序的任务'}
        onKeyDown={(event) => { if (event.key === 'Enter' && !event.shiftKey && !event.nativeEvent.isComposing) { event.preventDefault(); event.currentTarget.form.requestSubmit() } }} />
      <div><div className="composer-scope">
        {canUseModel ? <label title="允许将本轮选群需求和公开方法摘要，或难以匹配的提问发送给配置的模型。请勿填写个人信息。"><input type="checkbox" checked={modelPlan} onChange={(event) => setModelPlan(event.target.checked)} />启用模型规划 · 发送提问和方法摘要</label>
          : <span>可查图、簇标记、质控、分析参数</span>}
      </div><button className="button primary small" disabled={busy || !question.trim()}><Send size={15} />发送</button></div>
    </form>
  </main>
}

function Revision({ run, onClose, onSubmit, busy, error, trial }) {
  const [patch, setPatch] = useState(trial||{})
  const [note, setNote] = useState('')
  const current = run.options?.params || {}
  function submit(event) {
    event.preventDefault()
    const values = Object.fromEntries(Object.entries(patch).filter(([, value]) => value !== '').map(([key, value]) => [key, Number(value)]))
    onSubmit({ action: 'revise', note: note.trim(), patch: values })
  }
  return <Modal title="派生参数修订" onClose={onClose}><form className="dialog-form" onSubmit={submit}>
    {error && <p className="inline-error" role="alert">{error}</p>}
    {trial&&<p className="muted">已填入本次试算值。提交前请核对变化并说明理由。</p>}
    <p className="muted">填写有证据支持的改动。留空的参数沿用当前版本。</p>
    <div className="form-grid">{parameters.map(([key, label, type]) => <label className="field" key={key}><span>{label}</span><input type="number" min={type === 'integer' ? 1 : 0.01} max={key === 'max_mt_pct' ? 100 : undefined} step={type === 'integer' ? 1 : 'any'}
      value={patch[key] ?? ''} placeholder={String(current[key] ?? {min_genes:200,max_genes:2500,max_mt_pct:5,resolution:0.55}[key])} onChange={(event) => setPatch({ ...patch, [key]: event.target.value })} /></label>)}</div>
    <label className="field"><span>修订依据</span><textarea rows={3} value={note} onChange={(event) => setNote(event.target.value)} placeholder="记录观察到的差异和尝试原因。" required /></label>
    <div className="dialog-actions"><button type="button" className="button" onClick={onClose}>取消</button><button className="button primary" disabled={busy || !note.trim() || !Object.values(patch).some((value) => value !== '')}><GitBranch size={15} />建立修订</button></div>
  </form></Modal>
}

function Confirmation({ decision, busy, onClose, onSubmit, error }) {
  const [note, setNote] = useState('')
  const title = decision.type === 'approve' ? '批准当前阶段' : decision.type === 'replay' ? '重放此阶段' : '切换运行版本'
  return <Modal title={title} onClose={onClose}><form className="dialog-form" onSubmit={(event) => {
    event.preventDefault(); onSubmit({ action: decision.type, note: note.trim(), ...(decision.stage ? { stage: decision.stage } : {}), ...(decision.version != null ? { version: decision.version } : {}) })
  }}><p className="muted">{descriptions[decision.type] || descriptions.confirm}</p>
    {error && <p className="inline-error" role="alert">{error}</p>}
    <label className="field"><span>复核备注</span><textarea rows={3} value={note} onChange={(event) => setNote(event.target.value)} placeholder="记录此决定的依据（可选）。" /></label>
    <div className="dialog-actions"><button type="button" className="button" onClick={onClose}>取消</button><button className="button primary" disabled={busy}>确认</button></div></form></Modal>
}

function DeleteAnalysis({ run, busy, onClose, onDelete, error }) {
  return <Modal title="永久删除分析任务" onClose={onClose}><form className="dialog-form" onSubmit={(event) => { event.preventDefault(); onDelete(run) }}>
    <p className="delete-analysis-title"><CircleAlert size={18} /><strong>{run.title || 'RNA 分析任务'}</strong></p>
    <p>此操作会清除该任务的运行记录、版本、注释、日志、图表、导出文件和独占的上传副本，删除后无法恢复。</p>
    <dl className="delete-scope"><div><dt>任务所列附件</dt><dd>{run.files?.length || 0} 项</dd></div><div><dt>可见版本</dt><dd>{run.versions?.length || 0} 个</dd></div></dl>
    <p className="muted">电脑上的源文件、已经另存的导出文件和其他任务仍在使用的上传副本会保留。</p>
    {error && <p className="inline-error" role="alert">{error}</p>}
    <div className="dialog-actions"><button type="button" className="button" onClick={onClose} disabled={busy}>取消</button><button type="submit" className="button delete-confirm" disabled={busy}><Trash2 size={16} />{busy ? '正在清理…' : '永久删除'}</button></div>
  </form></Modal>
}

function App() {
  const [runs, setRuns] = useState([])
  const [selected, setSelected] = useState(readHash)
  const [online, setOnline] = useState(false)
  const [demoAvailable, setDemoAvailable] = useState(true)
  const [error, setError] = useState('')
  const [busy, setBusy] = useState(false)
  const [taskBusy, setTaskBusy] = useState(false)
  const [chatBusy, setChatBusy] = useState({})
  const [messages, setMessages] = useState({})
  const [reviews, setReviews] = useState({})
  const [settings, setSettings] = useState({ api_key: '', base_url: '', model: '' })
  useEffect(()=>{
    const ctl=new AbortController()
    api.localModel(ctl.signal).then(result=>{
      if(!ctl.signal.aborted&&result.saved)setSettings({api_key:'@windows/deepseek',base_url:'https://api.deepseek.com',model:result.model})
      if(!ctl.signal.aborted&&result.unavailable)setError('无法解密本机模型设置，当前使用本地工具。')
    }).catch(()=>{})
    return ()=>ctl.abort()
  },[])
  const [dialog, setDialog] = useState('')
  const [trial,setTrial]=useState(null)
  useEffect(()=>{if(dialog!=='revise')setTrial(null)},[dialog])
  const [annotationFocus, setAnnotationFocus] = useState(null)
  const [compose,setCompose]=useState(null)
  const [toolPlan, setToolPlan] = useState(null)
  const [libraryQuery, setLibraryQuery] = useState({})
  function showLibrary(initial={}) {setLibraryQuery(initial); setDialog('library')}
  const [replacement, setReplacement] = useState(null)
  const [decision, setDecision] = useState(null)
  const [deleteTarget, setDeleteTarget] = useState(null)
  const [deleting, setDeleting] = useState(false)
  const [deleteError, setDeleteError] = useState('')
  const [tab, setTab] = useState('flow')
  const [stage, setStage] = useState(null)
  const [mobilePanel, setMobilePanel] = useState(false)
  const removed = useRef(new Set())
  const chatRequests = useRef(new Map())
  const run = runs.find((item) => String(item.id) === selected)
  const hasLiveRuns = runs.some((item) => ['ready', 'running'].includes(item.status) || item.pause_requested)

  const remember = useCallback((next) => {
    if (!next?.id || removed.current.has(next.id)) return
    setRuns((previous) => {
      if (removed.current.has(next.id)) return previous
      const old = previous.find((item) => item.id === next.id)
      if (old?.updated_at && next.updated_at && next.updated_at < old.updated_at) return previous
      return [next, ...previous.filter((item) => item.id !== next.id)].sort((a, b) => String(b.updated_at || '').localeCompare(String(a.updated_at || '')))
    })
  }, [])

  const sync = useCallback(async (signal) => {
    try {
      const [health, listing] = await Promise.all([api.health(signal), api.runs(signal)])
      if (!signal?.aborted) {
        setOnline(true)
        setDemoAvailable(health.demo_available !== false)
        setRuns((old) => (listing.runs || []).filter((item) => !removed.current.has(item.id)).map((item) => {
          const previous = old.find((entry) => entry.id === item.id)
          return previous && previous.status!=='running' && previous.updated_at >= item.updated_at ? previous : item
        }))
      }
    } catch (exc) { if (!signal?.aborted) { setOnline(false); setError(exc.message) } }
  }, [])

  useEffect(() => {
    const controller = new AbortController()
    sync(controller.signal)
    const hashChanged = () => { setSelected(readHash()); setStage(null) }
    window.addEventListener('hashchange', hashChanged)
    return () => { controller.abort(); window.removeEventListener('hashchange', hashChanged) }
  }, [sync])

  useEffect(() => {
    if (!online || !hasLiveRuns) return undefined
    const controller = new AbortController()
    let timeout
    async function refreshList() {
      await sync(controller.signal)
      if (!controller.signal.aborted) timeout = window.setTimeout(refreshList, 3000)
    }
    timeout = window.setTimeout(refreshList, 3000)
    return () => { controller.abort(); window.clearTimeout(timeout) }
  }, [hasLiveRuns, online, sync])

  useEffect(() => {
    if (!selected || !online) return undefined
    const controller = new AbortController()
    let pending
    async function refreshRun() {
      try {
        const fresh = await api.run(selected, controller.signal)
        if (controller.signal.aborted) return
        remember(fresh)
        if (['ready', 'running'].includes(fresh.status) || fresh.pause_requested) pending = window.setTimeout(refreshRun, 1000)
      } catch (exc) { if (!controller.signal.aborted && !removed.current.has(selected)) setError(exc.message) }
    }
    refreshRun()
    return () => { controller.abort(); window.clearTimeout(pending) }
  }, [selected, online, run?.status, remember])

  function select(id, changeTab = true) {
    const key = id == null ? '' : String(id)
    setSelected(key); setStage(null); setError(''); setMobilePanel(false); setReplacement(null); setDialog('')
    if (changeTab) setTab('flow')
    window.history.replaceState(null, '', key ? `#${encodeURIComponent(key)}` : `${location.pathname}${location.search}`)
  }

  async function create(payload, entries, onProgress) {
    if (!online || busy) return
    setBusy(true); setError('')
    let uploaded
    try {
      uploaded = entries ? await uploadRNA(entries, onProgress) : null
      const next = entries ? await api.create({ ...payload, files: uploaded.files.map((file) => file.id) }) : await api.demo()
      remember(next); select(next.id)
    } catch (exc) {
      const cleaned = await clearUploads(uploaded?.files)
      setError(exc.message + (cleaned ? '' : ' 部分暂存副本未能清理。'))
    } finally { setBusy(false) }
  }

  async function action(payload) {
    if (!run || taskBusy) return
    setTaskBusy(true); setError('')
    try {
      const next = await api.action(run.id, payload)
      remember(next)
      if (next.id !== run.id) select(next.id, false)
      setDecision(null); setDialog(''); setTab(payload.action === 'revise' || payload.action === 'rollback' ? 'versions' : 'flow')
    } catch (exc) { setError(exc.message) } finally { setTaskBusy(false) }
  }

  async function deleteAnalysis(target) {
    if (deleting) return
    setDeleting(true); setDeleteError('')
    try {
      const result = await api.deleteRun(target.id)
      removed.current.add(target.id)
      chatRequests.current.get(target.id)?.abort()
      const exclude = (previous) => Object.fromEntries(Object.entries(previous).filter(([key]) => key !== target.id))
      setMessages(exclude); setReviews(exclude)
      setRuns((previous) => previous.filter((item) => item.id !== target.id))
      if (selected === target.id) select(runs.find((item) => item.id !== target.id)?.id || '')
      if (replacement?.id === target.id) setReplacement(null)
      if (result.cleanup_pending) setError('任务已移除。被其他程序占用的副本将在本地服务下次启动时继续清理。')
      setDeleteTarget(null)
    } catch (exc) { setDeleteError(exc.message) } finally { setDeleting(false) }
  }

  function addMessage(id, item) {
    if (!removed.current.has(id)) setMessages((previous) => removed.current.has(id) ? previous : ({ ...previous, [id]: [...(previous[id] || []), item] }))
  }

  async function chat(question, allowModelPlan = false) {
    if (!run || chatRequests.current.has(run.id)) return
    const id = run.id
    const controller = new AbortController()
    chatRequests.current.set(id, controller)
    const history = (messages[id] || []).filter((item) => ['user', 'assistant'].includes(item.role)).slice(-8).map(({ role, text }) => ({ role, text: text.slice(0, 1500) }))
    addMessage(id, { role: 'user', text: question })
    setChatBusy((previous) => ({ ...previous, [id]: true }))
    try {
      const result = await api.chat(id, { question, history, allow_model_plan: allowModelPlan, ...(allowModelPlan?modelFields(settings):{}) }, controller.signal)
      addMessage(id, { role: 'assistant', text: result.reply, answer: result })
    } catch (exc) {
      if (!controller.signal.aborted) addMessage(id, { role: 'error', text: modelError(exc, settings.api_key.trim()) })
    } finally {
      chatRequests.current.delete(id)
      setChatBusy((previous) => Object.fromEntries(Object.entries(previous).filter(([key]) => key !== id)))
    }
  }

  async function review() {
    if (!run || taskBusy) return
    setTaskBusy(true); setError('')
    try {
      const result = await api.review(run.id, modelFields(settings))
      setReviews((previous) => ({ ...previous, [run.id]: result }))
      setTab('evidence')
    } catch (exc) { setError(modelError(exc, settings.api_key.trim())) } finally { setTaskBusy(false) }
  }

  function showInspector() {
    setTab('evidence'); setMobilePanel(true)
  }

  function handleChatAction(item) {
    if(item.id==='open-library') {showLibrary({query:item.query,local:item.local}); return}
    if (item.id === 'pseudobulk' && canAnnotate(run)) { setToolPlan(item.plan || null); setDialog('pseudobulk'); return }
    if (item.id === 'open-omics') { setDialog('omics'); return }
    if (item.id === 'open-tools' && canAnnotate(run)) { setToolPlan(item.plan || null); setDialog('tools'); return }
    if (item.id === 'open-annotation' && canAnnotate(run)) { setAnnotationFocus(item.cluster ?? null); setDialog('annotation') }
    else if (item.id === 'revise-analysis' && run?.status !== 'running' && !taskBusy) setDialog('revise')
    else { setTab(item.id === 'show-results' ? 'artifacts' : 'evidence'); setMobilePanel(true) }
  }

  function handleChatSource(source) {
    const inferred = source.id?.match(/^(?:run|gate)\.(verify|plan|rna|review|archive)$/)?.[1]
    if (source.stage || inferred) { setStage(source.stage || inferred); setTab('flow') }
    else setTab(source.tab === 'artifacts' ? 'artifacts' : 'evidence')
    setMobilePanel(true)
  }

  function showFailure() {
    setStage(run.stage); setTab('flow'); setMobilePanel(true)
  }

  return <><a className="skip-link" href="#main-content" onClick={(event) => { event.preventDefault(); document.getElementById('main-content')?.focus() }}>跳到任务内容</a><div className={`shell${mobilePanel ? ' inspector-visible' : ''}`}>
    <Sidebar runs={runs} selected={selected} onLibrary={()=>showLibrary()} onOmics={()=>setDialog('omics')} onSelect={select} onNew={() => select('')} onDemo={() => create(null, null)} onDelete={(target) => { setDeleteError(''); setDeleteTarget(target) }} busy={busy} online={online} demoAvailable={demoAvailable} />
    <header className="topbar"><span className="workspace-title"><span className="workspace-indicator" />科研分析工作区</span><div className="topbar-actions">
      <span className={`connection${online ? ' connected' : ''}`}><i />{online ? '本地服务已连接' : '本地服务未连接'}</span>
      <button className="icon-button" aria-label="刷新连接与任务" title="刷新连接与任务" onClick={() => { setError(''); sync() }}><RefreshCw size={17} /></button>
      <button className="button small topbar-button" aria-label="反馈与策略" onClick={() => setDialog('feedback')}><CircleHelp size={16} /><span>反馈与策略</span></button>
      <button className="icon-button settings" aria-label="模型设置" title="模型设置" onClick={() => setDialog('settings')}><Settings2 size={18} /></button>
      <button className="icon-button mobile-toggle" aria-label={mobilePanel ? '关闭运行审阅' : '打开运行审阅'} aria-expanded={mobilePanel} onClick={() => setMobilePanel(!mobilePanel)}><PanelRight size={18} /></button>
    </div></header>
    <div className="workspace">
      {error && <div className="error-banner" role="alert"><CircleAlert size={17} /><span>{error}</span><button className="icon-button" aria-label="关闭错误提示" onClick={() => setError('')}><X size={15} /></button></div>}
      {run ? <Chat key={run.id} run={run} compose={compose} consumed={setCompose} dialog={dialog} messages={messages[run.id] || []} busy={Boolean(chatBusy[run.id])} actionBusy={taskBusy} canUseModel={Boolean(settings.api_key.trim())} onSend={chat} onAction={action} setConfirm={setDecision} onInspector={showInspector} onRevise={values=>{setTrial(values||null);setDialog('revise')}} onChatAction={handleChatAction} onChatSource={handleChatSource}
        onFailure={showFailure} onReplace={() => { select(''); setReplacement(run) }} onAnnotation={() => { setAnnotationFocus(null); setDialog('annotation') }} />
        : selected && online ? <main className="main-content run-missing" id="main-content" tabIndex={-1}><Empty icon={ListTree} title="正在查找运行" detail="可从左侧选择其他任务，或刷新本地服务。" /><button className="button" onClick={() => select('')}><ArrowDown size={15} />返回新建任务</button></main>
          : <NewRun key={replacement?.id || 'new'} replacement={replacement} onCreate={create} onDemo={() => create(null, null)} busy={busy} online={online} demoAvailable={demoAvailable} reportError={setError} />}
      <Inspector run={run} selected={stage} setSelected={setStage} tab={tab} setTab={setTab} onReplay={(id) => setDecision({ type: 'replay', stage: id })}
        onVersion={(id) => setDecision({ type: 'rollback', version: id })} onRevise={() => setDialog('revise')} onReview={review} review={run ? reviews[run.id] : null} busy={taskBusy} />
    </div>
  </div>
    {dialog === 'library' && <MethodLibrary initial={libraryQuery} onClose={()=>setDialog('')}/>}
    {dialog === 'omics' && <Omics onMethods={topic=>showLibrary({topic})} onClose={()=>setDialog('')}/>}
    {dialog === 'settings' && <ModelSettings initial={settings} onClose={() => setDialog('')} onSave={(values) => { setSettings(values); setDialog('') }} />}
    {dialog === 'annotation' && run && <AnnotationWorkspace key={run.id} run={run} initialCluster={annotationFocus} settings={modelFields(settings)} onClose={() => setDialog('')} onSaved={() => api.run(run.id).then(remember).catch(() => {})} />}
    {dialog === 'pseudobulk' && run && <Pseudobulk key={run.id} runId={run.id} initial={toolPlan||{}} onUpdated={()=>{}} onClose={()=>setDialog('')} />}
    {dialog === 'tools' && run && <CellTools key={run.id} onBulk={plan=>handleChatAction({id:'pseudobulk',plan})} run={run} onCompose={text=>{setCompose({runId:run.id,text});setDialog('')}} plan={toolPlan} settings={modelFields(settings)} onClose={() => setDialog('')} />}
    {dialog === 'feedback' && <Feedback run={run} onClose={() => setDialog('')} />}
    {dialog === 'revise' && run && <Revision run={run} trial={trial} busy={taskBusy} error={error} onClose={() => setDialog('')} onSubmit={action} />}
    {decision && <Confirmation decision={decision} busy={taskBusy} error={error} onClose={() => setDecision(null)} onSubmit={action} />}
    {deleteTarget && <DeleteAnalysis run={deleteTarget} busy={deleting} error={deleteError} onDelete={deleteAnalysis} onClose={() => { if (!deleting) setDeleteTarget(null) }} />}
  </>
}

createRoot(document.getElementById('root')).render(<App />)
