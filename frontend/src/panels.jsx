import React, { useEffect, useRef, useState } from 'react'
import {
  Activity, ArrowDownToLine, ArrowUpRight, Check, ChevronDown, CircleAlert, ClipboardCheck,
  ChartNoAxesCombined, FileText, GitBranch, History, Image, Layers3, ListTree, RotateCcw, Search, X,
} from 'lucide-react'
import { api, artifactHref } from './client'
import { date, fileSize, number, readable, stageMessage, stageNames, states } from './view'
import { ArtifactLink, artifactsFor, ClusterTable, executiveMessage, findPlot, Parameters, PlotCard, PlotZoom, QCFilters, RNAStats } from './inspectorResults'
import './inspector.css'

export function Status({ value, compact = false }) {
  if (!value) return null
  const [name, tone] = states[value] || [String(value), 'quiet']
  return <span className={`status status-${tone}${compact ? ' compact' : ''}`}><i />{name}</span>
}

export function Empty({ icon: Icon, title, detail }) {
  return <div className="empty"><span className="empty-icon"><Icon size={21} /></span><strong>{title}</strong>{detail && <p>{detail}</p>}</div>
}

export function Modal({ title, children, onClose, wide = false, className = '' }) {
  const node = useRef(null)
  useEffect(() => { node.current?.showModal() }, [])
  return <dialog ref={node} className={`modal${wide ? ' modal-wide' : ''} ${className}`} aria-label={title} onCancel={(event) => { event.preventDefault(); onClose() }}>
    <div className="modal-heading"><h2>{title}</h2><button className="icon-button" aria-label="关闭" onClick={onClose}><X size={19} /></button></div>
    {children}
  </dialog>
}

function Stages({ run, selected, setSelected, onReplay, onEvidence, onPreview }) {
  const stages = run?.stages || []
  const current = stages.find((stage) => stage.id === selected) || stages.find((stage) => stage.id === run?.stage) || stages[0]
  const done = stages.filter((stage) => stage.status === 'complete').length
  const failed = current?.status === 'failed'
  const primary = failed ? stageMessage(current.result?.detail || current.error, current.id, true) : ''

  return stages.length ? <>
    <div className="panel-heading"><h2>工作流</h2><span className="numeric">{done} / {stages.length} 已完成</span></div>
    <div className="progress-track" role="progressbar" aria-label="已完成阶段" aria-valuenow={done} aria-valuemin={0} aria-valuemax={stages.length}>
      <i style={{ width: `${100 * done / stages.length}%` }} />
    </div>
    <ol className="stage-list">
      {stages.map((stage, index) => <li key={stage.id}>
        <button className={`stage-row${current?.id === stage.id ? ' current' : ''}`} onClick={() => setSelected(stage.id)} aria-pressed={current?.id === stage.id}>
          <span className={`stage-index ${stage.status}`}>{stage.status === 'complete' ? <Check size={13} strokeWidth={2.8} /> : index + 1}</span>
          <span className="stage-title">{stageNames[stage.id] || stage.title || stage.id}</span>
          <Status value={stage.status} compact />
        </button>
      </li>)}
    </ol>
    {current && <section className="stage-detail">
      <div className="panel-heading"><h3>{stageNames[current.id] || current.title || current.id}</h3>
        {['complete', 'failed'].includes(current.status) && run.status !== 'running' && <button className="text-button" onClick={() => onReplay(current.id)}><RotateCcw size={13} />重放</button>}
      </div>
      {primary && <p className="warning-text" role="status">{primary}</p>}
      {current.approval_required && current.status === 'awaiting_approval' && <p className="warning-text">需要确认本阶段结果，再推进后续分析。</p>}
      {current.result ? <EvidenceDetails result={current.result} stage={current.id} hideMessage={Boolean(primary)} /> : !failed && <p className="muted">{current.status === 'running' ? (current.id === 'verify' ? '正在读取输入文件并核对矩阵结构。' : '正在运行本阶段。完成后显示实测结果。') : current.status === 'complete' ? '此阶段未返回额外明细。' : '执行后显示实际结果。'}</p>}
      {failed && current.error && !current.result && <details className="raw"><summary>查看程序记录<ChevronDown size={13} /></summary><pre>{readable(current.error)}</pre></details>}
      {(current.finished_at || current.started_at) && <time>{date(current.finished_at || current.started_at)}</time>}
    </section>}
    {findPlot(run) && <section className="inspect-section inspect-quick-results">
      <div className="panel-heading"><h3>结果预览</h3><button className="text-button" onClick={onEvidence}>查看质量证据<ArrowUpRight size={13} /></button></div>
      <PlotCard run={run} onPreview={onPreview} />
    </section>}
    <Trace key={current?.id} events={run.events || []} current={current} primary={primary} onStage={setSelected} />
  </> : <Empty icon={ListTree} title="等待运行记录" detail="从对话创建任务，或运行公开示例。每一步的状态和证据都会显示在这里。" />
}

function Trace({ events, current, primary, onStage }) {
  const [mode, setMode] = useState('all')
  const [expanded, setExpanded] = useState(false)
  const items = [...events].reverse().filter((event) => mode === 'all' || (mode === 'stage' ? event.stage === current?.id : ['failed', 'interrupted'].includes(event.action) || event.status === 'failed'))
  return <section className="inspect-trace">
    <div className="panel-heading trace-heading"><h3><Activity size={15} /> 执行轨迹</h3><span className="numeric">{items.length} 条</span></div>
    <div className="inspect-switch" aria-label="运行记录筛选">
      {[['all', '全部'], ['stage', '本阶段'], ['errors', '故障']].map(([id, label]) => <button key={id} type="button" aria-pressed={mode === id} onClick={() => { setMode(id); setExpanded(false) }}>{label}</button>)}
    </div>
    {items.length ? <ol className="event-list">
      {items.slice(0, expanded ? items.length : 5).map((event, index) => {
        const isFailure = event.action === 'failed' || event.status === 'failed'
        const detail = executiveMessage(readable(event.detail), event.stage, isFailure)
        const alreadyShown = isFailure && event.stage === current?.id && detail === primary
        return <li key={event.id || `${event.created_at}-${index}`}>
          <span className={`event-pin${isFailure ? ' error' : ''}`} />
          <div><button className="inspect-trace-link" onClick={() => onStage(event.stage)} disabled={!stageNames[event.stage]}>{stageNames[event.stage] || event.stage || '任务'}</button>
            <span className={`inspect-trace-action${isFailure ? ' warning-text' : ''}`}>{actionNames[event.action] || event.action}</span><time>{date(event.created_at)}</time>
            {detail && !alreadyShown && <p>{detail}</p>}</div>
        </li>
      })}
    </ol> : <p className="muted">{mode === 'errors' ? '没有失败或中断记录。' : '该筛选范围内没有执行记录。'}</p>}
    {items.length > 5 && <button className="text-button inspect-trace-toggle" aria-expanded={expanded} onClick={() => setExpanded(!expanded)}>{expanded ? '收起较早记录' : `查看全部 ${items.length} 条记录`}<ChevronDown size={13} /></button>}
  </section>
}

function InputDimensions({ result }) {
  const observed = { ...result, ...(result.observed || {}) }
  const features = observed.n_features_total ?? observed.n_features
  const storage = observed.n_stored_values_total ?? observed.n_stored_values ?? observed.n_entries
  const projected = observed.rna_projection === 'gene_expression_only' || observed.n_features_total > observed.n_features
  const counts = [['输入细胞', observed.n_cells], ['输入特征', features], ['输入存储值', storage],
    ...(projected ? [['RNA 特征', observed.n_features], ['RNA 存储值', observed.n_stored_values]] : [])]
    .filter(([, value]) => Number.isFinite(value))
  const limits = result.limits || {}
  const maxima = [['细胞', limits.n_cells], ['原始特征', limits.n_features_total], ['原始存储值', limits.n_stored_values_total],
    ['RNA 特征', limits.n_features], ['RNA 存储值', limits.n_stored_values]]
    .filter(([, value]) => Number.isFinite(value))
  const featureTypes = observed.feature_type_counts || observed.feature_types
  const peaks = featureTypes?.Peaks ?? observed.n_peaks_excluded ?? observed.n_ignored_peaks
  if (!counts.length && !maxima.length) return null
  return <div className="input-dimensions">
    {counts.length > 0 && <dl>{counts.map(([label, value]) => <div key={label}><dt>{label}</dt><dd>{number(value)}</dd></div>)}</dl>}
    {projected && <p className="muted">本次核验提取 Gene Expression 特征{Number.isFinite(peaks) ? `，并记录原始数据中的 ${number(peaks)} 个 ATAC 峰` : ''}。</p>}
    {maxima.length > 0 && <p className="muted">本机核验上限 · {maxima.map(([label, value]) => `${label} ${number(value)}`).join(' · ')}</p>}
  </div>
}

function EvidenceDetails({ result, stage, hideMessage = false, hideStats = false }) {
  if (typeof result === 'string') return hideMessage ? null : <p className="result-text">{executiveMessage(result, stage)}</p>
  const message = result?.summary || result?.detail || result?.message || result?.reply
  const warnings = Array.isArray(result.warnings)
    ? [...new Set(result.warnings.filter((line) => typeof line === 'string' && !/^检测到 RNA 和 ATAC Peaks/u.test(line)).map((line) => executiveMessage(line, stage)))]
    : []
  const limitations = Array.isArray(result.limitations) ? result.limitations : []
  const checks = Array.isArray(result.checks) ? result.checks : []
  const versions = Object.entries(result.runtime?.versions || {})
  return <>
    {!hideMessage && typeof message === 'string' && <p className={`result-text${result.status === 'BLOCK' ? ' warning-text' : ''}`}>{executiveMessage(message, stage, result.status === 'BLOCK')}</p>}
    {stage === 'verify' && <InputDimensions result={result} />}
    {stage === 'plan' && <Parameters params={{ ...result.qc, ...result.fixed }} origins={result.parameter_origin} />}
    {!hideStats && (stage === 'rna' || stage === 'review') && <RNAStats values={result.qc_review || result.metrics || result} />}
    {checks.length > 0 && <ul className="inspect-checks">{checks.map((check, index) => <li key={`${check.stage}-${index}`}>
      <div><strong>{stageNames[check.stage] || check.stage || '检查项'}</strong><Status value={check.status} compact /></div>
      {check.detail && <p>{executiveMessage(check.detail, stage)}</p>}
    </li>)}</ul>}
    {warnings.length > 0 && <ul className="input-warnings">{warnings.map((warning) => <li key={warning}>{warning}</li>)}</ul>}
    {(limitations.length > 0 || versions.length > 0) && <details className="inspect-expand"><summary><span>解释范围与运行环境</span><ChevronDown size={14} /></summary><div className="inspect-expand-body">
      {limitations.length > 0 && <ul className="input-warnings">{limitations.map((line) => <li key={line}>{executiveMessage(line, stage)}</li>)}</ul>}
      {versions.length > 0 && <dl className="inspect-kv">{versions.map(([name, version]) => <div key={name}><dt>{name}</dt><dd>{version}</dd></div>)}</dl>}
    </div></details>}
    <details className="raw"><summary>原始执行回执<ChevronDown size={13} /></summary><pre>{readable(result)}</pre></details>
  </>
}

function Evidence({ run, onReview, review, busy, onPreview }) {
  const findings = (run?.stages || []).filter((stage) => stage.result)
  const reviewResult = findings.find((stage) => stage.id === 'review')?.result
  const rnaResult = findings.find((stage) => stage.id === 'rna')?.result
  const metrics = reviewResult || rnaResult?.qc_review || rnaResult?.metrics
  const report = artifactsFor(run).find((file) => file.name === 'report.html' && file.stage === 'rna' && file.valid !== false)
  return <>
    <div className="panel-heading"><h2>证据与质量</h2>{run && <button className="text-button" disabled={busy || !findings.length} onClick={onReview}><ClipboardCheck size={14} />汇总审阅</button>}</div>
    {(metrics || findPlot(run)) && <section className="inspect-section" aria-label="RNA 结果概览">
      <div className="panel-heading"><h3><ChartNoAxesCombined size={15} /> RNA 结果</h3><ArtifactLink run={run} file={report}>RNA 报告</ArtifactLink></div>
      <RNAStats values={metrics} />
      <PlotCard run={run} onPreview={onPreview} />
      <ClusterTable run={run} />
    </section>}
    {review && <section className="evidence-item"><h3>审阅回复</h3><EvidenceDetails result={review} /></section>}
    {reviewResult && <section className="evidence-item"><div className="panel-heading"><h3>质控检查项</h3><Status value={reviewResult.status} compact /></div><QCFilters run={run} /><EvidenceDetails result={reviewResult} stage="review" hideStats /></section>}
    {findings.some((stage) => stage.id !== 'review') && <div className="inspect-stage-evidence">
      <h3>各阶段依据</h3>
      {findings.filter((stage) => stage.id !== 'review').map((stage) => <details className="inspect-expand" key={stage.id}>
        <summary><span>{stageNames[stage.id] || stage.title}</span><Status value={stage.result?.status || stage.status} compact /><ChevronDown size={14} /></summary>
        <div className="inspect-expand-body"><EvidenceDetails result={stage.result} stage={stage.id} hideStats /></div>
      </details>)}
    </div>}
    {!findings.length && <Empty icon={ClipboardCheck} title="尚无计算证据" detail="输入核查和分析实际执行后，质控计数、判断依据及待复核项会在这里出现。" />}
  </>
}

const artifactGroups = {
  image: '图像', report: '报告', data: '数据', receipt: '记录',
}

function artifactGroup(file) {
  const extension = file.name?.split('.').at(-1)?.toLowerCase()
  if (['png', 'jpg', 'jpeg', 'webp'].includes(extension)) return 'image'
  if (extension === 'html' || extension === 'pdf') return 'report'
  if (['csv', 'tsv', 'h5ad'].includes(extension)) return 'data'
  return 'receipt'
}

function Artifacts({ run, onPreview }) {
  const all = artifactsFor(run)
  const [search, setSearch] = useState('')
  const [group, setGroup] = useState('all')
  const term = search.trim().toLocaleLowerCase()
  const visible = all.filter((item) => (group === 'all' || artifactGroup(item) === group)
    && (!term || `${item.name || ''} ${item.label || ''}`.toLocaleLowerCase().includes(term)))
  return <>
    <div className="panel-heading"><h2>分析产物</h2>{all.length > 0 && <span className="numeric">{visible.length} / {all.length} 项</span>}</div>
    {all.length ? <>
      <div className="inspect-artifact-tools"><label><Search size={15} /><input aria-label="查找分析产物" placeholder="查找图、报告或文件" value={search} onChange={(event) => setSearch(event.target.value)} /></label></div>
      <div className="inspect-switch" aria-label="产物类型筛选">
        {[['all', '全部'], ...Object.entries(artifactGroups)].map(([id, label]) => <button key={id} type="button" aria-pressed={group === id} onClick={() => setGroup(id)}>{label}</button>)}
      </div>
      <ul className="artifact-list">{visible.map((item) => {
      const href = item.valid === false ? null : artifactHref(run.id, item)
      const type = artifactGroup(item)
      const Icon = type === 'image' ? Image : FileText
      const contents = <><span className="file-icon"><Icon size={17} /></span><span className="artifact-text"><strong>{item.label || item.name}</strong><small>{[stageNames[item.stage], fileSize(item.size)].filter(Boolean).join(' · ')}</small></span>{href ? (type === 'image' || type === 'report' ? <ArrowUpRight size={17} /> : <ArrowDownToLine size={17} />) : <CircleAlert size={17} />}</>
      return <li key={item.id || item.path || item.name}>{!href ? <div className="artifact-unavailable">{contents}</div> : type === 'image'
        ? <button className="inspect-artifact-preview" onClick={() => onPreview(item)}>{contents}</button> : <a href={href} target="_blank" rel="noreferrer">{contents}</a>}</li>
      })}</ul>
      {!visible.length && <p className="muted">没有符合当前筛选的产物。</p>}
    </> : <Empty icon={FileText} title="还未归档产物" detail="流程生成的审计记录、分析报告和结果文件会显示在这里。" />}
  </>
}

const actionNames = {
  advance: '推进', approve: '批准', pause: '暂停', pause_requested: '申请暂停', resume: '恢复',
  revise: '派生修订', rollback: '切换版本', replay: '重放', create: '创建', created: '创建', start: '开始执行',
  completed: '阶段完成', failed: '执行失败', awaiting_approval: '提交复核', advisory: '证据审阅',
  interrupted: '进程中断', annotation_saved: '精细注释归档',
}

function Versions({ run, onVersion, onRevise }) {
  const versions = run?.versions || []
  return <>
    <div className="panel-heading"><h2>版本与修订</h2>{run && <button className="text-button" disabled={run.status === 'running'} onClick={onRevise}><GitBranch size={15} />提交修订</button>}</div>
    {versions.length ? <ol className="version-list">{[...versions].reverse().map((version, index) => {
      const id = version.id ?? version.version
      const current = String(run.version ?? run.active_version ?? versions.at(-1)?.id ?? '') === String(id)
      return <li key={id ?? index}>
        <span className="file-icon"><History size={16} /></span>
        <div><strong>{actionNames[version.action] || version.action || '版本'} <code>{typeof id === 'string' ? id.slice(0, 10) : id}</code></strong>
          <small>{[stageNames[version.stage], date(version.created_at)].filter(Boolean).join(' · ')}</small>
          {version.note && <p>{readable(version.note)}</p>}
          {current ? <span className="inline-note">当前版本</span> : <button className="text-button" disabled={id == null || run.status === 'running'} onClick={() => onVersion(id)}>切换到此版<ArrowUpRight size={13} /></button>}</div>
      </li>
    })}</ol> : <Empty icon={History} title="暂无版本" detail="运行推进和参数修订后可以检查对应状态。" />}
  </>
}

const tabs = [['flow', '运行', ListTree], ['evidence', '证据', ClipboardCheck], ['artifacts', '产物', Layers3], ['versions', '版本', History]]

export function Inspector({ run, selected, setSelected, tab, setTab, onReplay, onVersion, onRevise, onReview, review, busy }) {
  const [preview, setPreview] = useState(null)
  const body = useRef(null)
  useEffect(() => { body.current?.scrollTo(0, 0) }, [run?.id, tab])
  const onPreview = (file) => setPreview({ file, runId: run.id })
  return <aside className="inspector" aria-label="运行审阅">
    <div className="inspector-tabs" aria-label="审阅视图">{tabs.map(([key, label, Icon]) => <button key={key} className={tab === key ? 'selected' : ''} aria-pressed={tab === key} onClick={() => setTab(key)}><Icon size={15} />{label}</button>)}</div>
    <div className="inspector-body" ref={body}>
      {tab === 'flow' && <Stages key={run?.id} run={run} selected={selected} setSelected={setSelected} onReplay={onReplay} onPreview={onPreview} onEvidence={() => setTab('evidence')} />}
      {tab === 'evidence' && <Evidence key={run?.id} run={run} onReview={onReview} review={review} busy={busy} onPreview={onPreview} />}
      {tab === 'artifacts' && <Artifacts key={run?.id} run={run} onPreview={onPreview} />}
      {tab === 'versions' && <Versions run={run} onVersion={onVersion} onRevise={onRevise} />}
    </div>
    {preview && preview.runId === run?.id && <Modal title={preview.file.label || preview.file.name} wide className="inspect-plot-modal" onClose={() => setPreview(null)}><PlotZoom file={preview.file} runId={preview.runId} /></Modal>}
  </aside>
}

export function Feedback({ run, onClose }) {
  const [data, setData] = useState(null)
  const [text, setText] = useState('')
  const [category, setCategory] = useState('')
  const [error, setError] = useState('')
  const [busy, setBusy] = useState(false)
  const [confirmation, setConfirmation] = useState(null)
  useEffect(() => {
    const controller = new AbortController()
    api.feedback(controller.signal).then(setData, (exc) => { if (!controller.signal.aborted) setError(exc.message) })
    return () => controller.abort()
  }, [])

  async function mutate(operation) {
    setBusy(true); setError('')
    try { setData(await operation()); return true } catch (exc) { setError(exc.message); return false } finally { setBusy(false) }
  }

  async function submit(event) {
    event.preventDefault()
    const message = text.trim()
    if (message && await mutate(() => api.sendFeedback({ text: message, ...(run?.id ? { run_id: run.id } : {}), ...(category ? { category } : {}) }))) setText('')
  }

  const policy = data?.policy || {}
  const items = data?.items || []
  const versions = Array.isArray(policy.versions) ? policy.versions : []
  const active = policy.active_version ?? policy.current_version ?? policy.version

  return <Modal title="反馈与策略" wide onClose={onClose}>
    <div className="feedback-content">
      {error && <p className="inline-error" role="alert">{error}</p>}
      <form className="feedback-form" onSubmit={submit}>
        <label htmlFor="feedback-text">记录使用反馈{run?.title ? ` · ${run.title}` : ''}</label>
        <textarea id="feedback-text" placeholder="描述问题的现象、期望和对应阶段。" rows={3} maxLength={3000} value={text} onChange={(event) => setText(event.target.value)} />
        <div className="feedback-form-actions"><select aria-label="反馈分类" value={category} onChange={(event) => setCategory(event.target.value)}>
          <option value="">自动分类</option>{Object.entries(data?.categories || {}).map(([id, label]) => <option value={id} key={id}>{label}</option>)}
        </select><button className="button primary" disabled={busy || !text.trim()}>提交反馈</button></div>
      </form>
      <div className="policy-heading"><h3>待审策略建议</h3>{active != null && <span className="inline-note">策略版本 {active}</span>}</div>
      {!data && !error ? <p className="muted">正在读取反馈记录…</p> : null}
      {!items.length && data && <p className="muted">还没有反馈记录。</p>}
      {items.map((item) => {
        const pending = !['approved', 'applied', 'dismissed', 'rejected'].includes(item.status) && !item.approved
        const proposal = item.proposal || item.policy_proposal || item.suggestion
        const reviewable = pending && item.id != null && Boolean(proposal || item.status === 'proposed' || item.status === 'pending')
        return <section className="feedback-item" key={item.id}>
          <div className="panel-heading"><strong>{item.category_label || item.category || item.classification || '待分类'}</strong><time>{date(item.created_at)}</time></div>
          {item.text && <p>{item.text}</p>}
          {proposal && <EvidenceDetails result={proposal} />}
          {reviewable && <button className="button small" disabled={busy} onClick={() => setConfirmation({ type: 'approve', id: item.id })}><Check size={15} />批准策略建议</button>}
          {!pending && <span className="inline-note">{item.status === 'rejected' ? '已拒绝' : '已审阅'}</span>}
        </section>
      })}
      {Object.keys(policy.rules || {}).length > 0 && <section className="feedback-item"><h3>当前规则</h3>{Object.entries(policy.rules).map(([key, description]) => <p key={key}>{data?.categories?.[key] || key} · {description}</p>)}</section>}
      {versions.length > 0 && <section className="feedback-item"><h3>策略版本</h3>{versions.map((version) => {
        const id = typeof version === 'object' ? version.version ?? version.id : version
        return <div className="policy-version" key={id}><span>版本 {id}</span>{String(id) === String(active) ? <span className="inline-note">生效中</span>
          : <button className="text-button" disabled={busy} onClick={() => setConfirmation({ type: 'rollback', id })}>回退到此版本</button>}</div>
      })}</section>}
      {confirmation && <section className="confirm-inline"><h3>{confirmation.type === 'approve' ? '批准这项策略建议' : `回退到策略版本 ${confirmation.id}`}</h3>
        <p>确认后，策略变更会写入审计记录。</p>
        <button className="button primary" disabled={busy} onClick={async () => {
          if (await mutate(() => confirmation.type === 'approve' ? api.approvePolicy(confirmation.id, '人工确认') : api.rollbackPolicy(confirmation.id))) setConfirmation(null)
        }}>确认</button> <button className="button" onClick={() => setConfirmation(null)}>取消</button>
      </section>}
    </div>
  </Modal>
}
