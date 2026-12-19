import React, { useEffect, useRef, useState } from 'react'
import { ArrowDownToLine, Check, ChevronDown, ClipboardCheck, Database, FileSearch, Layers3, Sparkles } from 'lucide-react'
import { EvidenceGroup, ReviewQueue, ReviewTrace, reviewLabel } from './reviewQueue'
import { api, artifactHref } from './client'
import { modelError } from './modelSettings'
import { Modal } from './panels'
import { date, number } from './view'

const defaultContext = { tissue: '', disease: '', accession: '', samples: '', min_support: 2, min_delta: 10, use_panel: true }
const blankRow = () => ({ cell_type: '', cell_subtype: '', evidence_ids: [], reference_ids: [], review_note: '', reviewed: false })
const percent = (value) => Number.isFinite(value) ? `${(100 * value).toFixed(1)}%` : '—'

export function canAnnotate(run) {
  const rna = run?.stages?.find((item) => item.id === 'rna')
  const names = new Set(rna?.artifacts?.filter(({ valid }) => valid !== false).map(({ name }) => name))
  return rna?.status === 'complete' && rna.result?.actual_analysis === true
    && ['annotated.h5ad', 'audit.json', 'cells.tsv', 'ranked_markers.tsv'].every((name) => names.has(name))
}

function contextForm(context = {}) {
  return { ...defaultContext, ...context, samples: Array.isArray(context.samples) ? context.samples.join(', ') : '' }
}

function EvidenceChoice({ id, selected, onToggle, children }) {
  if (!id) return null
  return <label className="annotation-choice">
    <input type="checkbox" value={id} checked={selected.includes(id)} onChange={() => onToggle(id)} />
    <span>{children}</span><code>{id}</code>
  </label>
}

function MarkerChoices({ markers, selected, onToggle }) {
  return markers.map((marker) => <EvidenceChoice key={marker.id} id={marker.id} selected={selected} onToggle={onToggle}>
    <strong>{marker.gene}</strong>{marker.cell_type && <small>{marker.cell_type}</small>}
    <small>{marker.gene_available === false ? '表达矩阵未包含此基因' : `检出率 簇内 ${percent(marker.fraction_in)} · 簇外 ${percent(marker.fraction_out)}`}</small>
  </EvidenceChoice>)
}

function CandidateOptions({ review, offer }) {
  if (!review) return null
  return <div className="compare-evidence">
    {[['当前筛选', review.suggestions], ['同组织面板', review.panel_suggestions]].map(([label, options]) =>
      <details key={label} className="annotation-details" open>
        <summary>{label} · {options?.length || 0} 项</summary>
        {options?.map((option) => <button key={option.cell_subtype || option.cell_type} type="button" className="pick-option"
          onClick={() => offer(option)} title="带入候选标签与对应证据">
          <strong>{option.cell_subtype || option.cell_type}</strong><small>{option.genes.join(' · ')}</small>
        </button>)}
        {!options?.length && <p className="muted">本轮无匹配证据</p>}
      </details>)}
  </div>
}

function ClusterEvidence({ cluster, row, toggle, offer, updateRow }) {
  const local = cluster.local_review || {}
  const references = local.records || []
  const modelDraft = cluster.model_draft?.draft
  return <div className="annotation-evidence-list">
    <p className="muted">簇 {cluster.cluster} · {number(cluster.n_cells)} 个细胞 · 粗标签 {cluster.current_cell_type || 'Unknown'}{cluster.current_cell_subtype && ` / ${cluster.current_cell_subtype}`}</p>
    <small className="muted">在同一组内拖动或按 Shift 连选。点击上方候选会自动带入对应证据。</small>
    <EvidenceChoice id={cluster.summary_id} selected={row.evidence_ids} onToggle={(id) => toggle('evidence_ids', id)}>粗聚类和簇大小</EvidenceChoice>
    {[['实测排序 marker', cluster.markers], ['谱系对照', cluster.contrasts]].map(([title, items]) => items?.length > 0 &&
      <EvidenceGroup key={title} title={title} ids={items.filter((m) => m.gene_available !== false).map((m) => m.id)}
        selected={row.evidence_ids} onChange={(ids) => updateRow({ evidence_ids: ids })} expanded={items === cluster.markers}>
        <MarkerChoices markers={items} selected={row.evidence_ids} onToggle={(id) => toggle('evidence_ids', id)} />
      </EvidenceGroup>)}
    {!!cluster.composition?.length && <details className="annotation-details">
      <summary>样本或供者组成（{cluster.composition.length}）</summary>
      {cluster.composition.map((item) => <EvidenceChoice key={item.id} id={item.id} selected={row.evidence_ids} onToggle={(id) => toggle('evidence_ids', id)}>
        {item.value} · {number(item.n_cells)} 个细胞 · {percent(item.fraction)}
      </EvidenceChoice>)}
    </details>}
    {!!references.length && <EvidenceGroup title="公开参考记录" ids={references.map((r) => r.evidence_id)}
      selected={row.reference_ids} onChange={(ids) => updateRow({ reference_ids: ids })}>
      {references.map((ref) => <EvidenceChoice key={ref.evidence_id} id={ref.evidence_id} selected={row.reference_ids} onToggle={(id) => toggle('reference_ids', id)}>
        <strong>{ref.gene} · {ref.cell_name || ref.cell_name_class}</strong>
        {[ref.scope === 'tissue' && '同组织面板', ref.tissue_type || ref.tissue, ref.disease, ref.pmid && `PMID ${ref.pmid}`].filter(Boolean).join(' · ')}
      </EvidenceChoice>)}
    </EvidenceGroup>}
    {modelDraft && <section className="annotation-candidate">
      <div><strong>模型草案 · {modelDraft.cell_subtype || modelDraft.cell_type}</strong><p>{modelDraft.reason}</p></div>
      <button className="text-button" type="button" onClick={() => offer(modelDraft)}>填入草案标签</button>
    </section>}
    {cluster.model_draft?.status === 'BLOCK' && <p className="warning-text">{cluster.model_draft.detail}</p>}
  </div>
}

export function AnnotationWorkspace({ run, initialCluster, settings, onClose, onSaved }) {
  const [projection, setProjection] = useState(null)
  const [context, setContext] = useState(defaultContext)
  const [contextOpen, setContextOpen] = useState(null)
  const [queue, setQueue] = useState(initialCluster == null)
  const [pending, setPending] = useState(false)
  const stopBatch = useRef(false)
  const [selected, setSelected] = useState(initialCluster == null ? '' : String(initialCluster))
  const [edits, setEdits] = useState({})
  const [busy, setBusy] = useState('正在检查本轮粗分析…')
  const [error, setError] = useState('')
  const [notice, setNotice] = useState('')
  const [note, setNote] = useState('')
  const active = useRef(null)
  const clusters = projection?.clusters || []
  const cluster = clusters.find((item) => item.cluster === selected) || clusters[0]
  const row = cluster ? edits[cluster.cluster] || blankRow() : blankRow()
  const focus = cluster?.preliminary?.trace?.focus
  const suggestedMajor = focus && [...(cluster.local_review?.panel_suggestions || []), ...(cluster.local_review?.suggestions || [])]
    .find(c => c.cell_type === focus && !c.cell_subtype)
  const approved = clusters.filter(({ cluster: key }) => edits[key]?.reviewed)
  const supported = clusters.filter((item) => item.preliminary?.status === 'candidate')
  const applied = contextForm(projection?.context)
  const dirty = Object.keys(defaultContext).some((k) => context[k] !== applied[k])
  const locked = Boolean(busy || dirty)
  const canSave = Boolean(!dirty && projection?.evidence_sha256 && clusters.length && approved.length === clusters.length)

  useEffect(() => {
    const controller = new AbortController()
    active.current = controller
    api.annotation(run.id, controller.signal).then((result) => {
      if (!controller.signal.aborted) {
        setProjection(result)
        setContext(contextForm(result.context))
        if (result.progress) {
          setEdits(Object.fromEntries(result.progress.rows.map(({ cluster, ...fields }) => [cluster, fields])))
          setNote(result.progress.note || '')
        }
      }
    }).catch((error) => {
      if (!controller.signal.aborted) setError(error.message)
    }).finally(() => {
      if (!controller.signal.aborted) { active.current = null; setBusy('') }
    })
    return () => active.current?.abort()
  }, [run.id])

  function updateRow(values) {
    if (!cluster) return
    setEdits((previous) => ({ ...previous, [cluster.cluster]: {
      ...(previous[cluster.cluster] || blankRow()), reviewed: false, ...values,
    } }))
  }

  function toggle(field, id) {
    updateRow({ [field]: row[field].includes(id) ? row[field].filter((entry) => entry !== id) : [...row[field], id] })
  }

  function draftFields(candidate) {
    return { cell_type: candidate.cell_type || 'Unknown', cell_subtype: candidate.cell_subtype || '',
      evidence_ids: candidate.local_ids || [], reference_ids: candidate.reference_ids || [],
      review_note: candidate.reason || '', reviewed: false }
  }

  function fillCandidates(items = supported) {
    setEdits((previous) => {
      const next = { ...previous }
      for (const item of items) {
        if (!next[item.cluster]) next[item.cluster] = draftFields(item.preliminary)
      }
      return next
    })
  }

  function confirmRows(items) {
    setEdits((old) => {
      const next = { ...old }
      for (const item of items) next[item.cluster] = { ...next[item.cluster], reviewed: true }
      return next
    })
    setNotice('已核对 ' + items.length + ' 个簇，请保存进度或完成后归档。')
  }

  async function perform(label, operation, success) {
    if (active.current) return
    const controller = new AbortController()
    active.current = controller
    setError(''); setNotice(''); setBusy(label)
    try {
      const result = await operation(controller.signal)
      if (!controller.signal.aborted) {
        setProjection(result)
        success?.(result)
      }
    } catch (error) {
      if (!controller.signal.aborted) setError(modelError(error, settings.api_key))
    } finally {
      if (!controller.signal.aborted) { active.current = null; setBusy('') }
    }
  }

  function prepare(event, localOnly = false) {
    event.preventDefault()
    const sampleList = [...new Set(context.samples.toUpperCase().split(/[\s,，;；]+/u).filter(Boolean))]
    const request = { tissue: context.tissue.trim(), disease: context.disease.trim(), accession: localOnly ? '' : context.accession.trim().toUpperCase(),
      samples: localOnly ? [] : sampleList, min_support: Number(context.min_support), min_delta: Number(context.min_delta), use_panel: context.use_panel }
    perform('正在读取簇级证据…', (signal) => api.prepareAnnotation(run.id, request, signal), (result) => {
      setContext(contextForm(result.context))
      setContextOpen(!result.context?.tissue)
      const matched = result.context.samples?.join('、')
      const message = matched ? '已匹配 ' + matched + '。' : ''
      setNotice(message + (result.context.tissue ? '已按本次设置更新全部簇。' : '已读取表达数据，请选择参考组织。'))
      if (projection.evidence_sha256 !== result.evidence_sha256 && result.progress) {
        setEdits(Object.fromEntries(result.progress.rows.map(({ cluster, ...fields }) => [cluster, fields])))
        setNote(result.progress.note || '')
        setNotice(message + '已恢复这组参数对应的复核进度。')
      } else if (projection.evidence_sha256 !== result.evidence_sha256 && Object.keys(edits).length) {
        const retained = {}
        for (const item of result.clusters) {
          const old = edits[item.cluster]
          if (!old) continue
          const previous = clusters.find((c) => c.cluster === item.cluster)
          const original = previous?.preliminary
          if (original && old.cell_type === original.cell_type && !old.cell_subtype && old.review_note === original.reason) continue
          retained[item.cluster] = { ...old, evidence_ids: [], reference_ids: [], reviewed: false }
        }
        setEdits(retained)
        setNotice(message + '证据已更新。保留人工标签供对照，请重新选择证据并确认。')
      }
    })
  }

  async function suggest(ids = [cluster.cluster]) {
    if (!settings.api_key || !projection?.context?.tissue || locked || !ids.length) return
    stopBatch.current = false
    setPending(true)
    let completed = 0
    let blocked = 0
    await perform('准备 AI 复核…', async (signal) => {
      let result = projection
      for (let i = 0; i < ids.length; i += 3) {
        if (stopBatch.current || signal.aborted) break
        const batch = ids.slice(i, i + 3)
        setBusy('AI 复核中 · 已处理 ' + completed + ' / ' + ids.length + ' 簇')
        result = await api.suggestAnnotations(run.id, {
          evidence_sha256: projection.evidence_sha256, clusters: batch, ...settings,
        }, signal)
        if (signal.aborted) break
        setProjection(result)
        blocked += result.clusters.filter((c) => batch.includes(c.cluster) && c.model_draft?.status === 'BLOCK').length
        completed += batch.length
      }
      return result
    }, () => setNotice('已处理 ' + completed + ' / ' + ids.length + ' 簇，生成 ' + (completed - blocked) + ' 份 AI 草案。' +
      (blocked ? blocked + ' 个簇缺少证据或请求未通过，请逐簇查看。' : '')))
    setPending(false)
  }

  function save() {
    if (!canSave) return
    perform('正在另存人工确认的精细注释…', () => api.saveAnnotations(run.id, {
      evidence_sha256: projection.evidence_sha256, rows: clusters.map(({ cluster: key }) => ({
        cluster: key, ...edits[key], cell_type: edits[key].cell_type.trim(), cell_subtype: edits[key].cell_subtype.trim(), review_note: edits[key].review_note.trim(),
      })), note: note.trim(),
    }), () => {
      setEdits({}); setNote(''); setNotice('精细注释已归档。可在下方打开本次报告。')
      onSaved?.()
    })
  }

  const suggestedContext = projection?.geo_suggestions?.recommended
  const geo = projection?.geo
  const archives = projection?.archives || []
  const confirmEnabled = row.cell_type.trim() && row.evidence_ids.length > 0
  const showContext = contextOpen ?? !projection?.context?.tissue
  return <Modal title="精细注释" wide className="annotation-modal" onClose={() => { if (!busy.startsWith('正在另存')) onClose() }}>
    <div className="dialog-form annotation-workspace">
      {busy && <p className="model-check-good" role="status">{busy}</p>}
      {error && <p className="inline-error" role="alert">{error}</p>}
      {notice && <p className="model-check-good" role="status">{notice}</p>}
      {projection && !projection.available && <p className="muted">{projection.detail}</p>}
      {projection?.available && <>
        <header className="annotation-overview"><div><span className="lab-eyebrow"><Layers3 size={14} />注释复核台</span><h3>{run.title}</h3>
          <p>{clusters.length ? `已读取 ${number(clusters.length)} 个簇的表达证据` : '选择组织背景，读取本轮聚类的实测 marker'}</p></div>
          {clusters.length > 0 && <div className="review-progress"><strong>{approved.length}<small> / {clusters.length}</small></strong><span>已确认的簇</span><progress max={clusters.length} value={approved.length} /></div>}
        </header>
        {projection.intake && <details className="assistant-trace"><summary>研究问题触发的本机操作</summary><p className="intake-note">{projection.intake.detail}</p></details>}
        <form className="annotation-context" onSubmit={prepare}>
          <button type="button" className="library-heading" aria-expanded={showContext} onClick={() => setContextOpen(!showContext)}><Database size={17} /><strong>参考知识库</strong><span>{dirty ? '设置未应用' : projection.context?.tissue || (projection.reference_available ? '待选择组织' : '待配置')}{!dirty && projection.context?.disease && ' · ' + projection.context.disease}</span><ChevronDown size={16} /></button>
          {projection.reference && <div className="reference-credit">CellMarker 3.0 Human · {number(projection.indexed_records)} 条索引记录 · {projection.reference.version}
            {projection.reference.record_url && <a href={projection.reference.record_url} target="_blank" rel="noreferrer">数据来源 ↗</a>}</div>}
          {applied.tissue && <div className="applied-filter">
            <span>已应用 · {applied.tissue} {applied.disease} {applied.samples}</span>
            {projection.tool_version === '2' ? <span>至少 {applied.min_support} 个基因 · 检出率差 ≥ {applied.min_delta} 个百分点 · {applied.use_panel ? '同组织面板已启用' : '仅当前筛选'}</span>
              : <span>旧版证据 · 展开并重算以使用新阈值</span>}
          </div>}
          {showContext && <><fieldset className="form-grid" disabled={Boolean(busy)}>
            <label className="field"><span>参考组织</span><input value={context.tissue} disabled={!projection.reference_available} list="annotation-tissues" maxLength={160} onChange={(event) => setContext({ ...context, tissue: event.target.value, disease: '' })} placeholder="选择 CellMarker 组织" /></label>
            <datalist id="annotation-tissues">{(projection.tissues || []).map((item) => <option key={item} value={item} />)}</datalist>
            <label className="field"><span>参考疾病（可选）</span><input value={context.disease} disabled={!context.tissue || !projection.reference_available} list="annotation-diseases" maxLength={160} onChange={(event) => setContext({ ...context, disease: event.target.value })} /></label>
            <datalist id="annotation-diseases">{(projection.diseases || []).map((item) => <option key={item} value={item} />)}</datalist>
            <label className="field"><span>公开 GEO 编号（可选）</span><input value={context.accession} maxLength={20} onChange={(event) => setContext({ ...context, accession: event.target.value })} placeholder="GSE 编号" /></label>
            <label className="field"><span>GSM 编号或样本别名（可选）</span><input value={context.samples} maxLength={6000} onChange={(event) => setContext({ ...context, samples: event.target.value })} placeholder="如 3B3E9L，多个样本用逗号分隔" /></label>
          </fieldset>
          <details className="annotation-details">
            <summary>注释方法和阈值</summary>
            <fieldset className="form-grid review-params" disabled={Boolean(busy)}>
              <label className="field"><span>每类最少支持基因数</span><input required type="number" min="2" max="10" value={context.min_support}
                onChange={(e) => setContext({ ...context, min_support: e.target.value === '' ? '' : Number(e.target.value) })} /></label>
              <label className="field"><span>最低检出率差（百分点）</span><input required type="number" min="0" max="95" value={context.min_delta}
                onChange={(e) => setContext({ ...context, min_delta: e.target.value === '' ? '' : Number(e.target.value) })} /></label>
              <label className="annotation-confirm"><input type="checkbox" checked={context.use_panel} onChange={(e) => setContext({ ...context, use_panel: e.target.checked })} />同组织跨疾病面板复核</label>
              <button className="text-button" type="button" onClick={() => setContext({ ...context, min_support: 2, min_delta: 10, use_panel: true })}>恢复默认阈值</button>
            </fieldset>
            <p className="queue-hint">当前筛选从每簇前 20 个排序基因中，按簇内减簇外检出率差从高到低选至多 12 个达标基因。按组织和所选疾病检索至多 48 条 CellMarker 实验或单细胞记录，按大类汇总，每个基因只计一次。多个亚型的记录可以归入同一类。</p>
            <p className="queue-hint">同组织面板汇集各种疾病背景，取同组织至少 3 个 PMID 支持的标记，每类至多 5 个，最多 16 类。两组各自按达标基因数排序。并列、谱系冲突、可能的层级差异或多样本中单样本占比 ≥ 80% 时请逐簇核对。80% 是本机提醒值，不能直接判断标签对错。</p>
          </details>
          {!projection.reference_available && <p className="muted">{projection.reference_error || '本机 CellMarker 索引未就绪。可继续核对表达证据并手动填写标签。'}</p>}
          <div className="queue-tools">
            <button className="button primary small" disabled={Boolean(busy)}><FileSearch size={16} />{projection.evidence_sha256 ? '应用设置并重算注释' : '读取簇级证据'}</button>
            {context.tissue && (context.accession || context.samples) && <button className="button small" type="button" disabled={Boolean(busy)} onClick={(event) => prepare(event, true)}>仅按组织和疾病检索</button>}
            {dirty && <button type="button" className="text-button" disabled={Boolean(busy)} onClick={() => { setContext(applied); setError('') }}>撤销修改</button>}
          </div>
          {geo && <details className="annotation-details">
            <summary>公开 GEO 记录 {geo.accession}{geo.title && ` · ${geo.title}`}</summary>
            {Array.isArray(geo.samples) && <p className="muted">已读取 {number(geo.samples.length)} 个公开样本。{projection.geo_suggestions?.scope === 'gsm' && `参考组织建议仅评估所填 GSM：${projection.context.samples.join('、')}。`}</p>}
            {projection.geo_suggestions?.notes?.map((line) => <p className="muted" key={line}>{line}</p>)}
            {suggestedContext && <button className="text-button" type="button" disabled={Boolean(busy)} onClick={() => setContext({ ...context, tissue: suggestedContext.tissue || '', disease: suggestedContext.disease || '' })}>
              填入 GEO 建议 · {suggestedContext.tissue}{suggestedContext.disease && ` / ${suggestedContext.disease}`}
            </button>}
            {/^GSE[0-9]+$/u.test(geo.accession) && <a className="text-button annotation-download" href={`https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=${geo.accession}`} target="_blank" rel="noreferrer">打开 NCBI GEO 记录</a>}
          </details>}</>}
        </form>
        {dirty && <div className="context-warning" role="status">新设置尚未应用。请展开参考知识库，点击{projection.evidence_sha256 ? '“应用设置并重算注释”' : '“读取簇级证据”'}。{Object.keys(edits).length > 0 && '切换证据后原有标签需重新确认。'}</div>}
        {cluster && !dirty && <>
          <div className="queue-tools review-switch">
            <button type="button" className="button small" aria-pressed={queue} onClick={() => setQueue(true)}>批量复核</button>
            <button type="button" className="button small" aria-pressed={!queue} onClick={() => setQueue(false)}>逐簇复核</button>
            <span>{applied.tissue ? supported.length + ' 个簇可批量复核 · ' + (clusters.length - supported.length) + ' 个簇优先复核' : '待选择组织并完成检索'}</span>
          </div>
          <div hidden={!queue}>
            <ReviewQueue key={projection.evidence_sha256} clusters={clusters} edits={edits} busy={locked} fill={fillCandidates}
              visit={(id) => { setSelected(id); setQueue(false) }} confirmRows={confirmRows}
              canAsk={Boolean(settings.api_key && applied.tissue)} ask={suggest} pending={pending} cancel={() => { stopBatch.current = true }} />
          </div>
          {!queue && <div className="annotation-board">
          <nav className="cluster-rail" aria-label="簇复核队列"><h3>簇复核队列</h3>
            {clusters.map((item) => <button disabled={Boolean(busy)} type="button" key={item.cluster} aria-current={item.cluster === cluster.cluster ? 'true' : undefined} onClick={() => setSelected(item.cluster)}>
              <span>簇 {item.cluster}<small>{number(item.n_cells)} 个细胞</small></span>{edits[item.cluster]?.reviewed ? <Check size={15} /> : <i data-candidate={item.preliminary?.status === 'candidate'} />}</button>)}
          </nav>
          <div className="cluster-desk">
          <div className="annotation-picker">
            <h3 className="cluster-current">簇 {cluster.cluster}<small>{number(cluster.n_cells)} 个细胞</small></h3>
            <label className="field"><span>当前簇</span><select value={cluster.cluster} onChange={(event) => setSelected(event.target.value)} disabled={Boolean(busy)}>
              {clusters.map((item) => <option key={item.cluster} value={item.cluster}>簇 {item.cluster} · {number(item.n_cells)} 个细胞{edits[item.cluster]?.reviewed ? ' · 已复核' : ''}</option>)}
            </select></label>
            <span className="numeric">已复核 {approved.length} / {clusters.length} 个簇</span>
          </div>
          {cluster.preliminary && <section className="coarse-result" data-status={cluster.preliminary.status}><div><small>本地初步候选</small><strong>{cluster.preliminary.status === 'candidate' ? cluster.preliminary.cell_type : reviewLabel[cluster.preliminary.status]}</strong>
            <p>{cluster.preliminary.reason}{cluster.preliminary.retrieval_limited && ' 参考记录已达检索条数上限。'}</p></div>
            {cluster.preliminary.status === 'candidate' && <button type="button" className="button small" disabled={locked} onClick={() => updateRow(draftFields(cluster.preliminary))}>带入本簇证据</button>}
            {suggestedMajor && <button type="button" className="button small rt-draft" disabled={locked} onClick={() => updateRow(draftFields({...suggestedMajor,reason:cluster.preliminary.reason}))}>草拟 {focus}</button>}</section>}
          <ReviewTrace key={cluster.cluster} item={cluster} details />
          {cluster.local_review && <fieldset disabled={locked}><CandidateOptions key={cluster.cluster} review={cluster.local_review} offer={(candidate) => updateRow(draftFields(candidate))} /></fieldset>}
          {supported.some((item) => !edits[item.cluster]) && <button type="button" className="text-button fill-candidates" disabled={Boolean(busy)} onClick={() => fillCandidates()}>将其余有依据的候选填入草稿</button>}
          <fieldset className="annotation-grid" disabled={Boolean(busy)}>
            <ClusterEvidence key={cluster.cluster} cluster={cluster} row={row} toggle={toggle} updateRow={updateRow}
              offer={(candidate) => updateRow(draftFields(candidate))} />
            <div className="annotation-edit">
              <label className="field"><span>主要细胞类型</span><input value={row.cell_type} maxLength={100} onChange={({ target }) => {
                const cell_type = target.value
                updateRow({ cell_type, ...(cell_type.trim().toLowerCase() === 'unknown' ? { cell_subtype: '' } : {}) })
              }} /></label>
              <button className="text-button" type="button" onClick={() => updateRow({ cell_type: 'Unknown', cell_subtype: '', evidence_ids: [cluster.summary_id], reference_ids: [], review_note: '' })}>证据不足，填为 Unknown</button>
              <label className="field"><span>细胞亚型（可选）</span><input value={row.cell_subtype} disabled={row.cell_type.trim().toLowerCase() === 'unknown'} maxLength={120} onChange={({ target }) => updateRow({ cell_subtype: target.value })} /></label>
              <label className="field"><span>本簇复核备注（可选）</span><textarea rows={2} value={row.review_note} maxLength={1000} onChange={({ target }) => updateRow({ review_note: target.value })} /></label>
              <label className="annotation-confirm"><input type="checkbox" checked={row.reviewed} disabled={!confirmEnabled} onChange={({ target }) => updateRow({ reviewed: target.checked })} />已核对所选证据，确认本簇标签</label>
              {!confirmEnabled && <small className="muted">填写类型并选中至少一条本簇证据后可确认。</small>}
              {settings.api_key && projection.context?.tissue && <button className="button small annotation-model" type="button" onClick={() => suggest()} title="向配置的 DeepSeek 接口发送当前簇的汇总证据"><Sparkles size={15} />请求模型草案</button>}
            </div>
          </fieldset>
          </div></div>}
          <div className="annotation-save">
            <label className="field"><span>归档备注（可选）</span><input value={note} disabled={Boolean(busy)} maxLength={2000} onChange={({ target }) => setNote(target.value)} /></label>
            <button type="button" className="button" disabled={Boolean(busy) || !Object.keys(edits).length} onClick={() => perform('正在保存复核进度…', () => api.saveProgress(run.id, {
              evidence_sha256: projection.evidence_sha256, revision: projection.progress?.revision || '', note,
              rows: Object.entries(edits).map(([cluster, fields]) => ({ cluster, ...fields })),
            }), () => setNotice('复核进度已保存，可关闭后继续。'))}>保存进度</button>
            <button className="button primary" disabled={Boolean(busy) || !canSave} onClick={save}><ClipboardCheck size={16} />保存精细注释归档</button>
          </div>
        </>}
        {archives.length > 0 && <section className="annotation-archives"><h3>已存精细注释</h3>
          {[...archives].reverse().map((archive) => <details key={archive.id} className="annotation-details">
            <summary><Check size={15} /> {date(archive.created_at)} · {number(archive.summary?.n_clusters)} 个簇</summary>
            {(archive.artifacts || []).filter((item) => item.valid !== false).map((item) => {
              const href = artifactHref(run.id, item)
              return href && <a className="text-button annotation-download" href={href} key={item.id || item.name} target="_blank" rel="noreferrer"><ArrowDownToLine size={14} />{item.label || item.name}</a>
            })}
          </details>)}
        </section>}
      </>}
    </div>
  </Modal>
}
