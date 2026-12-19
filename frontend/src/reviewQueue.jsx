import React, { Fragment, useEffect, useRef, useState } from 'react'
import { ChevronRight, Sparkles } from 'lucide-react'
import { number } from './view'
import './annotationTrace.css'

export const reviewLabel = {
  hierarchy: '层级相容待核', discordant: '筛选支持偏弱', sample_bias: '样本集中', truncated: '检索截断',
  no_context: '待检索', no_hit: '无匹配', ambiguous: '并列', conflict: '证据冲突', weak: '支持不足', candidate: '有候选',
}

export function EvidenceGroup({ title, ids, selected, onChange, children, expanded = false }) {
  const range = useRef(null)
  const anchor = useRef(null)
  const all = ids.every((id) => selected.includes(id))
  const count = ids.filter((id) => selected.includes(id)).length
  function paint(event, start) {
    const input = event.target.closest('.annotation-choice')?.querySelector('input')
    const index = ids.indexOf(input?.value)
    if (index < 0 || input.matches(':disabled')) return
    if (start) {
      if (event.button !== 0 || event.pointerType === 'touch') return
      range.current = { from: event.shiftKey && anchor.current != null ? anchor.current : index,
        add: !selected.includes(ids[index]), previous: selected, changed: event.shiftKey }
      anchor.current = index
    }
    const current = range.current
    if (!current || event.buttons !== 1 || (current.from === index && !current.changed)) return
    current.changed = true
    const items = ids.slice(Math.min(index, current.from), Math.max(index, current.from) + 1)
    onChange(current.add ? [...new Set([...current.previous, ...items])] : current.previous.filter((id) => !items.includes(id)))
  }
  return <details className="annotation-details" open={expanded}>
    <summary>{title}（{count} / {ids.length}）</summary>
    <button type="button" className="text-button evidence-select" onClick={() => onChange(all
      ? selected.filter((id) => !ids.includes(id)) : [...new Set([...selected, ...ids])])}>
      {all ? '取消本组全选' : '全选本组'}
    </button>
    <div className="evidence-drag" onPointerDown={(e) => paint(e, true)} onPointerOver={(e) => paint(e, false)}
      onClickCapture={(e) => {
        if (range.current?.changed && e.detail > 0) { e.preventDefault(); e.stopPropagation() }
        range.current = null
      }}>{children}</div>
  </details>
}

const pct = value => Number.isFinite(value) ? (value * 100).toFixed(1) + '%' : '—'
const delta = v => Number.isFinite(v) ? (v > 0 ? '+' : '') + (v * 100).toFixed(1) : '—'

// Join by stable evidence ID. The engine alphabetises the gene names separately
// from the record IDs, so zip(genes, ids) would silently cite the wrong paper.
export function ReviewTrace({ item, details = false }) {
  const { trace, reason, status, retrieval_limited } = item.preliminary || {}
  const review = item.local_review
  if (!trace || !review) return null
  const direct = review.suggestions?.[0]
  const geneIDs = new Set(direct?.local_ids)
  const refIDs = new Set(direct?.reference_ids)
  const hits = (review.records || []).filter(ref => refIDs.has(ref.evidence_id))
  const measurements = [...(item.markers || []), ...(item.contrasts || [])]
  const panelMeasurements = (item.contrasts || []).filter(m =>
    m.polarity === 'positive' && trace.panels.some(s => s.cell_type === m.cell_type))
  const genes = measurements.filter(m => geneIDs.has(m.id))
  const mix = trace.sample
  const min = review.min_delta ?? 0
  const question = (review.queried_genes || []).join(' · ')
  const pmids = [...new Set(hits.map(x => x.pmid).filter(Boolean))]
  return <section className="review-trace" aria-label={'簇 ' + item.cluster + ' 的筛选依据'}>
    {!details && <p className="rt-verdict">{reason}</p>}
    <div className="rt-counts">
      {direct && <span>筛选首位 · {direct.genes.length} 个基因{pmids.length > 0 && ' / ' + pmids.length + ' 篇引用'}</span>}
      {trace.panels.map(x => <span key={x.cell_type}>{x.cell_type} 面板 · {x.tested
        ? x.passing.length + '/' + x.tested + ' 达标' : x.defined ? '无可测基因' : '未覆盖'}
        {x.defined > x.tested && ' · ' + (x.defined - x.tested) + ' 缺测'}</span>)}
      {mix && <span className={trace.sample_warning ? 'rt-warn' : ''}>覆盖 {mix.n_samples} 个样本 · 最大样本 {number(mix.largest)} 个细胞（{pct(mix.fraction)}）</span>}
    </div>
    {review.panel_suggestions?.slice(1).some(s=>s.genes.length>=review.min_support)&&
      <p>其他达到支持下限的同组织候选　{review.panel_suggestions.slice(1).filter(s=>s.genes.length>=review.min_support)
          .map(s=>s.cell_type+'（'+s.genes.join('、')+'）').join(' · ')}。请同时核对这些谱系。</p>}
    {status === 'hierarchy' && <p>参考乳腺肿瘤研究中的
      <a href="https://www.nature.com/articles/s12276-025-01571-5" target="_blank" rel="noreferrer">内皮 Tip 状态 ↗</a>。文献只支持这个层级关系，不能代替本簇验证。</p>}
    {retrieval_limited && <p className="rt-warn">已达到参考检索上限，首位只代表本轮返回的记录。</p>}
    <details open={!details} className="rt-measurements">
      <summary>检出率与参考来源 · {genes.length + panelMeasurements.length} 项</summary>
      <p>{review.tissue}{review.disease && ' / ' + review.disease} · 取检出率差为正且 ≥ {min} 个百分点的基因，每类至少 {review.min_support} 个。两组各自排序，不能将两列的命中数直接相加。</p>
      {question && <p>本轮检索基因　{question}</p>}
      <div className="rt-scores">
        <div className="rt-line rt-head"><span>首位证据与面板对照</span><span>簇内</span><span>簇外</span><span>差值（百分点）</span><span>参考 / 状态</span></div>
        {[...genes, ...panelMeasurements].map(m => {
          const matched = geneIDs.has(m.id)
          const ref = matched ? hits.find(x => x.gene?.toUpperCase() === m.gene?.toUpperCase()) : null
          const pass = m.delta > 0 && m.delta >= min
          return <div key={(matched?'d':'p') + m.id} className="rt-line">
            <span><b>{m.gene}</b> · {matched ? '筛选' : m.cell_type}</span>
            <span>{pct(m.fraction_in)}</span><span>{pct(m.fraction_out)}</span>
            <span className={pass ? 'rt-good' : ''}>{delta(m.delta)}</span>
            <span>{matched ? [ref?.cell_name, ref?.pmid && 'PMID ' + ref.pmid].filter(Boolean).join(' · ') || '见参考记录'
              : m.delta == null ? '缺测' : pass ? '达标' : '未达标'}</span>
          </div>
        })}
      </div>
      <p>原始计数大于 0 计为检出。差值为簇内检出率减簇外检出率，按未格式化的数值判定。缺测不计入分母。未达标不能单独排除该类型。</p>
    </details>
  </section>
}

function CandidateCell({ choices }) {
  const top = choices?.[0]
  if (!top) return <span className="muted">—</span>
  const tied = choices.filter((c) => c.genes.length === top.genes.length)
  return <><strong>{top.cell_subtype || top.cell_type}{tied.length > 1 && ' 等 ' + tied.length + ' 项并列'}</strong>
    <small>{top.genes.join(' · ')}</small></>
}

export function ReviewQueue({ clusters, edits, visit, busy, fill, confirmRows, canAsk, ask, cancel, pending }) {
  const [explain, setExplain] = useState(null)
  const [picked, setPicked] = useState([])
  const [filter, setFilter] = useState('all')
  const drag = useRef(null)
  const anchor = useRef(null)
  const alerts = (item) => item.preliminary?.status !== 'candidate'
  const visible = clusters.filter((item) => filter === 'all' || (filter === 'review' ? alerts(item)
    : filter === 'todo' ? !edits[item.cluster]?.reviewed : filter === 'skew' ? item.preliminary?.trace?.sample_warning
    : item.preliminary?.status === filter))
  const keys = visible.map((item) => item.cluster)
  const checked = keys.filter((key) => picked.includes(key))
  const selected = visible.filter((item) => checked.includes(item.cluster))
  const eligible = selected.filter((item) => !alerts(item) && !edits[item.cluster])
  const ready = selected.filter((item) => {
    const row = edits[item.cluster]
    return row && !row.reviewed && row.cell_type.trim() && row.evidence_ids.length && !alerts(item)
      && row.cell_type === item.preliminary.cell_type && !row.cell_subtype
  })

  useEffect(() => {
    function end() { drag.current = null }
    window.addEventListener('pointerup', end)
    window.addEventListener('pointercancel', end)
    window.addEventListener('blur', end)
    return () => {
      window.removeEventListener('pointerup', end)
      window.removeEventListener('pointercancel', end)
      window.removeEventListener('blur', end)
    }
  }, [])

  function paint(start, end, add) {
    const range = keys.slice(Math.min(start, end), Math.max(start, end) + 1)
    setPicked((old) => add ? [...new Set([...old, ...range])] : old.filter((id) => !range.includes(id)))
  }

  function begin(event, index) {
    if (busy || event.button !== 0) return
    event.preventDefault()
    const start = event.shiftKey && anchor.current != null ? anchor.current : index
    const add = !picked.includes(keys[index])
    drag.current = { start, add }
    anchor.current = index
    paint(start, index, add)
  }

  return <section className="review-queue">
    <div className="queue-tools">
      <select disabled={busy} aria-label="筛选复核簇" value={filter} onChange={(event) => {
        setFilter(event.target.value); setPicked([]); anchor.current = null
      }}>
        <option value="all">全部簇</option><option value="review">优先复核</option><option value="todo">尚未确认</option>
        {['conflict','discordant','hierarchy','ambiguous','weak','candidate','no_hit','truncated'].map(key => {
          const count = clusters.filter(x => x.preliminary?.status === key).length
          return count > 0 && <option key={key} value={key}>{reviewLabel[key]} · {count}</option>
        })}
        {clusters.some(x => x.preliminary?.trace?.sample_warning) && <option value="skew">样本集中 · 全部状态</option>}
      </select>
      <button className="text-button" type="button" disabled={busy || !keys.length}
        onClick={() => setPicked(checked.length === keys.length ? [] : keys)}>{checked.length === keys.length && keys.length ? '取消全选' : '全选当前列表'}</button>
      <span>已选 {checked.length} 簇</span>
      <button className="button small" type="button" onClick={() => fill(eligible)} disabled={busy || !eligible.length}>带入候选及证据 · {eligible.length}</button>
      <button className="button primary small" type="button" disabled={busy || !ready.length} onClick={() => confirmRows(ready)}>确认所选候选 · {ready.length}</button>
      {pending ? <button type="button" className="button small" onClick={cancel}>停止后续请求</button> :
        <button type="button" className="button small" onClick={() => ask(checked)} disabled={busy || !checked.length || !canAsk}>
          <Sparkles size={14} />AI 复核所选</button>}
    </div>
    <p className="queue-hint">沿首列拖动或用 Shift 连选。点“为什么”查看命中、未达标基因与样本组成。优先复核的簇需逐簇确认。</p>
    <p className="queue-hint">{canAsk ? 'AI 复核会逐簇发送所选汇总和参考记录，草案由你决定是否采用。' : '在主窗口的模型设置中配置 API 密钥，完成组织检索后可用 AI 复核。'}</p>
    <div className="queue-scroll"><table><thead><tr>
      <th>选择</th><th>簇 / 细胞</th><th>当前筛选</th><th>同组织面板</th><th>建议与状态</th><th>人工草稿</th><th>复核</th>
    </tr></thead><tbody>
      {visible.map((item, index) => {
        const id = item.cluster
        const suggestion = item.preliminary
        const row = edits[id]
        const isPicked = checked.includes(id)
        const draft = item.model_draft
        return <Fragment key={id}><tr className={isPicked ? 'is-picked' : ''}>
          <td className="queue-check" onPointerDown={(e) => begin(e, index)}
            onPointerEnter={(e) => { if (drag.current && e.buttons === 1) paint(drag.current.start, index, drag.current.add) }}>
            <button type="button" role="checkbox" aria-checked={isPicked} aria-label={'选择簇 ' + id} disabled={busy}
              onClick={(event) => { if (event.detail === 0) paint(index, index, !isPicked) }}>{isPicked ? '✓' : ''}</button>
          </td>
          <td><strong>簇 {id}</strong><small>{number(item.n_cells)}</small></td>
          <td><CandidateCell choices={item.local_review?.suggestions} /></td>
          <td><CandidateCell choices={item.local_review?.panel_suggestions} /></td>
          <td><span className={alerts(item) ? 'review-flag' : 'review-label'}>{alerts(item) ? reviewLabel[suggestion?.status] || '待更新' : suggestion.cell_type}</span>
            {suggestion?.trace?.focus && <small className="rt-focus">先核对 {suggestion.trace.focus}</small>}
            {suggestion?.trace?.sample_warning && <small className="rt-warn">单样本占 {pct(suggestion.trace.sample.fraction)}</small>}
            {draft && <small>AI · {draft.draft?.cell_subtype || draft.draft?.cell_type || '需核对'}</small>}</td>
          <td>{row?.cell_type || '—'}{row?.reviewed && <small>已确认</small>}</td>
          <td><div className="rt-actions">
            {item.local_review && suggestion?.trace && <button className="text-button" type="button" aria-label={'解释簇 ' + id} aria-expanded={explain === id} onClick={() => setExplain(explain === id ? null : id)}>{explain === id ? '收起' : '为什么'}</button>}
            <button className="text-button" disabled={busy} type="button" aria-label={'复核簇 ' + id} onClick={() => visit(id)}>查看<ChevronRight size={14}/></button></div></td>
        </tr>
        {explain === id && <tr className="rt-expand"><td colSpan={7}><ReviewTrace item={item} /></td></tr>}
        </Fragment>
      })}
    </tbody></table>{!visible.length && <p className="queue-hint">当前筛选下没有需要复核的簇。</p>}</div>
  </section>
}
