import React, { useState } from 'react'
import { ArrowRight, ArrowUpRight, ChevronDown, CircleAlert, FileChartColumn, Maximize2, Workflow } from 'lucide-react'
import { PlotZoom } from './inspectorResults'
import { QuickComparison } from './BranchOverview'
import { Modal } from './panels'

const modes = { local: '本地工具', model: '模型解读', hybrid: '本地工具与模型' }

function localArtifact(href) {
  return typeof href === 'string' && /^\/api\/runs\/[a-z0-9_-]+\/artifact\?path=[a-z0-9_-]+$/i.test(href) ? href : null
}

function Attachment({ item }) {
  const [open, setOpen] = useState(false)
  const [broken, setBroken] = useState(false)
  const href = localArtifact(item.url)
  const title = item.title || item.label || item.name
  if (!href) return null
  if (item.kind !== 'image' || broken) return <a className="chat-result-link" href={href} target="_blank" rel="noreferrer"><FileChartColumn size={16} />{title}<ArrowUpRight size={14} /></a>
  return <>
    <figure className="chat-image">
      <button type="button" className="chat-image-preview" aria-label={`放大${title}`} onClick={() => setOpen(true)}>
        <img src={href} alt={title} onError={() => setBroken(true)} /><span><Maximize2 size={15} /> 放大</span>
      </button>
      <figcaption><strong>{title}</strong><a className="text-button" href={href} target="_blank" rel="noreferrer">打开原图<ArrowUpRight size={14} /></a></figcaption>
    </figure>
    {open && <Modal title={title} className="inspect-plot-modal" onClose={() => setOpen(false)}><PlotZoom file={{ ...item, url: href, label: title }} /></Modal>}
  </>
}

export function ResponseMode({ mode }) {
  return mode && <span className="mode-caption">{modes[mode] || modes.local}</span>
}

export function ResponseDetails({ runId, answer, onAction, onFollowUp, onSource, latest }) {
  const sources = (answer.cards || []).filter((card) => answer.source_ids?.includes(card.id))
  return <div className="assistant-details">
    {Boolean(answer.method_cards?.length) && <details className="assistant-trace method-links"><summary><FileChartColumn size={16}/>公开方法依据<span>{answer.method_cards.length} 项</span><ChevronDown size={15}/></summary>
      {answer.method_cards.map(c=><div key={c.id}><a href={c.url} target="_blank" rel="noreferrer">{c.title} ↗</a> · {c.id}<p>{c.source}　{c.parameters}</p></div>)}
    </details>}
    {Boolean(answer.annotation_rows?.length) && <div className="chat-clusters" aria-label="本地注释候选">
      <table><thead><tr><th>簇</th><th>初步候选</th><th>判断依据</th></tr></thead>
        <tbody>{answer.annotation_rows.map((row) => <tr key={row.cluster}><td><button type="button" className="text-button" onClick={() => onAction({ id: 'open-annotation', cluster: row.cluster })}>簇 {row.cluster}<ArrowRight size={12} /></button></td>
          <td>{row.status === 'no_context' ? '待检索' : row.cell_type}</td><td>{row.status === 'candidate' ? row.genes.join(' · ') : row.reason}</td></tr>)}</tbody></table>
    </div>}
    {Boolean(answer.artifacts?.length) && <div className="chat-attachments">{answer.artifacts.map((item) => <Attachment key={item.id} item={item} />)}</div>}
    {answer.notice && <div className="assistant-notice"><CircleAlert size={15} /><span>{answer.notice}</span></div>}
    {Boolean(answer.steps?.length) && <details className="assistant-trace"><summary><Workflow size={16} />本次处理过程<span>{answer.steps.length} 步</span><ChevronDown size={15} /></summary><ol>
      {answer.steps.map((step, index) => <li key={step.id || index} className={step.status === 'warning' ? 'step-warning' : ''}>
        <span className="step-number">{index + 1}</span><div><strong>{step.title}</strong>{step.detail && <p>{step.detail}</p>}</div>
      </li>)}
    </ol></details>}
    {sources.length > 0 && <details className="assistant-trace assistant-sources"><summary><FileChartColumn size={16} />引用的证据<span>{sources.length} 项</span><ChevronDown size={15} /></summary><ul>
      {sources.map((source) => <li key={source.id}>
        <button className="text-button" type="button" onClick={() => onSource(source)}>{source.title || source.id}<ArrowRight size={13} /></button>
        {source.detail && <p>{source.detail}</p>}
      </li>)}
    </ul></details>}
    {Boolean(answer.actions?.length) && <div className="chat-next-actions">{latest&&runId&&<QuickComparison runId={runId} plan={answer.actions.find(x=>x.id==='open-tools')?.plan} onAction={onAction}/>}{answer.actions.map((item) => <button className="button small" type="button" key={item.id+item.label} onClick={() => onAction(item)}>{item.label}<ArrowRight size={14} /></button>)}</div>}
    {latest && Boolean(answer.follow_ups?.length) && <div className="chat-follow-up" aria-label="继续追问">{answer.follow_ups.map((question) => <button className="text-button" type="button" key={question} onClick={() => onFollowUp(question)}>{question}<ArrowRight size={13} /></button>)}</div>}
  </div>
}
