import React, { useEffect, useState } from 'react'
import { ArrowDownToLine, ArrowUpRight, ChartNoAxesCombined, ChevronDown, Maximize2, Minus, Plus, ScanSearch } from 'lucide-react'
import { artifactHref } from './client'
import { number, stageMessage } from './view'

export function artifactsFor(run) {
  const list = [...(run?.artifacts || []), ...(run?.stages || []).flatMap((stage) => stage.artifacts || [])]
  return [...new Map(list.map((file) => [file.id || file.path || `${file.stage}:${file.name}`, file])).values()]
}

function findPlots(run) {
  const files = artifactsFor(run).filter((file) => file.name === 'umap.png' && file.valid !== false)
  return { coarse: files.find((file) => file.stage === 'rna'), fine: files.findLast((file) => file.stage === 'annotation') }
}

export function findPlot(run) {
  const { coarse, fine } = findPlots(run)
  return coarse || fine
}

export function RNAStats({ values }) {
  const input = values?.n_cells_input
  const kept = values?.n_cells_kept
  const unknown = values?.n_unknown
  if (!Number.isFinite(kept)) return null
  return <>
    <dl className="inspect-stat-grid">
      {[['保留细胞', kept], ['分析基因', values.n_genes_kept], ['Leiden 簇', values.n_clusters], ['待注释细胞', unknown]]
        .filter(([, value]) => Number.isFinite(value))
        .map(([label, value]) => <div key={label}><dt>{label}</dt><dd>{number(value)}</dd></div>)}
    </dl>
    <div className="inspect-bars">
      {Number.isFinite(input) && input > 0 && <Ratio label="质控保留率" value={kept} total={input} />}
      {Number.isFinite(unknown) && kept > 0 && <Ratio label="待注释比例" value={unknown} total={kept} tone="warning" />}
    </div>
  </>
}

function Ratio({ label, value, total, tone = '' }) {
  const ratio = Math.max(0, Math.min(1, value / total))
  const percentage = new Intl.NumberFormat('zh-CN', { style: 'percent', maximumFractionDigits: 1 }).format(ratio)
  return <div className="inspect-ratio">
    <div><strong>{label}</strong><span>{number(value)} / {number(total)} <b>{percentage}</b></span></div>
    <span className={`inspect-ratio-line ${tone}`} role="meter" aria-label={label} aria-valuemin={0} aria-valuemax={total} aria-valuenow={value} aria-valuetext={percentage}>
      <i style={{ width: percentage }} />
    </span>
  </div>
}

export function PlotCard({ run, onPreview }) {
  const { coarse, fine } = findPlots(run)
  const [view, setView] = useState('fine')
  const plot = (view === 'fine' ? fine : coarse) || coarse || fine
  if (!plot) return null
  const href = artifactHref(run.id, plot)
  const reviewed = plot === fine
  const label = reviewed ? '人工确认精细注释' : '粗聚类结果'
  return <figure className="inspect-plot">
    {coarse && fine && <div className="inspect-switch" aria-label="UMAP 版本">
      <button aria-pressed={!reviewed} onClick={() => setView('coarse')}>粗聚类</button>
      <button aria-pressed={reviewed} onClick={() => setView('fine')}>精细注释</button>
    </div>}
    <button className="inspect-plot-image" type="button" aria-label="放大查看 UMAP" onClick={() => onPreview(plot)}>
      <img src={href} alt={`${label} UMAP`} loading="lazy" />
      <span><Maximize2 size={14} /></span>
    </button>
    <figcaption><span>UMAP · {label}</span><a className="text-button" href={href} download={reviewed ? 'umap-reviewed.png' : 'umap.png'}><ArrowDownToLine size={14} />下载图</a></figcaption>
  </figure>
}

export function PlotZoom({ file, runId }) {
  const [zoom, setZoom] = useState(100)
  const href = artifactHref(runId, file)
  const name = file.label || file.name
  return <div className="inspect-zoom">
    <div className="inspect-zoom-controls">
      <button className="icon-button" type="button" aria-label="缩小图片" disabled={zoom <= 50} onClick={() => setZoom((value) => value - 25)}><Minus size={17} /></button>
      <button className="text-button inspect-zoom-size" type="button" title="重置缩放" aria-label={`重置缩放，当前 ${zoom}%`} onClick={() => setZoom(100)}>{zoom}%</button>
      <button className="icon-button" type="button" aria-label="放大图片" disabled={zoom >= 250} onClick={() => setZoom((value) => value + 25)}><Plus size={17} /></button>
      <a className="button small" href={href} download={file.name}><ArrowDownToLine size={15} />下载图片</a>
    </div>
    <div className="inspect-zoom-canvas" tabIndex={0} aria-label="图片浏览区域"><img src={href} alt={name} style={{ width: `${zoom}%` }} /></div>
  </div>
}

const PREVIEW_BYTES = 128 * 1024

function useArtifactText(href, enabled) {
  const [preview, setPreview] = useState({ href: null })
  const received = preview.href === href ? preview : null
  useEffect(() => {
    if (!enabled || !href || received) return
    const controller = new AbortController()
    fetch(href, { signal: controller.signal }).then(async (response) => {
      if (!response.ok) throw new Error('无法读取文件，请重新打开此任务。')
      if (Number(response.headers.get('Content-Length')) > PREVIEW_BYTES) throw new Error('文件超过预览上限。')
      const data = await response.arrayBuffer()
      if (data.byteLength > PREVIEW_BYTES) throw new Error('文件超过预览上限。')
      return new TextDecoder().decode(data)
    }).then((text) => { if (!controller.signal.aborted) setPreview({ href, text }) }, (error) => {
      if (!controller.signal.aborted) setPreview({ href, error: error.message })
    })
    return () => controller.abort()
  }, [enabled, href, received])
  return received
}

function parseClusters(text) {
  const [header, ...lines] = text.replace(/^\ufeff/u, '').trimEnd().split(/\r?\n/u)
  const columns = header.split('\t')
  const indices = ['cluster', 'cell_type', 'n_cells'].map((name) => columns.indexOf(name))
  if (indices.some((index) => index === -1)) throw new Error('当前簇摘要缺少可预览的列。')
  const rows = lines.map((line) => {
    const fields = line.split('\t')
    const [cluster, type, count] = indices.map((index) => fields[index])
    return { cluster, type, count: Number(count) }
  }).filter(({ cluster, count }) => cluster && Number.isInteger(count) && count > 0)
  if (!rows.length) throw new Error('当前簇摘要没有可预览的记录。')
  return rows
}

function openResult(received, parse) {
  if (!received || received.error) return received
  try { return { data: parse(received.text) } } catch (error) { return { error: error.message } }
}

export function QCFilters({ run }) {
  const file = artifactsFor(run).find((item) => item.stage === 'rna' && item.name === 'audit.json' && item.valid !== false)
  const href = file && artifactHref(run.id, file)
  const bounded = Number.isFinite(file?.size) && file.size > 0 && file.size <= PREVIEW_BYTES
  const [open, setOpen] = useState(false)
  const received = openResult(useArtifactText(href, open && bounded), (value) => JSON.parse(value)?.qc_flags)
  const filters = [
    ['qc_low_genes', '检出基因低于下限'], ['qc_high_genes', '检出基因高于上限'], ['qc_high_mt', '线粒体比例高于上限'],
  ].filter(([key]) => Number.isFinite(received?.data?.[key]))
  if (!href || !bounded) return null
  return <details className="inspect-expand" onToggle={(event) => setOpen(event.currentTarget.open)}>
    <summary><span>查看各项过滤触发数</span><ChevronDown size={14} /></summary>
    <div className="inspect-expand-body">
      {!received ? <p className="muted" role="status">正在加载质控记录…</p> : received.error
        ? <p className="warning-text">无法读取质控记录。</p> : filters.length ? <>
          <dl className="inspect-kv">{filters.map(([key, label]) => <div key={key}><dt>{label}</dt><dd>{number(received.data[key])}</dd></div>)}</dl>
          <p className="muted">同一细胞可能触发多项条件，各项计数可重叠。</p>
        </> : <p className="muted">该归档未记录各项过滤触发数。</p>}
    </div>
  </details>
}

export function ClusterTable({ run }) {
  const file = artifactsFor(run).find((item) => item.stage === 'rna' && item.name === 'clusters.tsv' && item.valid !== false)
  const href = file && artifactHref(run.id, file)
  const bounded = Number.isFinite(file?.size) && file.size > 0 && file.size <= PREVIEW_BYTES
  const [open, setOpen] = useState(false)
  const [sort, setSort] = useState('count')
  const [filter, setFilter] = useState('')
  const received = openResult(useArtifactText(href, open && bounded), parseClusters)

  if (!href) return null
  const query = filter.trim().toLocaleLowerCase()
  const label = (type) => type === 'Unknown' || !type ? '待注释' : type
  const rows = [...(received?.data || [])].filter((row) => !query || `${row.cluster} ${row.type} ${label(row.type)}`.toLocaleLowerCase().includes(query))
    .sort((a, b) => sort === 'count' ? b.count - a.count : a.cluster.localeCompare(b.cluster, 'zh-CN', { numeric: true }))
  return <details className="inspect-expand" onToggle={(event) => setOpen(event.currentTarget.open)}>
    <summary><span><ChartNoAxesCombined size={15} />查看各簇细胞数与标签</span><ChevronDown size={14} /></summary>
    <div className="inspect-expand-body">
      {!bounded ? <p className="muted">请下载簇摘要查看完整记录。</p> : !received ? <p className="muted" role="status">正在加载簇摘要…</p>
        : received.error ? <p className="warning-text" role="status">{received.error}</p> : <>
          <div className="inspect-table-controls"><label><ScanSearch size={14} /><input aria-label="筛选簇编号或标签" placeholder="筛选簇或标签" value={filter} onChange={(event) => setFilter(event.target.value)} /></label>
            <select aria-label="簇摘要排序" value={sort} onChange={(event) => setSort(event.target.value)}><option value="count">细胞数降序</option><option value="cluster">簇编号顺序</option></select></div>
          <div className="inspect-table-scroll" tabIndex={0} aria-label="簇摘要表"><table><thead><tr><th scope="col">簇</th><th scope="col">粗注释</th><th scope="col">细胞数</th></tr></thead>
            <tbody>{rows.map((row) => <tr key={row.cluster}><td>{row.cluster}</td><td>{label(row.type)}</td><td>{number(row.count)}</td></tr>)}</tbody></table></div>
          {!rows.length && <p className="muted">未找到匹配的簇。</p>}
        </>}
      <a className="text-button" href={href} download={file.name}><ArrowDownToLine size={14} />下载簇摘要</a>
    </div>
  </details>
}

const parameterLabels = {
  min_genes: '最少检出基因', max_genes: '最多检出基因', max_mt_pct: '线粒体比例上限', resolution: 'Leiden 分辨率',
  min_cells_per_gene: '基因最低检出细胞数', n_hvg: '高变基因数', n_neighbors: '近邻数量', n_pcs: '主成分数量',
  seed: '随机种子', min_qc_retention_fraction: '保留率复核阈值', min_cluster_cells: '注释最低簇大小',
}

export function Parameters({ params, origins }) {
  const entries = Object.entries(parameterLabels).filter(([key]) => Number.isFinite(params?.[key]))
  if (!entries.length) return null
  return <dl className="inspect-kv">
    {entries.map(([key, label]) => <div key={key}><dt>{label}{origins?.[key] === 'explicit_selection' && <small>手动设置</small>}</dt><dd>
      {key === 'max_mt_pct' ? `${number(params[key])}%` : key === 'min_qc_retention_fraction' ? `${number(params[key] * 100)}%` : number(params[key])}
    </dd></div>)}
  </dl>
}

export function executiveMessage(value, stage, failed) {
  if (value === 'The trusted local worker completed and the audit agrees with the approved plan.') return '本机分析已完成，执行参数与已批准的计划一致。'
  if (value === 'Preview of the chosen parameters. Actual QC and clustering start only during execution.') return '以下为计算前的参数计划。运行后会显示实际质控与聚类结果。'
  if (value === 'The starting QC values come from a PBMC pilot. Review dataset-specific distributions before interpreting them.') return '初始质控阈值来自 PBMC 示例，应结合本批数据的分布复核。'
  if (value === 'QC cutoffs are starting values and require sample-specific review.') return '质控阈值为起始配置，应结合当前样本复核。'
  if (value === 'This single-library pilot does not quantify doublets, ambient RNA or between-donor stability.') return '当前单文库流程尚未评估双细胞、环境 RNA 和跨供体稳定性。'
  if (value === 'Leiden clusters and provisional marker labels need independent biological review.') return 'Leiden 簇及初始标记标签需要独立的生物学复核。'
  return stageMessage(value, stage, failed)
}

export function ArtifactLink({ run, file, children }) {
  const href = file && file.valid !== false && artifactHref(run.id, file)
  return href ? <a className="text-button" href={href} target="_blank" rel="noreferrer">{children}<ArrowUpRight size={13} /></a> : null
}
