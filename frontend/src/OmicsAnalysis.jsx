import React,{useEffect,useRef,useState} from 'react'
import {Download,Play} from 'lucide-react'
import './OmicsAnalysis.css'

function download(result,csv) {
  const escape=value=>typeof value==='number'?value:'"'+String(value).replace(/^[=+@-]/,"'$&").replaceAll('"','""')+'"'
  const data=csv?'\uFEFF'+[result.columns,...result.rows].map(row=>row.map(escape).join(',')).join('\r\n'):JSON.stringify(result)
  const a=document.createElement('a')
  a.href=URL.createObjectURL(new Blob([data],{type:csv?'text/csv;charset=utf-8':'application/json'}))
  a.download='BioHarness_'+result.options.mode+'_'+result.sha256[0].slice(0,8)+(csv?'.csv':'.json')
  a.click()
  setTimeout(()=>URL.revokeObjectURL(a.href),30000)
}

function Plot({data}) {
  const {rows,options:{mode,alpha}}=data
  const spatial=mode==='spatial', protein=mode==='protein'
  const stride=Math.ceil(rows.length/1800)
  const values=rows.filter((_,i)=>!(i%stride)).map(r=>protein?[r[1],-Math.log10(Math.max(r[3],1e-300)),r[3]<=alpha?'#bc5532':'#7c94a6',r[0]]:
    spatial?[r[1],r[2],'#177c86',r[0]]:[r[2],r[3],'#366fd2',r[0]])
  const xs=values.map(v=>v[0]),ys=values.map(v=>v[1])
  const x=Math.min(...xs), y=Math.min(...ys), dx=Math.max(...xs)-x,dy=Math.max(...ys)-y
  const w=350/(dx||1),h=145/(dy||1),zoom=Math.min(w,h)
  const title=protein?'log₂FC / −log₁₀ BH FDR · 橙色为通过阈值的蛋白':spatial?'原始空间坐标 · Y 轴向下':'联合投影 · 轴 1 / 轴 2'
  return <>
    <small>{title} · 显示 {values.length.toLocaleString()} 点</small>
    <svg role="img" aria-label={title} className="oa-plot" viewBox="0 0 380 166">
      {values.map(([a,b,c,key],i)=><circle key={i} r="2.6" fill={c} opacity=".73" cx={190+(a-x-dx/2)*(spatial?zoom:w)} cy={83+(b-y-dy/2)*(spatial?zoom:-h)}><title>{String(key)+' · '+a.toPrecision(4)+' / '+b.toPrecision(4)}</title></circle>)}
    </svg>
  </>
}

function Output({data}){
  return <div className="oa-output" aria-live="polite">
    <h4>{data.title} · {data.version}</h4>
    <div className="om-metrics">{Object.entries(data.metrics).map(([k,v])=><div key={k}><small>{k}</small><strong>{v}</strong></div>)}</div>
    <Plot data={data}/>
    <p>{data.note}</p>
    <div className="oa-table"><table><thead><tr>{data.columns.map(k=><th key={k}>{k}</th>)}</tr></thead>
      <tbody>{data.rows.slice(0,8).map((r,i)=><tr key={i}>{r.map((v,j)=><td key={j}>{typeof v==='number'&&!Number.isInteger(v)?v.toPrecision(4):v}</td>)}</tr>)}</tbody>
    </table></div>
    <small>完整结果共 {data.rows.length.toLocaleString()} 行。关闭前请下载，JSON 含参数和输入文件摘要。</small>
    <div className="oa-pair">{['CSV','JSON'].map(t=><button key={t} className="button" onClick={()=>download(data,t==='CSV')}><Download size={14}/>下载 {t}</button>)}</div>
  </div>
}

export default function OmicsAnalysis({files,report}) {
  const has=t=>report.methods.includes(t)
  const paired=has('qc')&&(has('multiome')||has('cite')),protein=has('proteomics'),spatial=has('spatial')
  const mode=paired?'paired':spatial?'spatial':'protein'
  const ms=report.modality.includes('MSstats')
  const [o,set]=useState({mode,engine:ms?'msstats':'native',partner:has('cite')?'adt':'atac',k:spatial?6:15,components:10,weight:50,alpha:0.05,scale:'',groups:'',confirmed:false,epochs:10})
  const [busy,wait]=useState(false),[data,show]=useState(null),[error,fail]=useState('')
  const inst=useRef(null)
  useEffect(()=>()=>inst.current?.abort(),[])
  if(!paired&&!spatial&&!protein)return <p className="ct-info">联合分析需要同一批细胞的 RNA 与抗体或 ATAC 计数。空间分析需要坐标。</p>
  if(report.checks.some(c=>c.status==='block'))return <p className="ct-warn">请先解决下方预检中的红色提示。</p>
  function update(obj) {set({...o,...obj});show(null);fail('')}
  function field(k,label,min,max,step=1){
    return <label>{label}<input type="number" min={min} max={max} step={step} value={o[k]} onChange={e=>update({[k]:e.target.value===''?'':Number(e.target.value)})}/></label>
  }
  async function run(e){
    e.preventDefault()
    if(!o.confirmed||busy)return
    const body=new FormData()
    files.forEach(f=>body.append('files',f))
    const params={mode,engine:o.engine,confirmed:o.confirmed}
    if(spatial) params.k=o.k
    if(protein) Object.assign(params,{alpha:o.alpha},ms?{}:{scale:o.scale,groups:o.groups})
    if(paired) Object.assign(params,{partner:o.partner},o.engine==='totalvi'?{epochs:o.epochs}:{components:o.components,...(o.engine==='native'?{weight:o.weight}:{k:o.k})})
    body.append('options',JSON.stringify(params))
    wait(true);fail('');show(null)
    const ctrl=new AbortController()
    inst.current=ctrl
    try{
      const response=await fetch('/api/omics/analysis',{method:'POST',body,signal:ctrl.signal})
      const result=await response.json()
      if(!response.ok||!result.ok)throw new Error(typeof result.detail==='string'?result.detail:'分析无法完成，请核对输入或环境。')
      show(result)
    }catch(err){if(err.name!=='AbortError')fail(err.message)}
    finally{wait(false)}
  }
  return <div className="oa">
    <div className="ct-title"><span>03</span>{spatial?'空间邻域':paired?'联合降维':'差异蛋白'}</div>
    <form onSubmit={run}><fieldset disabled={busy}>
      {paired&&<label>配套模态<select value={o.partner} onChange={e=>update({partner:e.target.value,engine:'native',confirmed:false})}>{has('cite')&&<option value="adt">RNA + 抗体标签</option>}{has('multiome')&&<option value="atac">RNA + ATAC</option>}</select></label>}
      <label>计算方法<select value={o.engine} onChange={e=>update({engine:e.target.value})}>
        {!ms&&<option value="native">{paired?'双模态加权投影':spatial?'欧氏 k 近邻':'Welch 检验 + BH 校正'}</option>}
        {paired&&<><option value="muon">Muon WNN</option><option value="seurat">Seurat WNN · 需 R</option>{o.partner==='adt'&&<option value="totalvi">totalVI 试跑 · 需 scvi-tools</option>}</>}
        {spatial&&<option value="squidpy">Squidpy k 近邻 · 扩展环境</option>}
        {ms&&<option value="msstats">MSstats · 需 R</option>}
      </select></label>
      <div className="oa-pair">
        {paired&&o.engine!=='totalvi'&&field('components','每模态维度上限',2,30)}
        {paired&&o.engine==='native'&&field('weight','RNA 权重 %',1,99)}
        {(spatial||['seurat','muon'].includes(o.engine))&&field('k','邻居数 k',spatial?1:3,spatial?30:50)}
        {o.engine==='totalvi'&&field('epochs','最大训练轮次',2,50)}
        {protein&&!ms&&<label>输入尺度<select required value={o.scale} onChange={e=>update({scale:e.target.value,confirmed:false})}><option value="">选择尺度</option><option value="raw">原始强度，零视为缺失</option><option value="log2">已转 log2，保留零</option></select></label>}
        {protein&&field('alpha','BH FDR 阈值',.0001,.25,'any')}
      </div>
      {protein&&!ms&&<><label>分组顺序 · A 对照 / B 实验 / - 排除<input required maxLength={512} value={o.groups} placeholder="如 AAABBB" onChange={e=>update({groups:e.target.value.toUpperCase().replace(/\s/g,''),confirmed:false})}/></label>
        <small>按原表第 {report.quant_columns?.join('、')} 列依次填写，每列一个字符，每组至少 3 个独立样本。</small></>}
      <label className="oa-check"><input type="checkbox" checked={o.confirmed} onChange={e=>update({confirmed:e.target.checked})}/>{paired?'已核实同一批细胞、条码配对和模态身份':spatial?'已确认同一张切片和统一坐标单位':ms?'确认各样本独立，表内第一个条件为对照，第二个为实验组':'已确认样本独立、分组和强度尺度正确'}</label>
      <button className="button primary" type="submit" disabled={!o.confirmed||busy}><Play size={14}/>{busy?'本机计算中，请保持窗口打开…':'运行'+(paired?'联合降维':spatial?'空间邻域':'差异分析')}</button>
    </fieldset></form>
    {error&&<p role="alert" className="ct-warn">{error}</p>}
    {data&&<Output data={data}/>}
  </div>
}
