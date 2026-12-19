import React,{useEffect,useState,useRef} from 'react'
import {ArrowRight, BookOpen, CheckCircle2, CircleAlert, FileText, FolderOpen, Layers, Library, Search, UploadCloud, X} from 'lucide-react'
import {Modal} from './panels'
import {api} from './client'
import {BranchOverview} from './BranchOverview'

export function LatestAnalysis({run,onAction,paused,refresh}){
  const [item,set]=useState(null)
  useEffect(()=>{
    if(paused)return
    const ctrl=new AbortController()
    let timer
    const sync=()=>api.cellLatest(run.id,ctrl.signal).then(res=>{
      if(ctrl.signal.aborted)return
      set(res)
      if(['queued','running'].includes(res.status))timer=setTimeout(sync,3000)
    }).catch(()=>{if(!ctrl.signal.aborted)set(null)})
    sync()
    return ()=>{ctrl.abort();clearTimeout(timer)}
  },[run.id,run.version,paused,refresh])
  if(!item?.available)return null
  const nodes=item.network?.nodes || []
  const points=nodes.map((n,i)=>{const a=i*2*Math.PI/nodes.length;return [72+47*Math.sin(a),54-39*Math.cos(a),2+6*Math.sqrt(n/Math.max(...nodes))]})
  const active=['queued','running'].includes(item.status)
  return <><BranchOverview item={item} onAction={onAction}/>
  <button className="studio-latest" onClick={()=>onAction({id:item.pseudobulk?'pseudobulk':'open-tools',plan:{job:item.id,binding:item.binding}})}>
    <div><small>{active?'计算中':'最近分析'}　·　{item.n_jobs} 条记录　·　{item.files} 份产物</small><b>{item.title}</b>
    <p>{item.compared?.length>0&&<>{item.compared.join(' 与 ')}　</>}{item.detail}</p><span>{active?'查看进度':'查看结果记录'} <ArrowRight size={14}/></span></div>
    {points.length>0&&<svg aria-hidden="true" viewBox="0 0 144 108">
      {item.network.edges.map(([i,j,v])=><path key={i+'-'+j} d={'M '+points[i][0]+' '+points[i][1]+' Q 72 54 '+points[j][0]+' '+points[j][1]} stroke={i%2?'#56dccc':'#60a6ee'} strokeWidth={.5+v/item.network.edges[0][2]*1.6} fill="none" opacity=".62"/>)}
      {points.map(([x,y,r],i)=><circle key={i} cx={x} cy={y} r={r} fill={['#8df2dd','#7fbafa','#b79aff','#ffc386'][i%4]} stroke="#173b59" strokeWidth="1.6"/>)}
    </svg>}
  </button></>
}

export function Motif() {
  const points=Array.from({length:76},(_,i)=>{
    const t=i/75, a=t*9.3+0.5
    return [5+t*332,56+Math.sin(a)*26+Math.cos(a*2.2)*7,24+Math.cos(a)*16]
  })
  return <svg className="studio-art" viewBox="0 0 340 120" aria-hidden="true">
    {[-1,1].map(s=><g key={s} fill={s===1?'#5ee8d3':'#80b8ff'}>
      {points.map(([x,y,d],i)=><g key={i}>
        {i%3===0&&s===1&&<line x1={x} y1={y-s*d} x2={x} y2={y+s*d} stroke="#a6edff" opacity=".21"/>}
        <circle cx={x} cy={y+s*d} r={i%6===0?3:1.3} opacity={.38+.55*i/75}/>
        {i%6===0&&<circle cx={x} cy={y+s*d} r={7} opacity=".12"/>}
      </g>)}
    </g>)}
  </svg>
}
const topics={all:'全部主题',lr:'细胞通讯',annotation:'注释',qc:'质控',de:'差异表达',ora:'功能富集',subcluster:'亚群',dpt:'拟时序',grn:'调控网络',multiome:'多组学',cite:'抗体标签',spatial:'空间',proteomics:'蛋白组'}
import {PaperEvidence} from './PaperEvidence'
import OmicsAnalysis from './OmicsAnalysis'
export function MethodLibrary({initial,onClose}){
  const [q,search]=useState(initial?.query||'')
  const [revision,refresh]=useState(0)
  const [receipt,notify]=useState('')
  const [reading,loading]=useState(false)
  const paper=useRef(null)
  async function add(file){
    if(!file)return
    notify('文献正在写入本机方法库…')
    try{
      const r=await api.importPaper(file)
      notify((r.new?'已保存至本地，等待核对索引 · ':'该文献已存在 · ')+r.name)
      check(true);refresh(v=>v+1)
    }catch(e){notify('');fail(e.message)}
  }
  const [topic,choose]=useState(initial?.topic||'all')
  const [notes,check]=useState(Boolean(initial?.local))
  const [data,set]=useState(null)
  const [error,fail]=useState('')
  const [id,read]=useState('')
  const [copied,copy]=useState(false)
  useEffect(()=>{
    const ctrl=new AbortController()
    loading(true)
    const timer=setTimeout(()=>api.methods(q,topic==='all'?[]:[topic],notes,ctrl.signal).then(res=>{if(!ctrl.signal.aborted){set(res);read('');fail('')}}).catch(e=>{if(!ctrl.signal.aborted)fail(e.message)}).finally(()=>{if(!ctrl.signal.aborted)loading(false)}),180)
    return ()=>{ctrl.abort();clearTimeout(timer)}
  },[q,notes,topic,revision])
  const c=data?.cards.find(x=>x.id===id)||data?.cards[0]
  return <Modal title="方法与文献" className="celltools library-modal" onClose={onClose}>
    <div className="studio-intro"><div><span><Library size={15}/> 本地知识库　{data?.library.release}</span><h3>{data?data.library.curated_count+' 张方法卡 · '+data.library.source_count+' 个来源 · '+data.library.paper_count+' 篇书目':'正在读取索引'}</h3></div><Motif/></div>
    <div className="studio-library"><div className="lib-filters">
      <label className="ct-search"><Search size={16}/><input value={q} onChange={e=>search(e.target.value)} placeholder="检索问题、方法或来源" aria-label="检索方法库"/></label>
      <select aria-label="方法主题" value={topic} onChange={e=>choose(e.target.value)}>{Object.entries(topics).map(([k,v])=><option key={k} value={k}>{v}</option>)}</select>
      <label className="ct-notes"><input type="checkbox" checked={notes} onChange={e=>check(e.target.checked)}/>检索本地论文 · {data?.library.notes_count||0} 段</label>
    </div>
    <div className="atlas-tags"><input ref={paper} hidden type="file" accept=".pdf,.txt,.md" onChange={e=>{add(e.target.files[0]);e.target.value=''}}/><button disabled={reading} onClick={()=>paper.current.click()}><UploadCloud size={15}/> 添加本地论文</button>
      <small role="status">{reading?'检索中…':receipt.replace('，等待核对索引','')||'仅导入有权使用的文件，保存在本地。PDF ≤ 12 MiB，文本 ≤ 256 KiB。'}</small></div>
    {notes&&data&&<p className="ct-info">将有权使用的 PDF 论文或 UTF-8 .md、.txt 文献笔记放入此目录，重新检索即可查看。本地论文仅供本机查阅，不自动发给模型。{data.library.issues&&Object.entries(data.library.issues).map(([k,v])=>k+' × '+v).join('，')}<br/>{data.library.directory}　<button className="text-button" onClick={()=>navigator.clipboard.writeText(data.library.directory).then(()=>copy(true)).catch(()=>fail('请选中目录后手动复制。'))}>{copied?'已复制':'复制目录'}</button></p>}
    {error&&<p role="alert">{error}</p>}
    <div className="lib-reader"><nav><small>最相关的 {data?.cards.length??0} 条资料</small>
      {data?.cards.map(item=><button aria-pressed={c?.id===item.id} key={item.id} onClick={()=>read(item.id)}>{item.title}<small>{item.source}</small></button>)}</nav>
      <article key={c?.id}>{c?<>
        <small>{c.kind==='note'?'本地笔记 · 未核验':c.id+'　'+(c.version||c.year||'')}</small><h3>{c.title}</h3>
        <p>{c.summary}</p>{c.match_terms?.length>0&&<small>匹配词 · {c.match_terms.slice(0,7).join(' / ')}</small>}<h4>适用条件</h4><p>{c.scope}</p>
        <div className="ct-info"><b>参数与操作</b><p>{c.parameters}</p></div>
        <PaperEvidence card={c} library={data?.library} local={notes}/><h4>解读限制</h4><p>{c.limitations}</p>
        <footer>{c.kind==='curated'&&<a href={c.url} rel="noreferrer" target="_blank">{c.source} ↗</a>}<small>{c.locator}</small></footer>
      </>:<p>未命中相关卡片，请换用关键词或其他主题。</p>}</article>
    </div></div>
  </Modal>
}

export function Omics({onClose,onMethods}){
  const [files,select]=useState([])
  const [data,set]=useState(null)
  const [busy,wait]=useState(false)
  const [copied,copy]=useState(false)
  const [error,fail]=useState('')
  const input=useRef(null),ctrl=useRef(null)
  useEffect(()=>()=>ctrl.current?.abort(),[])
  function accept(newFiles) {
    if(busy)return
    set(null);fail('');copy(false)
    if(newFiles.length>2 || newFiles.some(f=>!f.size||f.size>512*1024*1024||!/[.](h5|h5ad|tsv|csv|txt)$/i.test(f.name))) {
      fail('请选择 1 至 2 个 H5、H5AD 或文本表格文件，单份上限 512 MiB。');return
    }
    select(newFiles)
  }
  async function run(){
    wait(true);fail('');ctrl.current=new AbortController()
    try { set(await api.probeOmics(files,ctrl.current.signal)) }
    catch(e){if(e.name!=='AbortError')fail(e.message)}
    finally{wait(false)}
  }
  return <Modal title="多组学分析" className="celltools omics-modal" onClose={onClose}>
    <div className="studio-intro"><div><span><Layers size={15}/> 数据结构与配对检查</span><h3>核对模态、坐标和样本质量</h3></div><Motif/></div>
    <div className="omics-content">
      <section><div className="ct-title"><span>01</span> 输入数据</div>
        <button className="omics-drop" disabled={busy} onClick={()=>input.current.click()} onDragOver={e=>e.preventDefault()} onDrop={e=>{e.preventDefault();accept([...files,...e.dataTransfer.files])}}>
          <UploadCloud size={26}/>选择或拖入数据文件<small>最多两份 · 单文件上限 512 MiB</small></button>
        <input type="file" ref={input} aria-label="添加多组学文件" hidden multiple accept=".h5,.h5ad,.csv,.tsv,.txt" onChange={e=>{accept([...files,...e.target.files]);e.target.value=''}}/>
        {files.map((f,i)=><div key={i} className="om-file"><FileText size={16}/><span>{f.name}</span><button className="icon-button" aria-label={'移除 '+f.name} disabled={busy} onClick={()=>accept(files.filter(x=>x!==f))}><X size={15}/></button></div>)}
        <button disabled={busy||!files.length} className="button primary" onClick={run}>{busy?'本地核验中…':'开始本地预检'}<ArrowRight size={15}/></button>
        <p className="ct-info">仅在本机分析，完成后清理临时副本。不会生成正式 RNA 任务或把矩阵发给模型。</p>
        {error&&<p role="alert" className="ct-warn">{error}</p>}
      </section><section>
      {busy?<><div className="ct-loading"/>正在读取特征、样本及矩阵结构…</>:data?<>
        <div className="ct-title"><span>02</span>{data.modality}</div><p>{data.summary}</p><OmicsAnalysis files={files} report={data} key={files.map(f=>f.name+f.size).join("-")}/>
        <div className="om-metrics">{data.metrics.map((m,i)=><div key={i}><small>{m.label}</small><strong>{m.value}</strong></div>)}</div>
        {data.checks.map((item,i)=><div key={i} className={'om-check '+item.status}>{item.status==='pass'?<CheckCircle2 size={16}/>:<CircleAlert size={16}/>}<div><b>{item.title}</b><p>{item.detail}</p></div></div>)}
        <h4>后续建议</h4>{data.next.map((v,i)=><p key={i}>{v}</p>)}
        <div className="atlas-tags">{data.methods.map(k=><button key={k} onClick={()=>onMethods(k)}>{topics[k]||k}方法 ↗</button>)}</div>
        <button className="text-button" onClick={()=>navigator.clipboard.writeText(JSON.stringify(data,null,2)).then(()=>copy(true)).catch(()=>fail('无法访问本地剪贴板。'))}>{copied?'摘要已复制':'复制预检摘要'}</button>
      </>:<><div className="ct-title"><span>02</span> 支持的数据组合</div>
        {[['multiome','RNA + ATAC','10x 多模态 H5 或两份 H5，核对特征类型与条码交集。'],['cite','CITE-seq','识别转录本与抗体标签，核对共同观测。'],['spatial','空间转录组','空间 H5AD，或 Visium 坐标表与配套 H5。'],['proteomics','蛋白质组','CSV、TSV 或 TXT 定量矩阵，检查样本缺失和数值覆盖。']].map(([k,t,d])=><button className="om-example" key={k} onClick={()=>onMethods(k)}><b>{t}</b><p>{d}</p><BookOpen size={16}/></button>)}
        <p className="ct-info">先进行预检，再按数据类型选择联合降维、空间邻域或差异蛋白分析。专业引擎需要对应的本机依赖。</p></>}
      </section>
    </div>
  </Modal>
}
