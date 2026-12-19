import React, {useState} from 'react'
import {ArrowRight, Check, ChevronRight, CircleDot, Grid3X3, Network, Play, Search, SlidersHorizontal, Waypoints} from 'lucide-react'
import './atlas.css'
import {StatPlan} from './Statistics'

const shades=['#04a990','#458bfa','#aa78f2','#ec8e4d','#159ebc','#ef6696','#76a039','#92624b']
const paint=i=>shades[i%shades.length]
const modes={all:'全体网络',focus:'焦点群与其他群',multi:'自选多群'}
const levels={type:'细胞类型',cluster:'Leiden 簇',subtype:'人工亚型',derived:'重聚类亚簇'}
const num=n=>n.toLocaleString('zh-CN')
const short=v=>v.length>18?v.slice(0,16)+'…':v
const duration=s=>new Date(s).toLocaleString('zh-CN',{month:'numeric',day:'numeric',hour:'2-digit',minute:'2-digit'})
const common=(a,b)=>a.id===b.id || (!(a.subset_job && a.subset_job===b.subset_job) && a.clusters.some(c=>b.clusters.includes(c)))
const prefix=g=>g.kind==='derived'?duration(g.created_at)+' · '+g.subset_job.slice(0,5)+' · ':''
const titles={type:'含候选在内的已命名类型',cluster:'含未知类型的全部原始簇',subtype:'已命名的人工亚型',derived:'复用已完成的重聚类'}

export function AtlasPlan({cat,initial,onStart,busy,sending,showActive,Methods}) {
  const rows=cat.groups
  const byId=id=>rows.find(g=>g.id===id)
  const scope0=initial?.scope || 'all'
  const selected=initial?.groups||[]
  const standard=rows.some(g=>g.kind==='type')?'type':'cluster'
  const first=scope0==='focus'?byId(selected[0]):null
  const [scope,setScope]=useState(scope0)
  const [level,setLevel]=useState(byId(selected[first?1:0])?.kind || standard)
  const [focus,setFocus]=useState(first?.id || '')
  const [ids,setIds]=useState(first?selected.slice(1):selected)
  const [query,search]=useState('')
  const [params,change]=useState(Object.fromEntries(['min_pct','lr_min_cells','lr_top','lr_self','lr_engine','lr_perms','seed','fdr'].map(k=>[k,initial?.params?.[k]??cat.fields[k][1]])))
  const pick=(k,v)=>change(p=>({...p,[k]:v}))
  const root=scope==='focus'?byId(focus):null
  const choices=rows.filter(g=>g.kind===level)
  const pool=choices.filter(g=>!root || !common(root,g))
  const chosen=scope==='all'?choices:ids.map(byId).filter(Boolean)
  const list=root?[root,...chosen]:chosen
  const eligible=list.filter(g=>g.n_cells>=params.lr_min_cells)
  const repeated=list.some((g,i)=>list.slice(0,i).some(h=>common(h,g)))
  const n=eligible.length
  const total=rows.filter(g=>g.kind==='cluster').reduce((a,g)=>a+g.n_cells,0)
  const cellCount=eligible.reduce((a,g)=>a+g.n_cells,0)
  const directions=Math.max(0,(n-1)*(scope==='focus'?2:n)+(params.lr_self?(scope==='focus'?1:n):0))
  const effective=Object.entries(params).filter(([k])=>+params.lr_engine>0||!['lr_engine','lr_perms','seed','fdr'].includes(k))
  const valid=effective.every(([k,v])=>v!=='' && +v>=cat.fields[k][2] && +v<=cat.fields[k][3] && (['min_pct','fdr'].includes(k)||Number.isInteger(+v)))
  const issue=!valid?'请核对阈值范围。':scope==='focus'&&!root?'请选择一个焦点群。':
    root && root.n_cells<params.lr_min_cells?'焦点群低于最低细胞数。':repeated?'发现可能重叠的母群和亚簇，请调整选择。':
    +params.lr_engine===3&&+params.lr_perms*Math.max(n/6000,cellCount/4000000)>1?'超出 CellChat 桌面计算预算，请降低置换次数或缩小范围。':
    n<2?'请保留至少两个达到最低细胞数的群。':n>40?'一次最多纳入 40 群，请使用自选模式。':''
  function useMode(mode){
    setScope(mode); search(''); setFocus('')
    const next=level==='derived' ? standard : level
    setLevel(next)
    setIds(mode==='multi'?[]:rows.filter(g=>g.kind===next).map(g=>g.id))
  }
  function chooseRoot(value){
    const g=byId(value)
    setFocus(value); search('')
    const l=level==='derived'?standard:level
    setLevel(l);setIds(rows.filter(x=>x.kind===l && g && !common(x,g)).map(x=>x.id))
  }
  function changeLevel(l){
    setLevel(l);search('')
    if (scope==='focus') setIds(rows.filter(g=>g.kind===l && root && !common(root,g)).map(g=>g.id))
  }
  function toggle(g) {
    if(scope==='all') {setScope('multi');setIds(choices.filter(x=>x.id!==g.id).map(x=>x.id))}
    else setIds(prev=>prev.includes(g.id)?prev.filter(id=>id!==g.id):[...prev,g.id])
  }
  const shown=choices.filter(g=>[g.name,g.markers,g.label].join(' ').toLowerCase().includes(query.toLowerCase()))
  const subgroups=rows.filter(g=>g.kind==='derived')
  const hasCandidate=eligible.some(g=>g.source==='候选待核')
  return <>
    <div className="ct-plan atlas-plan"><div className="ct-core">
      <div className="atlas-tabs">{Object.entries(modes).map(([k,v],i)=>{const Icon=[Network,CircleDot,Waypoints][i];return <button key={k} aria-pressed={scope===k} onClick={()=>useMode(k)}><Icon size={18}/>{v}</button>})}</div>
      <div className="atlas-totals">
        {[['纳入群数',n],['纳入细胞',num(cellCount)],['未纳入细胞',repeated?'—':num(total-cellCount)],['待筛方向',directions]].map(([k,v])=><div key={k}><small>{k}</small><b>{v}</b></div>)}
      </div>
      {scope==='focus' && <div className="atlas-focus"><label>焦点群 · 将计算它与所选群的两个方向
        <select value={focus} onChange={e=>chooseRoot(e.target.value)} aria-label="焦点群">
        <option value="">选择一个细胞类型、亚簇或原始簇</option>
        {['derived','type','subtype','cluster'].map(k=><optgroup key={k} label={levels[k]}>{rows.filter(g=>g.kind===k).map(g=><option value={g.id} key={g.id}>{prefix(g)+g.name} · {num(g.n_cells)}</option>)}</optgroup>)}</select></label>
        <small>{root?.markers?'亚簇检出率差靠前的基因 · '+root.markers:subgroups.length?'选取亚簇后，自动排除包含它的母群。':'在常规分析中先做一次亚群重聚类，生成可选亚簇。'}</small>
      </div>}
      {Boolean(cat.unavailable?.length) && <p className="ct-warn">部分亚簇记录未通过文件核验，请查看结果记录。</p>}
      {initial?.warnings?.length>0 && <div className="ct-info">{initial.warnings.join(' ')}</div>}
      <div className="ct-title"><span>01</span>{scope==='focus'?'比较对象':'分组层级'}<small>{titles[level]}</small></div>
      <div className="atlas-controls"><select value={level} aria-label="分组层级" onChange={e=>changeLevel(e.target.value)}>{Object.keys(levels).map(k=><option key={k} value={k} disabled={!rows.some(g=>g.kind===k)||scope==='all'&&k==='derived'}>{levels[k]}</option>)}</select>
        <label className="ct-search"><Search size={15}/><input placeholder="查找细胞群或亚簇标记" value={query} onChange={e=>search(e.target.value)}/></label>
        <button className="text-button" disabled={level==='derived'} onClick={()=>{if(scope==='all')return;setIds(pool.map(g=>g.id))}}>全选本层</button>
        <button className="text-button" onClick={()=>{if(scope==='all')setScope('multi');setIds([])}}>清空</button>
      </div>
      <div className="atlas-options">{shown.map(g=>{
        const picked=chosen.some(x=>x.id===g.id)
        const conflict=Boolean(root&&common(root,g))||(!picked&&chosen.some(x=>common(x,g)))
        return <button key={g.id} disabled={conflict} aria-pressed={picked} onClick={()=>toggle(g)} title={prefix(g)+g.name+' · '+(g.markers||'原始簇 '+g.clusters.join(', '))}>
          <i>{picked&&<Check size={13}/>}</i><span>{g.name}<small>{conflict?'与已选对象重叠':g.n_cells<params.lr_min_cells?'低于阈值，将跳过':prefix(g)+(g.label||g.source)}</small></span><b>{num(g.n_cells)}</b>
        </button>})}{!shown.length&&<small>没有匹配项。</small>}</div>
      {scope!=='all' && <div className="atlas-tags">{chosen.map(g=><button key={g.id} onClick={()=>toggle(g)} title={prefix(g)+g.name}>{short(g.name)} ×</button>)}</div>}
      <div className="ct-title"><span>02</span> 双侧筛选与展示 <small>人类 · connectomeDB2020</small></div>
      <div className="ct-fields">{['min_pct','lr_min_cells','lr_top'].map(k=>{
        const [label,,min,max,step]=cat.fields[k];return <label key={k}>{label}<input type="number" value={params[k]} min={min} max={max} step={step} onChange={e=>pick(k,e.target.value)}/><small>{min} 至 {max}</small></label>})}</div>
      <label className="ct-notes"><input type="checkbox" checked={!!params.lr_self} onChange={e=>pick('lr_self',+e.target.checked)}/>包含{scope==='focus'?'焦点群':'各群'}内部的配体受体共表达</label>
      <StatPlan params={params} pick={pick} cat={cat} count={n} cells={cellCount}/>
      <p className="ct-info">{hasCandidate?'含未确认的候选标签，建议先核查注释。':''}检出比例同时约束发送群的配体和接收群的受体。图中仅展示每方向排名靠前的配对，完整明细可导出。共表达不能证明信号传递。</p>
    </div><Methods tools={atlasTools}/></div>
    <div className="ct-footer"><small role="status">{issue||'筛查 '+directions+' 个方向 · 原始聚类保持不变'}</small>{busy?<button className="button primary" onClick={showActive}>查看运行进度</button>:
      <button className="button primary" disabled={!!issue||sending} onClick={()=>onStart({binding:cat.binding,groups:list.map(g=>g.id),tools:atlasTools,scope,params:Object.fromEntries(effective.map(([k,v])=>[k,Number(v)]))})}><Play size={14}/>确认并构建网络</button>}</div>
  </>
}
const atlasTools=['lr']

function CurvePlot({nodes,edges,metric,focus,choose,edge,inspect}) {
  const max=Math.max(1,...edges.map(e=>e[metric]))
  const maxN=Math.max(...nodes.map(n=>n.n_cells))
  const pts=nodes.map((n,i)=>{
    const a=i*Math.PI*2/nodes.length-Math.PI/2
    return {...n,x:325+186*Math.cos(a),y:222+154*Math.sin(a),r:(nodes.length>18?4:8)+Math.sqrt(n.n_cells/maxN)*(nodes.length>18?6:11)}
  })
  return <svg className="atlas-plot" viewBox="0 0 650 444" aria-label="有向互作网络图">
    <defs>{pts.map(n=><marker key={n.id} id={'end'+n.id} viewBox="0 0 10 10" refX={9} refY={5} markerUnits="userSpaceOnUse" markerWidth={9} markerHeight={9} orient="auto-start-reverse"><path d="M0 0 L10 5 L0 10 Z" fill={paint(n.id)}/></marker>)}</defs>
    <ellipse cx={325} cy={222} rx={186} ry={154} fill="#f6fafc" stroke="#d4e1e8" strokeDasharray="3,5"/>
    {edges.filter(e=>e.count).map(e=>{
      const a=pts[e.source],b=pts[e.target],dx=b.x-a.x,dy=b.y-a.y
      const cx=(a.x+b.x)/2-dy*.14,cy=(a.y+b.y)/2+dx*.14
      const l=Math.max(1,Math.hypot(cx-b.x,cy-b.y))
      const path=a===b?'M '+a.x+' '+(a.y-a.r)+' c -35 -32 42 -34 12 0':'M '+a.x+' '+a.y+' Q '+cx+' '+cy+' '+(b.x+(cx-b.x)*(b.r+4)/l)+' '+(b.y+(cy-b.y)*(b.r+4)/l)
      const hot=e===edge
      return <g key={e.source+'-'+e.target} onClick={()=>inspect(e)} className="atlas-edge">
        <title>{a.name+' → '+b.name+' · '+e.count+' 对'}</title>
        <path d={path} stroke={paint(a.id)} strokeWidth={(hot?2.2:.7)+3.2*Math.sqrt(e[metric]/max)} opacity={hot?1:edges.length>60?.22:.48} markerEnd={'url(#end'+a.id+')'}/>
        <path d={path} stroke="transparent" strokeWidth="9"/>
      </g>})}
    {pts.map((n,i)=>{
      const side=n.x<302?-1:n.x>348?1:0
      const label=nodes.length>15?String(i+1):short(n.name)
      const select=()=>choose(focus===i?'':String(i))
      const x=n.x+side*(n.r+8),y=n.y+(side?5:n.y<220?-n.r-10:n.r+20)
      return <g key={i} className="atlas-node" role="button" tabIndex={0} aria-label={'聚焦 '+n.name} onClick={select} onKeyDown={e=>{if(e.key==='Enter')select()}}>
        <title>{n.name+' · '+num(n.n_cells)+' 个细胞'}</title>
        <circle cx={n.x} cy={n.y} r={n.r+4} fill="#fff" stroke={paint(i)} strokeWidth={focus===i?3:1}/>
        <circle cx={n.x} cy={n.y} r={n.r} fill={paint(i)} />
        <text textAnchor={side<0?'end':side?'start':'middle'} x={x} y={y} fontSize={nodes.length>15?11:13} fontWeight={600} fill="#243f56">{label}</text>
      </g>})}
  </svg>
}

export function AtlasView({result}) {
  const {nodes,edges}=result.network
  const [tested,setTested]=useState(false)
  const signals=result.statistics?.signals||[]
  const links=tested?signals:edges
  const [metric,setMetric]=useState('count')
  const [focus,choose]=useState('')
  const [selected,inspect]=useState(null)
  const [view,setView]=useState(nodes.length>14?'matrix':'ring')
  const [direction,orient]=useState('both')
  const [min,cut]=useState(0)
  const active=focus===''?-1:Number(focus)
  const visible=links.filter(e=>e.count>=min&&(active<0||direction!=='in'&&active===e.source||direction!=='out'&&active===e.target)).sort((a,b)=>b[metric]-a[metric])
  const edge=visible.includes(selected)?selected:visible[0]
  const max=Math.max(1,...visible.map(e=>e[metric]))
  const matrix=new Map(visible.map(e=>[e.source+'-'+e.target,e]))
  const val=e=>metric==='score'?Number(e.score.toPrecision(4)):e.count
  const path=e=>nodes[e.source].name+' → '+nodes[e.target].name
  return <section className="atlas-view">
    <div className="atlas-filter">
      <div className="ct-switch">{[['ring','网络图',Network],['matrix','热图',Grid3X3]].map(([k,label,I])=><button key={k} className={view===k?'active':''} onClick={()=>setView(k)}><I size={14}/>{label}</button>)}</div>
      {signals.length>0&&<button className={'button small '+(tested?'primary':'')} aria-pressed={tested} onClick={()=>{setTested(!tested);setMetric('count');cut(0);inspect(null)}}>{tested?'通过校正的配对 ✓':'查看通过校正的配对'}</button>}
      <select disabled={tested} aria-label="边权重" value={metric} onChange={e=>setMetric(e.target.value)}><option value="count">{tested?"通过校正的配对":"候选对数"}</option><option value="score">共表达总分</option></select>
      <select aria-label="聚焦节点" value={focus} onChange={e=>choose(e.target.value)}><option value="">全部节点</option>{nodes.map(n=><option value={n.id} key={n.id}>{n.id+1} · {n.name}</option>)}</select>
      <select aria-label="方向" disabled={active<0} value={direction} onChange={e=>orient(e.target.value)}><option value="both">双向</option><option value="out">只看发出</option><option value="in">只看接收</option></select>
      <label>对数 ≥ <input aria-label="图上最少候选对数" type="number" min={0} value={min} onChange={e=>cut(Math.max(0,Number(e.target.value)))}/></label>
    </div>
    <div className="atlas-explore">
      <div className="atlas-panel">
        {view==='ring'?<CurvePlot nodes={nodes} edges={visible} metric={metric} focus={active} choose={choose} edge={edge} inspect={inspect}/>:
          <div className="atlas-matrix"><table><thead><tr><th>发送 ↓　接收 →</th>{nodes.map(n=><th title={n.name} key={n.id}>{n.id+1}</th>)}</tr></thead><tbody>
            {nodes.map(n=><tr key={n.id}><th title={n.name}>{n.id+1} · {short(n.name)}</th>{nodes.map(t=>{
              const e=matrix.get(n.id+'-'+t.id)
              return <td key={t.id}>{e?<button title={path(e)} className={e===edge?'active':''} onClick={()=>inspect(e)} style={{background:'rgba(8,125,118,'+(.06+.9*e[metric]/max)+')',color:e[metric]/max>.56?'white':'#123a4b'}}>{val(e)}</button>:'–'}</td>})}</tr>)}
          </tbody></table></div>}
        <small>{view==='ring'?'圆点大小表示群内细胞数，箭头颜色对应发送群。点击节点筛选，点击连线查配对。':'行发送，列接收。横线表示未检测该方向或被过滤，0 表示已检测但无候选。'} 当前 {visible.length} / {edges.length} 个方向。</small>
      </div>
      <div className="atlas-inspect">
        {!edge?<p>没有满足筛选条件的方向。</p>:<>
          <small>方向明细 · 按{tested?'通过校正的配对数':metric==='count'?'候选对数':'共表达总分'}排序</small>
          <select value={visible.indexOf(edge)} aria-label="查看方向明细" onChange={e=>inspect(visible[+e.target.value])}>{visible.map((e,i)=><option value={i} key={i}>{path(e)} · {val(e)}</option>)}</select>
          <div className="atlas-endpoints">{[edge.source,edge.target].map((id,i)=><React.Fragment key={i}>{i>0&&<ArrowRight size={18}/>}<div style={{borderColor:paint(id)}}><b>{nodes[id].name}</b><small>{num(nodes[id].n_cells)} 个细胞</small></div></React.Fragment>)}</div>
          {tested?<><div className="atlas-sum"><b>{num(edge.count)}</b> 对通过 BH 校正</div><p>{result.statistics.engine} · 只显示校正后的计数。逐对统计量和 P 值请查看上方统计明细或下载 lr_stats.csv。</p></>:<>
          <div className="atlas-sum"><b>{num(edge.count)}</b> 对候选　<b>{Number(edge.score.toPrecision(5))}</b> 总分</div>
          <div className="atlas-ligands"><div><span>配体</span><span>受体</span><span>分数</span></div>
          {edge.top.map(([l,r,s],i)=><div key={i} style={{'--fill':(100*s/(edge.top[0][2]||1))+'%'}}><b>{l}</b><b>{r}</b><span>{Number(s.toPrecision(4))}</span></div>)}</div>
          <small>分数按两端平均表达的几何均值计算。仅供探索，完整配对可从 lr.csv 下载。</small></>}
        </>}
      </div>
    </div>
  </section>
}
