import React,{useState} from 'react'
import {ArrowLeft,ArrowUpRight,Boxes,ChevronRight,GitFork,Network,Search} from 'lucide-react'
import './Subclusters.css'

const n=v=>v.toLocaleString('zh-CN')
const date=v=>v?new Date(v).toLocaleString('zh-CN',{month:'2-digit',day:'2-digit',hour:'2-digit',minute:'2-digit'}):''
const code=id=>id.slice(0,8)
const marker=g=>g.detection_markers||g.markers||''
const normalized=s=>s?.toLowerCase().replace(/\s+/g,'')
const familyKey=ids=>[...ids].sort().join('|')

// A subcluster number is meaningful only inside its source job. Derive the
// menu from verified catalogue entries, never from old result thumbnails.
export function subclusterBatches(cat){
  const jobs=new Map(cat?.jobs.map(row=>[row.id,row]))
  const batches=new Map()
  for(const g of cat?.groups||[]){
    if(!g.subset_job)continue
    const id=g.subset_job
    if(!batches.has(id)){
      const job=jobs.get(id)
      const parents=g.parent_ids||job?.groups?.map(p=>p.id)||[]
      const names=g.parent_names||job?.groups?.map(p=>p.name)||[]
      const upstream=[...new Set(parents.map(pid=>cat.groups.find(p=>p.id===pid)?.subset_job).filter(Boolean))]
      const family=parents.length?familyKey(parents):id
      const label=(names.join(' + ')||g.name.replace(/\s*·\s*亚簇\s*\d+$/,''))+(upstream.length?'（源 '+upstream.map(code).join(' / ')+'）':'')
      batches.set(id,{id,family,label,parents,names,groups:[],total:0,
        at:g.created_at||job?.created_at,resolution:g.resolution??job?.params?.resolution})
    }
    const batch=batches.get(id)
    batch.groups.push(g)
    batch.total+=g.n_cells
  }
  for(const b of batches.values())b.groups.sort((x,y)=>Number(x.subcluster)-Number(y.subcluster))
  return [...batches.values()].sort((a,b)=>String(b.at).localeCompare(String(a.at)))
}

export function subclusterContext(cat,input){
  const ids=input.groups||[]
  const selected=ids.map(id=>cat.groups.find(g=>g.id===id))
  const derived=selected.filter(g=>g?.subset_job)
  if(!input.subset_mode&&!input.subset_job&&!derived.length){
    if(ids.some((id,i)=>id&&!selected[i]))return {source:null,ids:[],warning:'选群已失效，请重新选择。'}
    return {source:null,ids}
  }
  const batches=subclusterBatches(cat)
  const origin=input.subset_job||derived[0]?.subset_job
  let batch=origin?batches.find(b=>b.id===origin):null
  if(origin&&!batch || derived.some(g=>g.subset_job!==origin) || derived.length&&derived.length!==ids.length){
    return {source:{},ids:[],warning:'该选群的来源版本不一致或已经失效，请重新选择同一版亚簇。'}
  }
  let matched=batches
  if(input.parent_name){
    const exact=batches.filter(b=>normalized(b.names.join(' / '))===normalized(input.parent_name))
    matched=exact.length?exact:batches.filter(b=>b.names.some(s=>normalized(s)===normalized(input.parent_name)))
  }else if(!batch&&ids.length)matched=batches.filter(b=>b.parents.includes(ids[0]))
  if(!origin&&input.warnings?.length){
    if(!input.parent_name)matched=[]
    else matched=matched.filter(b=>normalized(b.names.join(' / '))===normalized(input.parent_name))
  }
  const family=batch?.family||(matched.length&&new Set(matched.map(b=>b.family)).size===1?matched[0].family:'')
  if(!batch&&matched.length===1&&!input.warnings?.length)batch=matched[0]
  return {source:{family,id:batch?.id||''},ids:derived.map(g=>g.id),
    warning:!batch&&!matched.length&&!input.warnings?.length&&input.parent_name?input.parent_name+' 暂无可用的重聚类结果。请先核对母群和版本。':''}
}

const versionLabel=b=>[date(b.at),'分辨率 '+(b.resolution??'—'),b.groups.length+' 个亚簇',code(b.id)].join(' · ')

export function BatchSelector({batches,source,batch,onSelect,onParent,onCreate}){
  const families=[...new Map(batches.map(b=>[b.family,b.label])).entries()]
  const versions=batches.filter(b=>b.family===source.family)
  if(!batches.length)return <div className="sub-empty">
    <p>本次注释下还没有可用亚簇。选择母群并运行重聚类后，可在这里查看亚簇和比较差异。</p>
    <button type="button" className="button small" onClick={onCreate}><Boxes size={14}/>去选母群重聚类</button>
  </div>
  return <section className="sub-source" aria-label="亚簇来源">
    <label>母群<select aria-label="亚簇母群" value={source.family||''} onChange={e=>{
      const family=e.target.value
      const found=batches.filter(b=>b.family===family)
      onSelect({family,id:found.length===1?found[0].id:''})
    }}>
      <option value="">选择重聚类母群</option>
      {families.map(([id,name])=><option key={id} value={id}>{name}</option>)}
    </select></label>
    <label>重聚类版本<select aria-label="重聚类版本" disabled={!versions.length} value={source.id||''} onChange={e=>onSelect({...source,id:e.target.value})}>
      <option value="">{!versions.length?'先选择母群':'请选择一版结果'}</option>
      {versions.map(b=><option key={b.id} value={b.id}>{versionLabel(b)}</option>)}
    </select></label>
    {batch?.parents.length>0&&<button className="text-button" type="button" onClick={()=>onParent(batch)}><ArrowLeft size={13}/>返回母群</button>}
    {!batch&&versions.length>1&&<small>这个母群有 {versions.length} 次重聚类。不同版本的亚簇编号不能直接对应，请先选择版本。</small>}
  </section>
}

export function RelatedBatches({batches,active,onUse,onChoose,onFocus,onOpen}){
  const [selected,pick]=useState('')
  const batch=batches.find(b=>b.id===selected)||batches[0]
  if(!batch)return null
  return <section className="sub-related" aria-label={active?'下一级亚簇':'关联亚簇'}>
    <div className="sub-cap">
      <strong><GitFork size={14}/>{active?'下一级亚簇':'关联亚簇'}</strong>
      <select aria-label="关联的重聚类版本" value={batch.id} onChange={e=>pick(e.target.value)}>
        {batches.map(b=><option key={b.id} value={b.id}>{b.label} · {versionLabel(b)}</option>)}
      </select>
      <button className="text-button" type="button" onClick={()=>onUse(batch)}>进入这版亚簇<ChevronRight size={14}/></button>
    </div>
    <SubclusterList key={batch.id} batch={batch} onChoose={onChoose} onFocus={onFocus} onOpen={onOpen}/>
  </section>
}

export function SubclusterList({batch,selected=[],onChoose,onFocus,onOpen,onUse,counts}){
  const [text,search]=useState('')
  const items=batch.groups.filter(g=>('亚簇 '+g.subcluster+' '+marker(g)).toLowerCase().includes(text.trim().toLowerCase()))
  return <section className="sub-list" aria-label="重聚类亚簇明细">
    <div className="sub-overview">
      <strong>{batch.groups.length} 个亚簇 · {n(batch.total)} 个细胞</strong>
      {batch.groups.length>5&&<label className="sub-search"><Search size={13}/><input type="search" placeholder="亚簇编号或基因" aria-label="检索亚簇" value={text} onChange={e=>search(e.target.value)}/></label>}
      {onOpen&&<button type="button" className="text-button" onClick={()=>onOpen(batch.id)}>看重聚类图<ArrowUpRight size={13}/></button>}
      {onUse&&<button type="button" className="button small" onClick={()=>onUse(batch)}>进入这版亚簇<ChevronRight size={14}/></button>}
    </div>
    <div className="sub-rows" role="group" aria-label="选择亚簇 A 和 B">
      {items.map(g=>{
        const side=selected.indexOf(g.id)
        const label='亚簇 '+g.subcluster
        const ab=g.parent_counts?.length===2?g.parent_counts:counts?.get(String(g.subcluster))
        const composition=g.n_samples>0&&Number.isFinite(g.sample_top_fraction)
          ?g.n_samples===1?'单一样本':g.n_samples+' 个样本 · 最高占比 '+(g.sample_top_fraction*100).toFixed(1)+'%':''
        return <div key={g.id} className="sub-row" data-side={side}>
          <span className="sub-index"><b>{label}</b><small>{n(g.n_cells)} 个</small></span>
          <div className="sub-gene">{marker(g)||'暂无标记基因'}
            {(ab||composition)&&<small>{[ab?'来源 A '+n(ab[0])+' · B '+n(ab[1]):'',composition].filter(Boolean).join('　')}</small>}
            {g.source_counts&&<details>
              <summary>来自 {Object.keys(g.source_counts).length} 个原始簇</summary>
              {Object.entries(g.source_counts).map(([cid,total])=><span key={cid}>簇 {cid}　{n(total)} 个</span>)}
            </details>}
          </div>
          <div className="sub-buttons">
            {['A','B'].map((name,i)=><button key={name} type="button" aria-label={label+' 选作 '+name} title={label+' 选作 '+name}
              className={'sub-side side-'+name} disabled={side===1-i} aria-pressed={side===i} onClick={()=>onChoose(g,i)}>{name}</button>)}
            <button type="button" aria-label={label+' 拟时序'} onClick={()=>onChoose(g,'dpt')}>拟时序</button>
            <button type="button" aria-label={label+' 再聚类'} onClick={()=>onChoose(g,'subcluster')}>再聚类</button>
            <button type="button" aria-label={label+' 对外互作'} title="此亚簇与其他细胞类型互作" onClick={()=>onFocus(g)}><Network size={13}/>互作</button>
          </div>
        </div>
      })}
      {!items.length&&<small>没有匹配的亚簇，请更换编号或基因。</small>}
    </div>
    <small className="sub-note">基因按检出率差排序，仅供复核。选择 A、B 比较同一版亚簇，也可单独选择拟时序或再聚类。</small>
  </section>
}

