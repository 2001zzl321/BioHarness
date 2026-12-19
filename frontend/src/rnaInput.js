// Relative paths are the only sample hints available to a browser file picker.
// Keep the source labels for display even if the user edits their sample ID.
const MiB = 1024 * 1024
export const MAX_SAMPLES = 48
export const MAX_FILES = 192
const FILE_LIMIT = 512 * MiB
const matrixLimit = {h5:280,matrix:200,features:25,barcodes:15}
const fileLabels = {h5:'10x H5',matrix:'MEX 矩阵',features:'基因表',barcodes:'条码表'}
const REQUEST_LIMIT = 1023 * MiB // Leave room for the multipart envelope.
const genericH5 = /^(?:filtered|raw)_(?:gene|feature)_bc_(?:matrix|matrices)(?:_h5)?$/i
const mex = {matrix:'matrix.mtx',features:'features.tsv',barcodes:'barcodes.tsv'}
const fold = text => text.trim().toLowerCase()
export const initialInput = () => ({groups:[],notes:[],ignored:[],serial:0})

function classify({file,path}) {
  path=(path||file.name).replaceAll('\\','/')
  const parts=path.split('/'), name=parts.pop(), folder=parts.join('/')
  if(parts.some(part=>part.startsWith('.')||part==='__MACOSX') || name.startsWith('.')) return null
  const parent=parts.at(-1)||''
  // Cell Ranger commonly writes both raw and filtered outputs under
  // sample/outs/. Give them the same ID so both are never merged by accident.
  const sampleParts=parts.slice()
  if(sampleParts.length>1&&genericH5.test(sampleParts.at(-1)))sampleParts.pop()
  if(sampleParts.length>1&&/^outs$/i.test(sampleParts.at(-1)))sampleParts.pop()
  const id=sampleParts.at(-1)||''
  if(/\.h5$/i.test(name)){
    const stem=name.slice(0,-3)
    const label=genericH5.test(stem)&&parent?id:stem
    return {file,path,role:'h5',label,key:'h5/'+path,alias:label!==parent&&label!==stem}
  }
  const match=name.match(/^(.*?)(matrix\.mtx|(?:features|genes|barcodes)\.tsv)(?:\.gz)?$/i)
  if(match){
    const prefix=match[1].replace(/[_. -]+$/g,'')
    const role=/^matrix/i.test(match[2])?'matrix':/^barcodes/i.test(match[2])?'barcodes':'features'
    return {file,path,role,key:'mex/'+folder+'/'+prefix,label:prefix||id,alias:!prefix&&id!==parent}
  }
  return null
}

function context(entry){
  const name=entry.file.name
  return !name.startsWith('.')&&/\.(?:md|txt|csv|tsv|docx|xlsx|pdf)$/i.test(name)
}

// A second pick can fill missing roles, or create another complete sample.
// Never join two folders by basename or split a bag of unlabelled duplicates
// by upload order. An explicit "补文件" operation can bind loose sidecars.
export function addFiles(state,items,target=null){
  const groups=state.groups.slice(),notes=state.notes.slice(),ignored=[]
  let serial=state.serial
  const buckets=new Map()
  for(const item of items){
    const part=classify(item)
    if(!part){
      if(!target && !(item.path||'').includes('/')&&context(item)) notes.push(item)
      else ignored.push(item.path||item.file.name)
      continue
    }
    if(target && part.role==='h5') {ignored.push(part.path);continue}
    const key=part.role==='h5'?Symbol():fold(part.key)
    if(!buckets.has(key)) buckets.set(key,[])
    buckets.get(key).push(part)
  }
  const order = new Intl.Collator('zh-CN',{numeric:true,sensitivity:'base'})
  const incoming=[...buckets.values()].sort((a,b)=>order.compare(a[0].label,b[0].label))
  for(const entries of incoming){
    const first=entries[0],key=fold(first.key)
    const partial=groups.filter(g=>g.key===key && g.format==='MEX' &&
      g.entries.length<3 && !entries.some(part=>g.entries.some(e=>part.role===e.role)))
    const prior=target ? groups.find(g=>g.id===target) : partial.length===1?partial[0]:null
    if(prior){
      groups[groups.indexOf(prior)]={...prior,entries:prior.entries.concat(entries),alias:prior.alias||!!target}
      continue
    }
    const id=++serial
    groups.push({id,key,format:first.role==='h5'?'H5':'MEX',entries,enabled:true,
      name:first.label||'S'+String(id).padStart(2,'0'),original:first.label,
      alias:!first.label||first.alias})
  }
  return {groups,notes,ignored,serial}
}

function uploadPath(group,item){
  const name=group.name.trim()
  if(!group.alias && name===group.original)return item.path
  const leaf=item.role==='h5'?name+'.h5':mex[item.role]+(/\.gz$/i.test(item.path)?'.gz':'')
  return name+'/'+leaf
}

export function inspectInput(state,duplicates=new Map()){
  const active=state.groups.filter(g=>g.enabled)
  const bytes=items=>items.reduce((sum,x)=>sum+x.file.size,0)
  const problems=[],entries=[]
  const rows=state.groups.map(g=>{
    const errors=[],name=g.name.trim()
    if(!name || name==='.' || name==='..' || /[<>:"/\\|?*\x00-\x1F]/.test(name)||name.length>100)
      errors.push('请填写 1–100 字的样本名，避开路径分隔符和特殊字符。')
    if(/^[=+@-]/.test(name))errors.push('样本名不能以 =、+、-、@ 开头。')
    if(active.some(x=>x.id!==g.id && fold(x.name)===fold(g.name)))
      errors.push('样本名重复。若 H5 和三件套是同一文库，只选一份；不同文库请分别改名。')
    if(g.format==='MEX'){
      const sourceIds=new Set(g.entries.map(e=>fold(e.label)).filter(Boolean))
      if(sourceIds.size>1)errors.push('不同样本的部件不可混用，请核对文件名前缀。')
      const missing=[],extra=[]
      for(const [key,label] of Object.entries(mex)){
        const count=g.entries.filter(e=>e.role===key).length
        if(!count)missing.push(label)
        if(count>1)extra.push(label)
      }
      if(missing.length)errors.push('缺少 '+missing.join('、'))
      if(extra.length)errors.push('存在多个 '+extra.join('、')+'。请移除多余部件或分别选择每个样本文件夹。')
    }
    for(const part of g.entries){
      const max=matrixLimit[part.role]
      if(max && part.file.size>max*MiB) errors.push(fileLabels[part.role]+' 超过单样本 '+max+' MiB 上限。')
    }
    const repeated=duplicates.get(g.id)
    if(repeated)errors.push('与样本 '+repeated+' 的矩阵内容相同，请只保留一份。')
    const bundle=g.entries.map(item=>({file:item.file,path:uploadPath(g,item)}))
    if(g.enabled)entries.push(...bundle)
    return {...g,errors,bundle,size:bytes(g.entries)}
  })
  entries.push(...state.notes)
  if(!active.length)problems.push('请至少选择一个样本。')
  if(active.length>MAX_SAMPLES)problems.push('一次最多合并 '+MAX_SAMPLES+' 个样本，请取消部分勾选。')
  if(entries.length>MAX_FILES)problems.push('最多提交 '+MAX_FILES+' 个文件。')
  const paths=new Set()
  for(const e of entries){
    const path=e.path||e.file.name
    if(!e.file.size || e.file.size>FILE_LIMIT)problems.push(path+' 为空或超过 512 MiB。')
    if(path.length>250||path.split('/').length>16||path.split('/').some(s=>!s||s==='.'||s==='..')||/[<>:"\\|?*\x00-\x1F]/.test(path))
      problems.push(path+' 路径过长或不规范，请改短样本名或改选更深一层目录。')
    if(paths.has(fold(path)))problems.push('文件路径重复，请移除重复项或编辑样本名。')
    paths.add(fold(path))
  }
  const incomplete=rows.filter(g=>g.enabled&&g.errors.length)
  return {groups:rows,entries,count:active.length,size:bytes(entries),incomplete,problems:[...new Set(problems)],
    valid:!problems.length&&!incomplete.length}
}

// Restrict chunked reads to equal-sized matrices. Shared features.tsv and
// barcode lists are legitimate across samples. The server checks full hashes.
export function duplicateChecks(groups){
  const sizes=new Map()
  for(const group of groups){
    if(!group.enabled)continue
    const part=group.entries.find(e=>e.role==='matrix'||e.role==='h5')
    const file=part?.file
    if(!file || file.size>matrixLimit[part.role]*MiB || !file.size)continue
    if(!sizes.has(file.size))sizes.set(file.size,[])
    sizes.get(file.size).push({file,group})
  }
  return [...sizes.values()].filter(rows=>rows.length>1)
}
export async function compareMatrices(checks,signal){
  const duplicated=new Map()
  for(const bucket of checks){
    const seen=new Map()
    for(const {file,group} of bucket){
      const chunks=[]
      for(let pos=0;pos<file.size;pos+=4*MiB){
        signal?.throwIfAborted()
        const bytes=await file.slice(pos,pos+4*MiB).arrayBuffer()
        const hash=await crypto.subtle.digest('SHA-256',bytes)
        chunks.push(Array.from(new Uint8Array(hash)).join('.'))
      }
      const key=chunks.join('/')
      if(seen.has(key))duplicated.set(group.id,seen.get(key))
      else seen.set(key,group.name)
    }
  }
  return duplicated
}

export function uploadBatches(entries){
  let size=0
  const batches=[]
  for(const item of entries){
    if(!batches.length || size+item.file.size>REQUEST_LIMIT || batches.at(-1).length>=MAX_FILES){
      batches.push([]); size=0
    }
    batches.at(-1).push(item)
    size+=item.file.size
  }
  return batches
}

function send(entries,progress){
  return new Promise((resolve,reject)=>{
    const body=new FormData()
    for(const {file,path} of entries)body.append('files',file,path||file.name)
    body.append('paths',JSON.stringify(entries.map(e=>e.path||e.file.name)))
    const xhr=new XMLHttpRequest()
    xhr.open('POST','/api/uploads')
    xhr.responseType='json'
    xhr.upload.onprogress=e=>{if(e.lengthComputable&&e.total)progress(e.loaded/e.total)}
    xhr.onerror=()=>reject(new Error('无法连接本地分析服务，检查服务后重试。'))
    xhr.onabort=()=>reject(new Error('已中断文件传输。'))
    xhr.onload=()=>{
      const data=xhr.response
      if(xhr.status>=200&&xhr.status<300&&data?.files?.length===entries.length&&data.files.every(f=>f.id))
        resolve(data.files)
      else reject(new Error(typeof data?.detail==='string'?data.detail:'本地服务没有返回全部文件，请检查工作目录空间并重试。'))
    }
    xhr.send(body)
  })
}

export async function clearUploads(files){
  if(!files?.length)return true
  try {
    const response=await fetch('/api/uploads',{method:'DELETE',headers:{'Content-Type':'application/json'},
      body:JSON.stringify({files:files.map(row=>row.id)})})
    return response.ok
  } catch {return false}
}

export async function uploadRNA(entries,progress=()=>{}){
  const files=[],batches=uploadBatches(entries)
  const total=entries.reduce((s,e)=>s+e.file.size,0)
  let done=0
  try {
    for(const [i,batch] of batches.entries()){
      const size=batch.reduce((s,e)=>s+e.file.size,0)
      const report=fraction=>progress({part:i+1,parts:batches.length,bytes:done+Math.round(size*fraction),total,
        stage:fraction===1?'本机正在核验并保存文件':'传输至本机工作区'})
      report(0)
      const rows=await send(batch,report)
      files.push(...rows)
      done+=size
    }
    progress({bytes:total,total,stage:'文件已保存，正在创建任务'})
    return {files}
  } catch(exc) {
    if(!await clearUploads(files))throw new Error(exc.message+' 部分暂存副本未能清理。')
    throw exc
  }
}
