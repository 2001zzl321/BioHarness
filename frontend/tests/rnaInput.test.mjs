import test from 'node:test'
import assert from 'node:assert/strict'
import {
  addFiles, compareMatrices, duplicateChecks, initialInput, inspectInput, uploadBatches, uploadRNA
} from '../src/rnaInput.js'

function entry(path,content=path){
  return {path,file:new File([content],path.split('/').at(-1))}
}
function trio(folder='',prefix='',counts='counts'){
  return ['features.tsv.gz','barcodes.tsv.gz','matrix.mtx.gz'].map((leaf,i)=>entry(folder+prefix+leaf,i===2?counts:leaf))
}
function load(...entries){return addFiles(initialInput(),entries)}

test('nested GEO directories preserve labels, path ordering, companions and relative file names',()=>{
  const groups=load(...trio('GSE243526/3B3E9L/','','a'),...trio('GSE243526/3C7D1L/','','b'),entry('GSE243526/notes.xlsx'),entry('GSE243526/Thumbs.db'))
  const result=inspectInput(groups)
  assert.equal(result.valid,true)
  assert.deepEqual(result.groups.map(g=>g.name),['3B3E9L','3C7D1L'])
  assert.equal(result.entries.length,6)
  assert.equal(result.entries[2].path,'GSE243526/3B3E9L/matrix.mtx.gz')
  assert.equal(groups.ignored.length,2)
})
test('flat prefixed files and mixed H5 remain independent samples',()=>{
  const batch=load(entry('GSM1.genes.tsv'),entry('GSM1.matrix.mtx'),entry('GSM1.barcodes.tsv.gz'),
    ...trio('','GSM2_'),entry('GSM3/filtered_feature_bc_matrix.h5'),entry('GSM4.h5'))
  assert.deepEqual(batch.groups.map(g=>g.name),['GSM1','GSM2','GSM3','GSM4'])
  assert.equal(inspectInput(batch).valid,true)
})
test('repeated Add selects loose MEX trios without overwriting previous files',()=>{
  let s=load(...trio())
  s=addFiles(s,trio('','','zz'))
  const result=inspectInput(s)
  assert.equal(result.valid,true)
  assert.deepEqual(result.groups.map(g=>g.name),['S01','S02'])
  assert.deepEqual(result.entries.filter(e=>e.path.endsWith('.mtx.gz')).map(e=>e.path),['S01/matrix.mtx.gz','S02/matrix.mtx.gz'])
})
test('a missing component is associated only with its folder and prefix or explicit target',()=>{
  const a=trio('GSE/A/'),b=trio('GSE/B/','','a')
  let s=load(a[0],a[1],b[2])
  assert.equal(inspectInput(s).incomplete.length,2)
  assert.match(inspectInput(s).groups[0].errors[0],/matrix.mtx/)
  s=addFiles(s,[a[2]])
  const id=s.groups[1].id
  s=addFiles(s,[entry('barcodes.tsv'),entry('genes.tsv')],id)
  assert.equal(inspectInput(s).valid,true)
  assert.equal(inspectInput(s).entries.at(-1).path,'B/features.tsv')
})
test('nested conventional Cell Ranger folders use parent sample names',()=>{
  const result=inspectInput(load(...trio('sample1/filtered_feature_bc_matrix/'),...trio('sample2/filtered_feature_bc_matrix/','','x')))
  assert.equal(result.valid,true)
  assert.deepEqual(result.groups.map(g=>g.name),['sample1','sample2'])
  assert.equal(result.entries[0].path,'sample1/features.tsv.gz')
})
test('duplicate components are rejected until excluded or corrected',()=>{
  const s=load(...trio('A/'),entry('A/genes.tsv'),entry('B.h5'))
  assert.equal(inspectInput(s).valid,false)
  assert.match(inspectInput(s).groups[0].errors[0],/多个 features/)
  s.groups[0].enabled=false
  const result=inspectInput(s)
  assert.equal(result.valid,true)
  assert.equal(result.count,1)
  assert.equal(result.entries[0].path,'B.h5')
})
test('same sample with both MEX and H5 requires explicit resolution',()=>{
  const s=load(...trio('A/'),entry('A/filtered_feature_bc_matrix.h5'))
  assert.equal(inspectInput(s).valid,false)
  s.groups[1].name='B'
  assert.equal(inspectInput(s).valid,true)
  assert.equal(inspectInput(s).entries.at(-1).path,'B/B.h5')
})
test('same size different content is retained, duplicate matrices and only matrices rejected',async()=>{
  const s=load(...trio('sample1/','','a'),...trio('sample2/','','b'),...trio('sample3/','','a'))
  const check=await compareMatrices(duplicateChecks(s.groups))
  assert.equal(check.size,1)
  assert.equal(check.get(s.groups[2].id),'sample1')
  assert.equal(inspectInput(s,check).valid,false)
  s.groups[0].enabled=false
  assert.equal((await compareMatrices(duplicateChecks(s.groups))).size,0)
})
test('unsupported files remain local, explicitly selected context is included',()=>{
  const s=load(...trio(),entry('notes.txt'),entry('data.h5ad'),entry('GSE/docs.txt'),entry('GSE/.DS_Store'))
  assert.equal(s.ignored.length,3)
  assert.equal(s.notes.length,1)
  assert.equal(inspectInput(s).entries.length,4)
})
test('inputs obey size, count and path bounds',()=>{
  const s=load(...Array.from({length:49},(_,i)=>entry(i+'.h5')))
  assert.equal(inspectInput(s).valid,false)
  s.groups.pop()
  assert.equal(inspectInput(s).valid,true)
  assert.equal(inspectInput(load(entry('bad.h5',''))).valid,false)
  assert.equal(inspectInput(load(entry('../outside.h5'))).valid,false)
  assert.equal(inspectInput(load({file:{name:'A.h5',size:513*1024*1024},path:'A.h5'})).valid,false)
})
test('requests are split before multipart overhead can exceed 1 GiB',()=>{
  const batches=uploadBatches([512,512,1,510,1].map(n=>({file:{size:n*1024**2}})))
  assert.deepEqual(batches.map(b=>b.length),[1,3,1])
})
test('upload reports true multipart progress and propagates upload IDs and paths',async t=>{
  const oldXHR=globalThis.XMLHttpRequest
  t.after(()=>{globalThis.XMLHttpRequest=oldXHR})
  const updates=[]
  globalThis.XMLHttpRequest=class{
    upload={}
    open(method,url){assert.deepEqual([method,url],['POST','/api/uploads'])}
    send(body){
      assert.deepEqual(JSON.parse(body.get('paths')),['a/sample.h5'])
      assert.equal(body.getAll('files')[0].name,'a/sample.h5')
      this.upload.onprogress({lengthComputable:true,loaded:15,total:30})
      this.status=200;this.response={files:[{id:'a'}]};this.onload()
    }
  }
  const result=await uploadRNA([entry('a/sample.h5','1234')],x=>updates.push(x))
  assert.equal(result.files[0].id,'a')
  assert.deepEqual(updates.map(x=>x.bytes),[0,2,4])
})


test('matrix caps are applied by file role without reading oversized files',()=>{
  const sample=(name,mb)=>({file:{name,size:mb*1024**2},path:name})
  assert.equal(inspectInput(load(sample('A.h5',280))).valid,true)
  assert.match(inspectInput(load(sample('A.h5',281))).incomplete[0].errors[0],/280 MiB/)
  const sides=trio().slice(0,2)
  assert.equal(inspectInput(load(...sides,sample('matrix.mtx.gz',200))).valid,true)
  assert.match(inspectInput(load(...sides,sample('matrix.mtx.gz',201))).incomplete[0].errors[0],/200 MiB/)
})

test('Cell Ranger outs directories disambiguate different samples and flag multiple exports',()=>{
  const s=load(...trio('P1/outs/filtered_feature_bc_matrix/'),entry('P2/outs/filtered_feature_bc_matrix.h5'))
  const result=inspectInput(s)
  assert.deepEqual(result.groups.map(g=>g.name),['P1','P2'])
  assert.equal(result.entries.at(-1).path,'P2/P2.h5')
  assert.equal(result.valid,true)
  assert.equal(inspectInput(addFiles(s,[entry('P1/outs/raw_feature_bc_matrix.h5')])).valid,false)
})
test('explicit supplement refuses files labelled for another sample',()=>{
  const s=load(...trio('','GSM1_').slice(0,2))
  const result=inspectInput(addFiles(s,[entry('GSM2_matrix.mtx.gz')],s.groups[0].id))
  assert.equal(result.valid,false)
  assert.match(result.groups[0].errors[0],/不可混用/)
})
test('failure of a later batch releases only the earlier upload IDs',async t=>{
  const old={XMLHttpRequest:globalThis.XMLHttpRequest,fetch:globalThis.fetch,FormData:globalThis.FormData}
  t.after(()=>Object.assign(globalThis,old))
  let requests=0,cleaned
  globalThis.FormData=class{append(){}}
  globalThis.XMLHttpRequest=class{
    upload={}
    open(){}
    send(){
      ++requests
      this.status=requests===1?200:413
      this.response=requests===1?{files:[{id:'first'},{id:'second'},{id:'third'}]}:{detail:'第二批失败'}
      this.onload()
    }
  }
  globalThis.fetch=async(url,o)=>{cleaned=[url,o.method,JSON.parse(o.body)];return {ok:true}}
  const entries=[1,2,3,4].map(n=>({path:n+'.h5',file:{size:280*1024**2}}))
  await assert.rejects(uploadRNA(entries),/第二批失败/)
  assert.deepEqual(cleaned,['/api/uploads','DELETE',{files:['first','second','third']}])
})

test('one directory is naturally ordered independent of OS enumeration',()=>{
  const s=load(entry('P10.h5'),entry('P2.h5'),entry('P1.h5'))
  assert.deepEqual(s.groups.map(g=>g.name),['P1','P2','P10'])
})

test('spreadsheet-unsafe labels and oversized sidecars require correction',()=>{
  const s=load(...trio('A/'))
  s.groups[0].name='=BAD'
  assert.equal(inspectInput(s).valid,false)
  s.groups[0].name='A'
  s.groups[0].entries[0].file={size:26*1024**2}
  assert.match(inspectInput(s).incomplete[0].errors[0],/25 MiB/)
})
