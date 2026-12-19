const runPath = (id) => `/runs/${encodeURIComponent(id)}`

async function request(path, options = {}) {
  const { payload, ...init } = options
  if (payload !== undefined) {
    init.headers = { 'Content-Type': 'application/json', ...init.headers }
    init.body = JSON.stringify(payload)
  }
  const response = await fetch(`/api${path}`, init).catch((error) => {
    if (error.name === 'AbortError') throw error
    throw new Error('无法连接本地分析服务，请刷新连接后重试。')
  })
  const data = await response.json().catch(() => null)
  if (!response.ok || data === null) {
    const detail = data?.detail
    const text = typeof detail === 'string' ? detail : Array.isArray(detail)
      ? detail.map((entry) => entry.msg || entry.detail).filter(Boolean).join('。') : ''
    throw Object.assign(new Error(text || `本地服务没有返回可用结果（${response.status}）`), { status: response.status })
  }
  return data
}

const post = (path, payload) => request(path, { method: 'POST', payload })

export const api = {
  localModel: signal=>request('/models/local',{signal}),
  saveLocalModel: payload=>post('/models/local',payload),
  forgetModel: ()=>request('/models/local',{method:'DELETE'}),
  probeOmics: (files,signal) => {
    const body=new FormData()
    for(const file of files) body.append('files',file)
    return request('/omics/probe',{method:'POST',body,signal})
  },
  importPaper: file=>{
    const body=new FormData()
    body.append('file',file)
    return request('/methods/import',{method:'POST',body})
  },
  cohort: signal=>request('/cohort',{signal}),
  compareCohort: payload=>post('/cohort',payload),
  pseudobulk: (id,signal)=>request(runPath(id)+'/pseudobulk',{signal}),
  submitPseudobulk: (id,payload)=>post(runPath(id)+'/pseudobulk',payload),
  useResult: (id,payload)=>post(runPath(id)+'/task-plan/use-result',payload),
  taskControl: (id,payload)=>post(runPath(id)+'/task-plan/control',payload),
  taskPlan: (id,signal) => request(runPath(id)+'/task-plan',{signal}),
  cellLatest: (id,signal) => request(runPath(id)+'/tools/latest',{signal}),
  cellOptions: (id, signal) => request(`${runPath(id)}/tools`, { signal }),
  cellSubmit: (id, payload) => post(`${runPath(id)}/tools`, payload),
  cellStatus: (id, job) => request(`${runPath(id)}/tools/${job}`),
  cellCancel: (id, job) => post(`${runPath(id)}/tools/${job}/cancel`, {}),
  cellReview: (id, job, payload) => request(`${runPath(id)}/tools/${job}/review`, payload ? {method:'POST',payload} : {}),
  methods: (q, tools, notes, signal) => request('/methods?' + new URLSearchParams({ q, tools: tools.join(','), notes }), { signal }),
  health: (signal) => request('/health', { signal }),
  runs: (signal) => request('/runs', { signal }),
  run: (id, signal) => request(runPath(id), { signal }),
  deleteRun: (id) => request(runPath(id), { method: 'DELETE' }),
  create: (payload) => post('/runs', payload),
  demo: () => post('/runs/demo', {}),
  action: (id, payload) => post(`${runPath(id)}/action`, payload),
  chat: (id, payload, signal) => request(`${runPath(id)}/chat`, { method: 'POST', payload, signal }),
  review: (id, payload) => post(`${runPath(id)}/review`, payload),
  checkModel: (payload, signal) => request('/models/check', { method: 'POST', payload, signal }),
  annotation: (id, signal) => request(`${runPath(id)}/annotation`, { signal }),
  prepareAnnotation: (id, payload, signal) => request(`${runPath(id)}/annotation/prepare`, { method: 'POST', payload, signal }),
  suggestAnnotations: (id, payload, signal) => request(`${runPath(id)}/annotation/suggest`, { method: 'POST', payload, signal }),
  saveAnnotations: (id, payload) => post(`${runPath(id)}/annotation/save`, payload),
  saveProgress: (id, payload) => post(`${runPath(id)}/annotation/progress`, payload),
  feedback: (signal) => request('/feedback', { signal }),
  sendFeedback: (payload) => post('/feedback', payload),
  approvePolicy: (id, note) => post(`/feedback/${encodeURIComponent(id)}/approve`, { note }),
  rollbackPolicy: (version) => post('/policy/rollback', { version }),
  upload: (entries) => {
    const body = new FormData()
    for (const { file, path } of entries) body.append('files', file, path || file.name)
    body.append('paths', JSON.stringify(entries.map(({ file, path }) => path || file.name)))
    return request('/uploads', { method: 'POST', body })
  },
}

export function artifactHref(runId, artifact) {
  if (typeof artifact.url === 'string' && artifact.url.startsWith('/api/')) return artifact.url
  const path = artifact.path || artifact.id || artifact.name
  return typeof path === 'string' && path ? `/api${runPath(runId)}/artifact?path=${encodeURIComponent(path)}` : null
}
