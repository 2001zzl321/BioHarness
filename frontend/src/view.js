export const states = {
  ready: ['待推进', 'quiet'], running: ['运行中', 'active'], awaiting_approval: ['待批准', 'review'],
  paused: ['已暂停', 'review'], complete: ['已完成', 'good'], failed: ['失败', 'bad'],
  pending: ['待运行', 'quiet'], PASS: ['通过', 'good'], WARN: ['需复核', 'review'], BLOCK: ['已阻断', 'bad'],
}

export const stageNames = { verify: '输入核验', plan: '分析计划', rna: 'RNA 分析', review: '结果复核', archive: '归档', annotation: '精细注释' }
export const number = (n) => new Intl.NumberFormat('zh-CN').format(n)

export function date(value) {
  const parsed = value ? new Date(value) : null
  return parsed && !Number.isNaN(parsed.getTime()) ? new Intl.DateTimeFormat('zh-CN', {
    month: 'short', day: 'numeric', hour: '2-digit', minute: '2-digit', hour12: false,
  }).format(parsed) : ''
}

export function fileSize(value) {
  if (!Number.isFinite(value) || value < 0) return ''
  if (value < 1024) return `${value} B`
  if (value < 1024 ** 2) return `${(value / 1024).toFixed(1)} KB`
  return `${(value / 1024 ** 2).toFixed(1)} MB`
}

export function readable(value) {
  if (value == null) return ''
  if (typeof value === 'string') return value
  return JSON.stringify(value, (key, item) => /(?:api[_-]?key|authorization|password|secret)$/i.test(key) ? undefined : item, 2)
}

const diagnostics = [
  [/Validated the uploaded count container and its identities/i, '已核对计数矩阵结构和输入文件身份。'],
  [/No MT- gene symbols are present/i, '缺少 MT- 基因符号，无法评估线粒体比例阈值。'],
  [/legacy feature table lacks a feature.type column/i, '旧版特征表缺少特征类型列，本次按 RNA 数据处理。'],
  [/count container does not establish species or reference/i, '输入文件未标明物种或参考基因组，请核对是否属于人类样本。'],
  [/no recognized HDF5 signature|H5 root contains groups|matrix members.*H5|Unexpected H5 matrix members/i, '文件结构与 10x 计数 H5 格式不符。请核对上传的是原始计数矩阵。'],
  [/Count matrix dimensions.*pilot bounds|H5.*(?:dimensions|bounds).*empty/i, '矩阵规模超出本机核验范围，或输入为空。请核对下方的实际尺寸和上限。'],
  [/only single.modality Gene Expression H5|unexpected feature metadata/i, '文件含当前配置无法解析的特征类型或标签。请核对原始 Gene Expression 计数及特征资料。'],
  [/H5 genome labels/i, '当前基因组参考不适用于这条人类 RNA 流程。请核对参考版本和物种。'],
  [/H5.*(?:sparse|vector|duplicate|identifiers)/i, 'H5 计数结构或细胞、特征标识不一致。请重新导出完整的原始计数文件。'],
  [/H5.*(?:inspection runtime|receipt|runtime could not read)|inspection runtime.*(?:receipt|could not be read)/i, '本机核验进程未能读取输入或返回记录。可先重试，若再次失败请检查分析环境。'],
  [/MEX.*(?:coordinate|dimensions|identifiers|sidecar|shape|record)|provide one H5/i, '请核对 10x MEX 矩阵、特征和条形码三件套来自同一文库，且行列数一致。'],
  [/only zero counts|numeric raw counts|raw count bounds/i, '矩阵缺少可用于分析的原始计数。请检查计数值与数据导出方式。'],
  [/upload changed|uploaded count file changed/i, '文件在核验过程中发生变化。请上传一份稳定的副本。'],
  [/minimum.*exceeds the matrix feature|minimum and maximum/i, '最少基因数需要与实际特征数及最多基因数匹配。请修订质控参数。'],
  [/at least 20 uploaded cells/i, '该流程需要至少 20 个输入细胞。请核对计数文件或改用有足够细胞的样本。'],
  [/local worker did not complete|configured local trusted|did not write all required/i, '本机 RNA 计算未完成。请检查计算环境及已确认的质控范围，再重放或修订。'],
  [/retention.*Unknown|provisional PBMC/i, '请复核质控保留率和暂定的细胞注释。'],
]

export function stageMessage(value, stage, failed = false) {
  if (typeof value !== 'string' || !value.trim()) return ''
  const text = value.trim()
  const match = diagnostics.find(([pattern]) => pattern.test(text))
  if (match) return match[1]
  if (failed && !/[\u3400-\u9fff]/u.test(text)) {
    return stage === 'verify' ? '输入核验未通过。请检查真实文件格式和维度，详细记录可展开查看。'
      : '本阶段执行未完成。请展开结构化记录，核对原因后重试。'
  }
  return text
}

export async function droppedFiles(items, files) {
  async function walk(entry, prefix = '') {
    if (entry.isFile) {
      return new Promise((resolve, reject) => entry.file((file) => resolve([{ file, path: prefix + file.name }]), reject))
    }
    if (!entry.isDirectory) return []
    const reader = entry.createReader()
    const children = []
    let chunk
    do {
      chunk = await new Promise((resolve, reject) => reader.readEntries(resolve, reject))
      children.push(...chunk)
    } while (chunk.length)
    return (await Promise.all(children.map((child) => walk(child, `${prefix}${entry.name}/`)))).flat()
  }
  const entries = [...items].map((item) => item.webkitGetAsEntry?.()).filter(Boolean)
  return entries.length ? (await Promise.all(entries.map((entry) => walk(entry)))).flat()
    : [...files].map((file) => ({ file, path: file.webkitRelativePath || file.name }))
}
