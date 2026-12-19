import React, { useEffect, useRef, useState } from 'react'
import { CheckCircle2, CircleAlert, Radio } from 'lucide-react'
import { api } from './client'
import { Modal } from './panels'

const defaultBase = 'https://api.deepseek.com'
const defaultModel = 'deepseek-flash'
const checkErrors = {
  401: 'API Key 未通过验证。请检查密钥是否有效，以及是否属于所选 API。',
  404: '接口无法提供所选模型。请核对 API 地址和模型名称。',
  402: '请求未能计费。请核对账户余额或模型使用权限。',
}

export function modelError(error, key) {
  const cause = typeof error?.message === 'string' ? error.message : ''
  const message = key && cause ? cause.replaceAll(key, '［已隐藏］') : cause
  if (checkErrors[error?.status]) return /[\u3400-\u9fff]/u.test(cause) && !cause.startsWith('本地服务没有返回')
    ? message : checkErrors[error.status]
  return message || '连接检测未完成，请检查模型设置后重试。'
}

export function ModelSettings({ initial, onSave, onClose }) {
  const saved=initial.api_key==='@windows/deepseek'
  const [remember,setRemember]=useState(saved)
  const [draft, setDraft] = useState({...initial,api_key:saved?'':initial.api_key})
  const keyOrSaved=draft.api_key.trim()||(saved?'@windows/deepseek':'')
  async function save(event) {
    event.preventDefault()
    if(checking)return
    if(remember&&keyOrSaved) {
      setChecking(true)
      try {
        const status=await api.saveLocalModel({api_key:keyOrSaved,base_url:draft.base_url.trim()||defaultBase,model:draft.model.trim()||defaultModel})
        if(status.saved)onSave({api_key:'@windows/deepseek',model:status.model,base_url:defaultBase})
      }catch(e){setResponse({ok:false,message:modelError(e,keyOrSaved)})}finally{setChecking(false)}
    } else {
      if(saved) {
        try {await api.forgetModel()}catch(e){setResponse({ok:false,message:'无法清除本机凭据。'});return}
      }
      onSave(draft)
    }
  }
  const [checking, setChecking] = useState(false)
  const [response, setResponse] = useState(null)
  const active = useRef(null)
  useEffect(() => () => active.current?.abort(), [])

  function edit(field, value) {
    active.current?.abort()
    active.current = null
    setChecking(false)
    setResponse(null)
    setDraft((previous) => ({ ...previous, [field]: value }))
  }

  async function check(event) {
    if (checking || !keyOrSaved || !event.currentTarget.form.reportValidity()) return
    const controller = new AbortController()
    const key = keyOrSaved
    active.current = controller
    setChecking(true)
    setResponse(null)
    try {
      const result = await api.checkModel({ api_key: key, base_url: draft.base_url.trim() || defaultBase,
        model: draft.model.trim() || defaultModel }, controller.signal)
      if (controller.signal.aborted) return
      if (!result?.ok) {
        setResponse({ ok: false, message: modelError({ message: result?.detail }, key) })
        return
      }
      const safe = (value) => typeof value === 'string' ? value.replaceAll(key, '［已隐藏］') : ''
      const models = Array.isArray(result.available_models) ? result.available_models.map((item) => safe(typeof item === 'string' ? item : item?.id)).filter(Boolean) : []
      setResponse({ ok: true, model: safe(result.model) || '所选模型', models: [...new Set(models)] })
    } catch (error) {
      if (!controller.signal.aborted) setResponse({ ok: false, message: modelError(error, key) })
    } finally {
      if (active.current === controller) {
        active.current = null
        setChecking(false)
      }
    }
  }

  return <Modal title="DeepSeek 模型设置" onClose={onClose}>
    <form className="dialog-form" onSubmit={save}>
      <p className="muted">{saved?'已连接本机 Windows 加密凭据。留空沿用，输入新密钥可替换。取消保存并留空后将移除凭据。':'可留空使用本地工具。默认仅在当前窗口使用，勾选后将用当前 Windows 账户加密保存。'}</p>
      <label className="field"><span>API Key</span><input type="password" placeholder={saved?"已保存 · 不显示密钥":"输入 API Key"} autoComplete="new-password" spellCheck={false} value={draft.api_key} onChange={(event) => edit('api_key', event.target.value)} /></label>
      <label className="field"><span>兼容 API 地址</span><input type="url" value={draft.base_url} onChange={(event) => edit('base_url', event.target.value)} placeholder={defaultBase} /></label>
      <label className="field"><span>模型名称</span><input value={draft.model} maxLength={64} onChange={(event) => edit('model', event.target.value)} placeholder={defaultModel} /></label>
      <label className="ct-notes"><input type="checkbox" checked={remember} onChange={event=>setRemember(event.target.checked)}/> 在本机加密保存 DeepSeek 凭据</label>
      <p className="muted">配置后默认启用模型规划。取消聊天框内的选项即可仅在本地处理本轮提问。请勿在问题里粘贴密钥、患者身份或原始数据。</p>
      <div className="model-check"  aria-live="polite">
        <button type="button" className="button" disabled={checking || !keyOrSaved} onClick={check}><Radio size={16} />{checking ? '正在检测…' : '检测连接'}</button>
        {response && <div className={response.ok ? 'model-check-good' : 'inline-error'} role={response.ok ? 'status' : 'alert'}>
          {response.ok ? <><CheckCircle2 size={15} />已验证模型 {response.model}{response.models.length > 0 && <details className="raw"><summary>接口返回的模型列表</summary><p>{response.models.join(' · ')}</p></details>}</>
            : <><CircleAlert size={15} />{response.message}</>}
        </div>}
      </div>
      <div className="dialog-actions"><button type="button" className="button" onClick={onClose}>取消</button><button disabled={checking} className="button primary">保存设置</button></div>
    </form>
  </Modal>
}
