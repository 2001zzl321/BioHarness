import React from 'react'
import {BookMarked, Fingerprint, Link2} from 'lucide-react'
import './PaperEvidence.css'

const labels = {
  catalogue:'编号已匹配馆藏记录',
  mentioned:'提及的编号与馆藏一致',
  ambiguous:'存在多条或冲突的编号，请核对引文',
  unknown:'文献编号未收录，请核对原文',
  absent:'未识别到 DOI、PMID 或 PMCID'
}
export function PaperEvidence({card,library,local}) {
  const ref=card?.citation
  const issues=local?Object.entries(library?.issues || {}):[]
  if (!card) return null
  return <section className="paper-evidence">
    <strong><BookMarked size={15}/>来源与检索依据</strong>
    {card.parameter_origin && <p>参数出处　{card.parameter_origin}</p>}
    {ref && <p>{ref.header?'文档开头 · ':''}{labels[ref.status]}</p>}
    {ref?.doi && <>
      <b>{ref.title}</b>
      <small>{ref.journalTitle} · {ref.pubYear} · Europe PMC 离线目录</small>
      <div><a target="_blank" rel="noreferrer" href={'https://doi.org/'+ref.doi}><Link2 size={13}/>{ref.doi}</a>
        <a target="_blank" rel="noreferrer" href={'https://pubmed.ncbi.nlm.nih.gov/'+ref.pmid+'/'}>PMID {ref.pmid} ↗</a></div>
      <p>编号匹配只核对书目信息，不能确认具体结论或阈值。</p>
    </>}
    {card.semantic_terms?.length>0 && <p>关联主题　{card.semantic_terms.join(' · ')}</p>}
    {card.kind==='note' && <p><Fingerprint size={14}/> {card.locator} · SHA-256 前缀 {card.version}</p>}
    {issues.length>0 && <small role="status">本次索引　{issues.map(([k,v])=>k+' × '+v).join('，')}</small>}
  </section>
}
