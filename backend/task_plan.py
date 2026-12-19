"""Saved, run-bound plans. Models can propose tool IDs and user-quoted subjects only."""
import json
import re
from pathlib import Path
from unicodedata import normalize

from fastapi import HTTPException

from . import cell_analysis as ca, cell_planner as cp, review_assistant as review
from .annotation_service import _atomic, _read
from .workspace_chat import _semantic_input
from .plan_queue import Control, LocalQueue


TITLES = {
    'annotation':'复核细胞类型与标记', 'subcluster':'亚群重聚类',
    'dpt':'拟时序', 'de':'两群差异表达', 'ora':'差异表达与功能富集',
    'lr':'细胞互作网络', 'cohort':'按供体比较通讯',
    'pseudobulk':'供体级差异统计',
    'omics':'多组学文件预检', 'evidence':'检查报告与证据',
}
ANALYSES = set(cp.TOOLS) | {'pseudobulk'}
PSEUDO = re.compile(r'pseudo[ -]?bulk|伪(?:批量|批次|散装)|假批量|DESeq2?|edgeR',re.I)
SAMPLE = re.compile(r'多(?:个)?(?:样本|供体|患者|病人)|跨(?:样本|供体)|按(?:样本|供体|患者|个体|病人)|供体|独立重复|生物(?:学)?重复|配对|病例.{0,4}对照|条件[间组]|样本[级间]|两组样本|donor|replicates?|paired|multi[ -]?sample',re.I)


def _sample_request(text):
    return bool(PSEUDO.search(text) or SAMPLE.search(text) and re.search(
        r'差异|基因表达|功能富集|表达比较|differential expression|\bdeg?s?\b|enrichment',text,re.I)
        and not (re.search(r'通讯|通信|互作',text) and not re.search(r'差异(?:基因|表达)|表达差异|富集',text)))

PLAN = re.compile(r'规划|任务拆解|拆解任务|分解任务|任务清单|分析路线|一键分析|整套分析|完整分析|全流程|分析流程|怎样分析|该怎么分析|做哪些分析|能做什么分析|建议.{0,6}分析|该怎么做|接下来.{0,6}做什么|后续.{0,6}做什么|下一步.{0,6}做什么|可以做哪些|如何安排|怎么分析这批|设计.{0,8}(?:分析|方案|任务|步骤)|(?:分析|执行|研究|任务)(?:计划|方案)|\b(?:plan|workflow|pipeline)\b',re.I)
RESUME = re.compile(r'^(?:请|帮我)?(?:继续|下一步|接着做|接下来|回到计划|查看计划|按计划继续|继续执行)(?:上面|之前|当前|原来|的|任务|分析|执行|计划|工作|流程|做什么|怎么办|[。？！!? ]|怎么做)*$')
BULK = re.compile(r'所有|全体|全部|整个|全局|多群|all cell|全网络',re.I)
MANUAL = re.compile(r'精细注释|精确注释|人工注释|手动注释|手工注释|复查注释|注释复核|细胞注释|注释细胞|标记注释|cellmarker',re.I)
DENY = re.compile('不做|不需要|不分析|不要|不用|除了|排除|暂不|跳过|只看|去除')
SPLIT = re.compile(r'(?<!\d)[,，]|[,，](?!\s*\d)|[。；;\n]|(?<=聚类)后(?=比较|对|再做)|(?:(?<=拟时序)|(?<=重聚类)|(?<=亚群分析)|(?<=功能富集)|(?<=差异表达))和|(?:然后|之后|接下来|接着|其次|最后|随后|再(?!聚类)(?:做|看|进行|分析|画)?|并且|同时)')
STAGES = {'verify':'输入校验','plan':'质控方案','rna':'联合聚类','review':'质控复核','archive':'归档'}


def _route(text):
    tools=cp.intent(text)
    if _sample_request(text):
        tools = ['pseudobulk',*[k for k in tools if k not in ('de','ora')]]
    if 'ora' in tools:
        tools.remove('de')
    if MANUAL.search(text):
        tools.insert(0,'annotation')
    if re.search('跨样本|多样本比较|多供体|比较两组|跨任务|对照组',text) and 'lr' in tools:
        tools.append('cohort')
    if re.search(r'多组学|空间转录|蛋白质?组|totalvi|squidpy|msstats|muon|rna.*atac',text,re.I):
        tools.append('omics')
    if re.search(r'报告|导出|质控复核|复核结果|查看结果|审查结果|查看证据|归档结果',text):
        tools.append('evidence')
    return tools


def _local(text,tools):
    # Keep each explicit group with its operation, not with a later, unrelated comparison.
    if not tools:
        tools=['annotation','evidence']
    clauses=[x for x in SPLIT.split(text) if x.strip()]
    parts=[]
    pending=[]
    for clause in clauses:
        matched=_route(clause)
        if 'pseudobulk' in tools and {'de','ora'} & set(matched):
            matched=['pseudobulk',*[k for k in matched if k not in ('de','ora')]]
        if 'de' in matched and 'ora' in tools and 'ora' not in matched:
            matched.append('ora')
        if not matched:
            pending.append(clause)
            continue
        for name in matched:
            if name in tools and not any(k==name for k,_ in parts):
                parts.append((name,' '.join(pending+[clause])))
        pending=[]
    parts.extend((name,text) for name in tools if not any(k==name for k,_ in parts))
    return parts


def _model(text,data,refs,required):
    # No dataset metadata, project names, file paths, labels, private papers or history.
    instruction=(
        '为用户编排一个可实际执行、最短的单细胞分析工作流。仅输出 JSON 对象，结构为 '
        '{"steps":[{"tool":"subcluster","focus":"上皮细胞"},{"tool":"dpt","focus":"上皮细胞"}]}。'
        '每个工具最多一次。focus 只可逐字摘录请求中的分析对象或子句，无明确对象填空字符串。'
        '基础 RNA 输入、聚类、质控复核和归档由系统跟踪，无需重复。优先满足用户明确要求。'
        '有亚簇编号时应保留母群和亚簇信息。指定已有亚簇不必新建重聚类，先重聚类再比较时保持依赖顺序。'
        '涉及供体、多个样本、条件或配对的差异统计必须用 pseudobulk，该工具内置供体差异和后续富集。此时只输出 pseudobulk 这一个统计步骤，禁止另列 de 或 ora。必须人工核对分组。'
        '富集 ora 已经含差异分析。单群可以做重聚类或拟时序。不要替用户指定根、群或阈值。'
        '不产生脚本、路径、解释或新参数。可用工具 '+json.dumps(TITLES,ensure_ascii=False))
    request=dict(question=text, required=required,methods=[
        {k:c[k] for k in ('title','scope','parameters','limitations')} for c in refs if c['kind']=='curated'])
    out=review._send(data.base_url,data.model,data.api_key.get_secret_value().strip(),
                     [dict(role='system',content=instruction),
                      dict(role='user',content=json.dumps(request,ensure_ascii=False))])
    if (type(out) is not dict or set(out)!={'steps'} or type(out['steps']) is not list
            or not 1<=len(out['steps'])<=len(TITLES)):
        raise ValueError('invalid plan')
    result={}
    for step in out['steps']:
        if (type(step) is not dict or set(step)-{'tool','focus'} or type(step.get('tool')) is not str
                or step['tool'] not in TITLES or step['tool'] in result
                or type(step.get('focus','')) is not str or step.get('focus','') not in text):
            raise ValueError('invalid tool')
        result[step['tool']]=step.get('focus','')
    # Some providers split enrichment out of a donor comparison. It is already
    # inside that worker. Only collapse an identical, explicit target, never
    # submit a conventional cell-level ORA for a donor request.
    if ('pseudobulk' in required and 'pseudobulk' in result and 'ora' in result
            and 'ora' in cp.intent(text) and list(result).index('pseudobulk')<list(result).index('ora')
            and result['pseudobulk'] and result['pseudobulk']==result['ora']):
        del result['ora']
    if ('pseudobulk' in result)!=('pseudobulk' in required) or (
            'pseudobulk' in result and {'de','ora'} & set(result)):
        raise ValueError('invalid unit of replication')
    if 'ora' in result and 'de' in result:
        del result['de']
    if set(required)-set(result):
        raise ValueError('missing requested tool')
    if 'subcluster' in result and cp.subset_query(text):
        local=_local(text,required)
        # Do not let a partial quote or an invented step redirect an existing subset.
        if 'subcluster' not in required or any(
                list(result).index(k)<list(result).index('subcluster')
                for k,clause in local if k!='subcluster' and cp.subset_query(clause)):
            raise ValueError('invalid reclustering dependency')
    return list(result.items())


def _path(flow,rid):
    if not re.fullmatch('[a-f0-9]{32}',rid):
        raise KeyError(rid)
    relative=Path('runs')/rid/'task-plan.json'
    file=flow._disk_path(relative)
    if file!=flow.root/relative:
        raise ValueError('无法核对计划存放位置。')
    return file


def _initial(run):
    """Derive a preview from the research question without writing data or contacting a model."""
    text=normalize('NFKC',run.get('question','')).strip()
    if not text or len(text)>1500 or review.PRIVATE.search(text):
        return None
    tools=_route(text)
    if not (set(tools)&ANALYSES or PLAN.search(text)):
        return None
    parts=_local(text,tools)
    parts.sort(key=lambda item:0 if item[0]=='annotation' else 2 if item[0]=='evidence' else 1)
    return dict(version=1,run_id=run['id'],mode='local',request=text,parts=parts,
                id=cp.digest([run['id'],parts,text]),notice='已从研究问题生成本地草稿。可在对话中补充目标或修改计划。')


def _read_plan(flow,rid):
    data=_read(_path(flow,rid))
    if (not isinstance(data,dict) or data.get('run_id')!=rid or data.get('version')!=1
            or not isinstance(data.get('parts'),list) or not isinstance(data.get('request'),str)
            or any(type(s) is not list or len(s)!=2 or not all(type(v) is str for v in s)
                   or s[0] not in TITLES for s in data['parts'])):
        return None
    if _sample_request(data['request']) and 'pseudobulk' not in dict(data['parts']):
        # A legacy cell-level plan cannot authorize a donor-level comparison.
        data['parts']=_local(data['request'],_route(data['request']))
        data['id']=cp.digest([rid,data['request'],data['parts']])
    return data


def _base(run):
    status=run['status']
    stage=STAGES.get(run['stage'],'RNA 分析')
    rows={s['id']:s.get('result') or {} for s in run.get('stages',[])}
    review_row=rows.get('review',{})
    libs=sum(f.get('kind') in ('h5','matrix','h5ad') for f in run.get('files',[]))
    info=[f'{libs} 份矩阵'] if libs else []
    if review_row.get('n_cells_kept') is not None:
        info.extend([f"{review_row['n_cells_kept']:,} 个保留细胞",f"{review_row.get('n_clusters','—')} 个簇"])
    if status=='complete':
        info.append('已归档')
    else:
        info.append(stage+' · '+{'failed':'未通过','awaiting_approval':'需确认','paused':'已暂停',
                              'ready':'待推进','running':'执行中'}.get(status,status))
    label={'complete':'核对结果','failed':'重试当前阶段','awaiting_approval':'复核方案' if run['stage']=='plan' else '复核结果',
           'paused':'恢复','ready':'推进分析','running':'查看进度'}.get(status,'查看进度')
    return dict(id='rna',title='数据核验、聚类与质控',detail=' · '.join(info),status=status,
                action={'id':'base','label':label})


def _step(kind,detail,status,action=None,**kwargs):
    return dict(id=kind,title=TITLES[kind],detail=detail,status=status,action=action,**kwargs)


def _supports_history(job,spec):
    return (job.get('binding')==spec['binding'] and job.get('scope')==spec['scope']
            and job.get('params')==spec['params'] and job.get('tools')==spec['tools']
            and [g['id'] for g in job['groups']]==[g['id'] for g in spec['groups']])


def _param_text(params):
    tags=[]
    for k,v in params.items():
        label=cp.FIELDS[k][0]
        if k=='lr_engine':
            tags.append(('快速筛查','分层置换','LIANA+','CellChat')[v])
        elif k=='lr_self':
            tags.append('含群内互作' if v else '不含群内互作')
        elif k=='dpt_root':
            tags.append('A 群中心代表为根' if v==-1 else '根取簇 '+str(v))
        else:
            tags.append(f'{label} {v:g}')
    return ' · '.join(tags)


def _parameters(kind,ctx,local):
    params,warnings=cp.extract_params(ctx['request'])
    params.update(cp.extract_params(local)[0])
    params.update(ctx.get('overrides',{}))
    if kind!='lr':
        params={k:v for k,v in params.items() if not k.startswith('lr_')}
    if kind!='dpt':
        params.pop('dpt_root',None)
    return params,warnings


def _conditional(kind,source,ctx,upstream):
    # Pre-authorize only an explicit, ordered list of new sibling tags.
    # A missing tag, ambiguous source or changed upstream ID must stop the queue.
    step=_step(kind,'等待本次重聚类完成，再按新生成的亚簇编号核对选群。','pending')
    if (kind not in ('de','ora','dpt') or kind not in ctx['explicit'] or not upstream.get('submission')
            or cp._version(ctx['request']) or DENY.search(ctx['request'])):
        return step
    tags=[str(int(v)) for m in cp._SUB_IDS.finditer(cp._normalise_selection(source)) for v in re.findall(r'\d+',m[0])]
    if len(tags) not in ((1,2) if kind=='dpt' else (2,)) or len(tags)!=len(set(tags)):
        return step
    params,warnings=_parameters(kind,ctx,source)
    if warnings:
        return step
    tools=['de','ora'] if kind=='ora' else [kind]
    used={k:params.get(k,v[1]) for k,v in cp.FIELDS.items() if set(tools).intersection(v[-1])}
    step.update(conditional=dict(tags=tags,tools=tools,params=used,parents=upstream['submission']['groups']),
                detail='仅使用本次重聚类生成的亚簇 '+'、'.join(tags)+'。缺失或来源不符时暂停。',
                params=_param_text(used))
    return step


def _sample_step(plan,ctx,params,warnings):
    from .pseudobulk import plan_status
    group_ids=plan['groups']
    options={g['id']:g for g in ctx['cat']['groups']}
    labels=' 与 '.join(options[g]['name'] for g in group_ids)
    ora='ora' in cp.intent(ctx['request'])
    params={k:v for k,v in params.items() if k in ('fdr','log2fc')}
    record=dict(groups=group_ids,binding=ctx['cat']['binding'],request=ctx['request'],ora=ora,params=params)
    request=ctx['request']
    if len(group_ids)==2 or re.search(r'(?<!非)(?<!不)配对|\bpaired\b',request,re.I):
        record['paired']=True
    elif re.search(r'独立供体|独立组|非配对|不配对|unpaired',request,re.I):
        record['paired']=False
    for k,pattern,lo,hi in [('min_cells',r'每供体每组(?:最少|至少)|每供体(?:最少|至少)|min_cells',3,5000),
                             ('min_cpm',r'(?:最低\s*)?CPM|min_cpm',.01,100)]:
        match=re.search('(?:'+pattern+r')[\s为设置不低于≥>=:]*(-?\d*\.?\d+)',request,re.I)
        if match:
            value=float(match[1])
            if not lo<=value<=hi or k=='min_cells' and not value.is_integer():
                warnings.append('样本阈值超出范围，请手动设置。')
            else:
                params[k]=int(value) if k=='min_cells' else value
    if re.search(r'edgeR|DESeq2?',request,re.I):
        warnings.append('本工具提供 voom + limma 或探索性 t 检验，请确认能否替代所请求的方法。')
    action=dict(id='pseudobulk',type='pseudobulk',label='核对样本设计',plan=record)
    design='两群在同一供体内配对' if len(group_ids)==2 else '同一群的两种条件'
    detail=(labels+' · '+design if labels else '请选择细胞群')+'。请指定供体与条件。'
    if ora:
        detail+=' 差异后按方向进行 Reactome 富集。'
    if warnings:
        detail+=' '+' '.join(dict.fromkeys(warnings))
    tags=_param_text({k:v for k,v in params.items() if k in cp.FIELDS})
    for k,label in [('min_cells','最低细胞数'),('min_cpm','最低 CPM')]:
        if k in params:
            tags+=f' {label} {params[k]:g}'
    if group_ids and not warnings:
        options=dict(params)
        if 'paired' in record:
            options.update(paired=record['paired'])
        job=plan_status(ctx['jobs'],ctx['run'],group_ids,ora,options,ctx.get('pb_selected'))
        if job and job['status']=='ambiguous':
            return _step('pseudobulk',labels+' · '+job['detail'],'manual',action,params=tags,choices=job['options'])
        if job:
            state={'completed':'complete','queued':'running','running':'running','failed':'failed'}.get(job['status'],'manual')
            record['job']=job['id']
            action.update(label={'complete':'查看统计结果','running':'查看进度'}.get(state,'复核样本设计'))
            return _step('pseudobulk',labels+' · '+job.get('detail',''),state,action,params=tags)
    return _step('pseudobulk',detail,'manual',action,params=tags)


def _tool(kind,focus,ctx,prior):
    cat=ctx['cat']
    text=ctx['request']
    options={g['id']:g for g in cat['groups']}
    local=ctx['clauses'].get(kind,'')
    # Prefer the local subject when a model quotes only part of an explicit comparison.
    subject=focus or local or text
    source=local or subject
    is_sub=cp.subset_query(source)
    if is_sub:
        # Only use the exact output of the preceding reclustering step, even if
        # another version for this parent had already produced these numbers.
        upstream=ctx.get('upstream')
        if upstream and upstream['status']!='complete':
            return _conditional(kind,source,ctx,upstream)
        job_id=upstream['action']['plan']['job'] if upstream else None
        parents=upstream['action']['plan']['groups'] if upstream else None
        if not cp._version(source) and cp._version(text):
            source+=' 版本 '+cp._version(text)
        elif not cp._LATEST.search(source) and cp._LATEST.search(text):
            source+=' 最新版本'
        plan=cp.draft(source,cat,parent_ids=parents,job_id=job_id)
    else:
        own=cp.draft(local,cat) if local else {}
        plan=cp.draft(subject,cat)
        if own.get('groups') and kind!='lr':
            plan['groups']=own['groups']
    params,warnings=_parameters(kind,ctx,local)
    if is_sub:
        warnings.extend(w for w in plan['warnings'] if w not in warnings)
    plan.update(params=params,tools=['de','ora'] if kind=='ora' else [kind],warnings=warnings)
    if not is_sub:
        plan.pop('scope',None)
    if kind=='lr' and not is_sub:
        source=cp._DPT_ROOT.sub(' ',local or subject)
        if not BULK.search(source) and not cp.resolve_groups(source,cat['groups'],250):
            if prior and re.search(r'该群|该类|它|此群|其他|与其余|和其余',source):
                source=options[prior[0]]['name']+' '+source
        cp.plan_network(source,cat,plan)
        if not BULK.search(source) and plan.get('scope')=='all':
            plan.update(scope='multi',groups=[])
            warnings.append('未指定网络范围，请选择群或确认全体类型。')
    elif not is_sub:
        if not plan['groups'] and prior and not re.search('细胞|簇|cluster|cell',cp._DPT_ROOT.sub(' ',subject),re.I):
            plan['groups']=prior.copy()

    if DENY.search(text):
        plan['groups']=[]
        if kind=='lr':
            plan['scope']='multi'
        warnings.append('含排除条件，请手动核对选群。')
    names=[options[g]['name']+' · '+str(options[g]['n_cells']) for g in plan['groups']]
    detail='，'.join(names[:4])+(' 等 '+str(len(names))+' 群' if len(names)>4 else '')
    if plan.get('subset_job'):
        detail+=' · 版本 '+plan['subset_job'][:8]
    action=dict(id='open-tools',label='选群与参数',plan=plan)
    if ctx['annotation_required']:
        return _step(kind,'请先确认注释，保存后将按新标签匹配细胞群。','pending')
    if kind=='pseudobulk':
        return _sample_step(plan,ctx,params,warnings)
    if not names:
        if is_sub and not warnings:
            warnings.append('请核对 '+plan.get('parent_name','母群')+' 的重聚类结果，选择具体亚簇。')
        return _step(kind,warnings[0] if warnings else '请核对当前注释或手动选群。','select',action)
    try:
        req=ca.Request(binding=cat['binding'],params=params,groups=plan['groups'],tools=plan['tools'],scope=plan.get('scope','pair'))
        spec=ca.resolve(req,cat)
    except ValueError as error:
        reason='参数需要核对。' if hasattr(error,'errors') else str(error)
        return _step(kind,detail+'。'+reason,'select',action)
    if any(g.get('source')=='候选待核' for g in spec['groups']):
        warnings.append('包含尚未核对的候选标签，请先核对细胞身份。')
    job=next((j for j in ctx['history'] if _supports_history(j,spec)),None)
    report={}
    if job and job['status']=='completed' and hasattr(ctx['jobs'],'file'):
        try:
            receipt=_read(ctx['jobs'].file(ctx['rid'],job['id'],'analysis.json')) or {}
            if (receipt.get('id')!=job['id'] or receipt.get('run_id')!=ctx['rid']
                    or not _supports_history(receipt,spec) or not receipt.get('report',{}).get('ok')):
                raise ValueError('invalid analysis receipt')
            report=receipt['report']
        except (KeyError,OSError,ValueError):
            job=None
            warnings.append('已有记录缺少有效分析凭据，请核对并重新运行。')
    tags=_param_text(spec['params'])
    if job and job['status'] in ('running','queued','completed'):
        progress=(job.get('progress') or {}).get('detail')
        summary=' '.join(r.get('summary','') for r in report.get('results',[]))[:500]
        risks=[w[:240] for w in report.get('warnings',[]) if re.search(
            '没有共同样本|不连通|低于.*已排除|无通路达到|无有效|没有通过|没有基因达到|邻居数超过',w)]
        return _step(kind,detail+(f' · {progress}' if progress else ''),
                     'complete' if job['status']=='completed' else 'running',
                     dict(id='open-tools',label='查看结果' if job['status']=='completed' else '查看进度',
                          plan=dict(plan,job=job['id'])),params=tags,outcome=summary,risks=risks)
    if job and job['status'] in ('failed','cancelled','stopped'):
        return _step(kind,detail+'。上次未完成。'+str(job.get('detail') or '请检查记录并调整参数。')[:200],
                     'failed',dict(action,label='检查并重试'),params=tags)
    if ctx['multiple'] and kind=='lr' and params.get('lr_engine') in (2,3):
        warnings.append('多样本归档请改用分层置换，或逐样本运行指定引擎。')
    if warnings:
        return _step(kind,detail+'。'+' '.join(dict.fromkeys(warnings)),'select',action,params=tags)
    item=_step(kind,detail,'ready',action,params=tags)
    if kind not in ctx['explicit']:
        item.update(status='select',detail=detail+'。建议步骤，请先确认。')
    else:
        item['submission']=dict(binding=cat['binding'],scope=spec['scope'],groups=plan['groups'],
                                params=spec['params'],tools=spec['tools'])
    return item


def snapshot(flow,run,jobs,record):
    rid=run['id']
    base=_base(run)
    steps=[base]
    cat=None
    history=[]
    if flow.annotation_source(rid):
        cat=cp.catalogue(flow,run)
        history=jobs.list(rid)
        if cp.subset_query(record['request']) or any(k=='lr' for k,_ in record['parts']):
            jobs.extend(rid,cat,history)
    annotation=run.get('annotation') or {}
    reviewed=bool(cat and annotation.get('source_artifact_id')==cat['source_id'] and annotation.get('archives'))
    requested=record['request']
    explicit=_route(requested)
    ctx=dict(cat=cat,run=run,pb_selected=record.get('pseudobulk_job'),explicit=explicit,history=history,request=requested,jobs=jobs,rid=rid,
             clauses=dict(_local(requested,explicit)),overrides=record.get('overrides',{}),
             multiple=sum(f.get('kind') in ('matrix','h5','h5ad') for f in run.get('files',[]))>1,
             annotation_required=not reviewed and 'annotation' in explicit)
    prior=[]
    for kind,focus in record['parts']:
        if kind=='omics':
            step=_step(kind,'请导入同批次配对矩阵、切片坐标或蛋白表。','manual',
                       dict(id='open-omics',label='选择文件'))
        elif kind=='evidence':
            step=_step(kind,'核对质控、标记、可视化和输出文件。','manual',
                       dict(id='show-results',label='查看报告'))
        elif not cat:
            step=_step(kind,'等待有效的 RNA 聚类结果。','pending')
        elif kind=='annotation':
            prior=cp.resolve_groups(focus,cat['groups'])
            step=_step(kind,'已绑定人工确认的标签。' if reviewed else '结合组织背景、标记基因与参考库确认身份。',
                       'complete' if reviewed else 'manual',dict(id='open-annotation',label='查看注释' if reviewed else '复核注释'))
        elif kind=='cohort':
            step=_step(kind,'使用各独立样本的同口径网络，核对供体与条件。','manual',
                       dict(id='open-tools',label='样本设计',plan={'cohort':True}))
        else:
            step=_tool(kind,focus,ctx,prior)
            if kind=='subcluster':
                ctx['upstream']=step
            if kind not in ('lr','pseudobulk') and step.get('action'):
                prior=step['action']['plan']['groups']
        steps.append(step)
    return dict(id=record['id'],mode=record['mode'],steps=steps,notice=record.get('notice',''),
                binding=cat['binding'] if cat else None,
                active=any(j['status'] in ca.ACTIVE for j in history)
                       or any(s['status']=='running' for s in steps[1:]))


def chat(flow,run,question,data,jobs):
    text=normalize('NFKC',question).strip()
    if re.search(r'(?:本地|本机|已导入)(?:的)?(?:论文|文献|资料库|笔记|PDF)',text,re.I):
        return None
    rid=run['id']
    editing=re.search('(?:修改|调整|更改|更新).{0,6}计划|计划.{0,6}(?:修改|调整|改为|改成)',text)
    if RESUME.match(text) or editing:
        with jobs.lock:
            old=_read_plan(flow,rid) or _initial(run)
            if old:
                overrides,warnings=cp.extract_params(text)
                if overrides.get('lr_engine')==1 and 'lr_perms' in overrides and not re.search('分层|本机',text):
                    overrides.pop('lr_engine')
                if overrides and not warnings:
                    if not flow.get(rid):
                        raise HTTPException(404,'任务不存在。')
                    old['overrides']={**old.get('overrides',{}),**overrides}
                    old['notice']='已按本轮要求调整参数。请核对受影响的工具和阈值。'
                    old['id']=cp.digest([rid,old['request'],old['overrides']])
                    _atomic(_path(flow,rid),old)
                return {'reply':'已更新计划中的参数，请核对后执行。' if overrides and not warnings else
                        '已按当前注释和工具记录刷新进度。请查看下方计划。',
                        'mode':'local','notice':' '.join(warnings),'task_plan_id':old['id']}
        if RESUME.match(text):
            return None
    required=_route(text)
    if not PLAN.search(text) and 'pseudobulk' in required and re.search('区别|是什么|为什么|原理|文献|依据',text):
        return None
    if not PLAN.search(text) and 'pseudobulk' not in required:
        if len(required)<2 or not set(required)&ANALYSES or required==['lr','cohort']:
            return None
        if re.search('区别|是什么|为什么|原理|文献|怎么看|依据|查看.*结果',text):
            return None
    key=data.api_key.get_secret_value().strip()
    if review.PRIVATE.search(text) or (key and key in text):
        return dict(reply='请移除密钥、路径或条码，改用细胞群和分析目标描述计划。',mode='local')
    parts=_local(text,required)
    mode='local'
    notice=''
    refs=cp.search_methods(text,root=flow.root,limit=4)
    if data.allow_model_plan and key:
        safe=_semantic_input(text,run,key)
        if safe and not DENY.search(text):
            try:
                parts=_model(safe,data,refs,required)
                mode='hybrid'
            except (review.ReviewError,ValueError,OSError):
                notice='模型响应未通过工具核验或连接失败，已按本地规则规划。'
        else:
            notice='提问含敏感内容或限制条件，本次仅在本机规划。'
    elif not data.allow_model_plan:
        notice='本轮使用本地规划。启用模型规划后，可以由模型拆分下一次请求。'
    else:
        notice='未配置模型密钥，本轮使用本地规划。'
    if re.search('恶性识别|恶性细胞|推断恶性|CNV|RNA velocity|pySCENIC|SCENIC|调控网络|基因调控',text,re.I):
        notice+=' 调控网络、恶性判定和 RNA velocity 尚未注册为本计划的执行工具。'
    parts.sort(key=lambda item:0 if item[0]=='annotation' else 2 if item[0]=='evidence' else 1)
    record=dict(version=1,run_id=rid,mode=mode,notice=notice,request=text,parts=parts,id=cp.digest([rid,parts,text]))
    with jobs.lock:
        if not flow.get(rid):
            raise HTTPException(404,'任务不存在。')
        _atomic(_path(flow,rid),record)
    reply='已根据目标拆成 '+str(len(parts))+' 项，已完成的同版本分析将直接复用。请核对下方计划。'
    if 'pseudobulk' in required:
        reply+=' 多样本差异按独立供体统计。请核对细胞群、样本对应的供体和条件，确认后再计算。'
    return dict(reply=reply,
                mode=mode,method_cards=refs,task_plan_id=record['id'],notice=notice)


def register(app,flow,jobs):
    def load(run_id):
        run=flow.get(run_id)
        if not run:
            raise HTTPException(404,'任务不存在。')
        try:
            record=_read_plan(flow,run_id) or _initial(run)
            return snapshot(flow,run,jobs,record) if record else None
        except (KeyError,TypeError,ValueError,OSError):
            raise HTTPException(422,'无法核对计划或当前归档，请检查结果后重新规划。') from None

    queue=LocalQueue(jobs,load)

    @app.post('/api/runs/{run_id}/task-plan/use-result')
    def use_result(run_id:str, data:dict):
        with jobs.lock:
            current=load(run_id)
            rid=data.get('job')
            step=next((s for s in (current or {}).get('steps',[]) if s['id']=='pseudobulk'),{})
            if (not current or current['id']!=data.get('plan') or current['active']
                    or rid not in {x['id'] for x in step.get('choices',[])}):
                raise HTTPException(409,'计划、分组或结果已经改变，请刷新。')
            run=flow.get(run_id)
            record=_read_plan(flow,run_id) or _initial(run)
            record['pseudobulk_job']=rid
            check=snapshot(flow,run,jobs,record)
            if not any(s['id']=='pseudobulk' and s['status']=='complete' and
                       s['action']['plan']['job']==rid for s in check['steps']):
                raise HTTPException(409,'记录核验失败，未绑定该结果。')
            _atomic(_path(flow,run_id),record)
            return {'plan':queue.view(run_id,check)}

    @app.get('/api/runs/{run_id}/task-plan')
    def get_plan(run_id:str):
        with jobs.lock:
            return {'plan':queue.view(run_id,load(run_id))}

    @app.post('/api/runs/{run_id}/task-plan/control')
    def control(run_id:str,data:Control):
        with jobs.lock:
            try:
                return {'plan':queue.control(run_id,data)}
            except (KeyError,TypeError,ValueError,OSError):
                raise HTTPException(422,'无法提交，请检查当前归档和分析范围。') from None
