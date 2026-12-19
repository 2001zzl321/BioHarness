"""Advance an approved tool sequence on the local worker, including between UI sessions.

All public entry points use CellJobs.lock. Each continuation runs *after* its job on
the same serial executor and returns immediately after enqueueing the next job.
No model calls, nested waits, submission from GET, or implicit clinical decisions.
"""
from typing import Literal

from fastapi import HTTPException
from pydantic import BaseModel, ConfigDict, Field

from .cell_analysis import Request
from .cell_planner import digest


class Control(BaseModel):
    model_config=ConfigDict(extra='forbid')
    action: Literal['start','pause']
    ticket: str = Field(pattern='^[0-9a-f]{64}$')


def _ready(plan):
    rows=[]
    if plan['active']:
        return rows
    for step in plan['steps']:
        if step['status']=='complete':
            continue
        if not step.get('submission') and not (step.get('conditional') and
                any(s['id']=='subcluster' for s in rows)):
            break
        rows.append({k:step[k] for k in ('id','submission','conditional') if k in step})
    return rows


def _receipt(row):
    return ((row.get('action') or {}).get('plan') or {}).get('job')


def _done(plan):
    return {row['id']:_receipt(row) for row in plan['steps'] if row['status']=='complete'}


def _check_auth(step,allowed,done,binding):
    req=step.get('submission')
    if not req or step['id']!=allowed['id'] or req['binding']!=binding:
        return False
    if 'conditional' not in allowed:
        return req==allowed['submission']
    rule=allowed['conditional']
    parent=done.get('subcluster')
    if not parent:
        return False
    return (req['scope']=='pair' and req['params']==rule['params'] and req['tools']==rule['tools']
            and req['groups']==['z'+parent+'-'+tag for tag in rule['tags']])


class LocalQueue:
    def __init__(self,jobs,load):
        self.jobs=jobs
        self.load=load
        self.live={}
        self.messages={}

    def _stop(self,rid,batch,reason):
        self.live.pop(rid,None)
        # Only retain the latest indication per task, never the original question.
        self.messages[rid]=(batch['plan'],reason)
        if len(self.messages)>100:
            del self.messages[next(iter(self.messages))]

    def view(self,rid,plan):
        if not plan:
            return None
        batch=self.live.get(rid)
        if batch and batch['plan']==plan['id'] and batch['binding']==plan['binding']:
            plan['sequence']=dict(running=True,ticket=batch['ticket'],position=batch['index']+1,
                                  total=len(batch['steps']),tool=batch['steps'][batch['index']]['id'])
        else:
            rows=_ready(plan)
            msg=self.messages.get(rid)
            if batch:
                msg=(plan['id'],'计划或版本已变更，上一批已运行的工具会保留结果，不再提交后续步骤。')
                rows=[]
            plan['sequence']=dict(running=False,count=len(rows),
                ticket=digest([plan['id'],plan['binding'],rows,_done(plan)]) if rows else None,
                message=msg[1] if msg and msg[0]==plan['id'] else '')
        return plan

    def control(self,rid,command):
        batch=self.live.get(rid)
        if command.action=='pause':
            if not batch or batch['ticket']!=command.ticket:
                raise HTTPException(409,'当前批次已变化，请刷新计划。')
            self._stop(rid,batch,'已暂停后续步骤。已提交的工具将继续运行，可在结果记录中取消。')
            return self.view(rid,self.load(rid))
        if batch:
            raise HTTPException(409,'当前计划正在执行，请稍后再试。')
        plan=self.view(rid,self.load(rid))
        if not plan or plan['sequence']['ticket']!=command.ticket:
            raise HTTPException(409,'计划、分组、参数或执行进度已更新，请刷新后重新核对。')
        batch=dict(plan=plan['id'],binding=plan['binding'],steps=_ready(plan),ticket=command.ticket,
                   index=0,done=_done(plan))
        self.live[rid]=batch
        try:
            self._submit(rid,batch,plan)
        except Exception:
            self._stop(rid,batch,'未能完成提交，请检查计划和当前工具状态。')
            raise
        return self.view(rid,self.load(rid))

    def _submit(self,rid,batch,plan):
        step=next((s for s in plan['steps'] if s['status']!='complete'),None)
        approved=batch['steps'][batch['index']]
        if (not step or plan['active'] or _done(plan)!=batch['done']
                or not _check_auth(step,approved,batch['done'],batch['binding'])):
            self._stop(rid,batch,'执行范围或分组不再与原计划一致，已暂停。请核对下方步骤。')
            return
        job=self.jobs.submit(rid,Request(**step['submission']))
        self.jobs.pool.submit(self._after,rid,batch,job['id'])

    def _after(self,rid,batch,jid):
        with self.jobs.lock:
            if self.live.get(rid) is not batch:
                return
            try:
                plan=self.load(rid)
                if not plan or plan['id']!=batch['plan'] or plan['binding']!=batch['binding']:
                    return self._stop(rid,batch,'计划或注释版本已变化，已暂停后续步骤。')
                index=batch['index']
                key=batch['steps'][index]['id']
                row=next(s for s in plan['steps'] if s['id']==key)
                batch['done'][key]=jid
                if _done(plan)!=batch['done'] or plan['steps'][0]['status']!='complete':
                    return self._stop(rid,batch,'任务中断或产物与计划不符，已暂停后续步骤。请核对结果记录。')
                if row.get('risks'):
                    return self._stop(rid,batch,'产物含需复核的提示。请检查结果后再继续。')
                if index+1==len(batch['steps']):
                    return self._stop(rid,batch,'已核验这一批工具的结果。')
                batch['index']+=1
                self._submit(rid,batch,plan)
            except Exception:
                # Never advance on damaged files, deleted runs or service shutdown.
                self._stop(rid,batch,'无法读取结果或提交下一步，已暂停。请核对本机服务与结果记录。')
