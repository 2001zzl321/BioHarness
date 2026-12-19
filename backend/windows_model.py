"""Store a DeepSeek key under the current Windows user's DPAPI context.
Only the fixed DeepSeek endpoint can consume the protected credential.
"""
import ctypes
import json
import os
from pathlib import Path
import re
from uuid import uuid4

SLOT='@windows/deepseek'
BASE='https://api.deepseek.com'


class Blob(ctypes.Structure):
    _fields_=[('size',ctypes.c_uint32),('data',ctypes.c_void_p)]


def crypt(data,protect):
    if os.name!='nt':
        raise ValueError('本机保存密钥需要 Windows 用户环境。')
    raw=ctypes.create_string_buffer(data)
    src=Blob(len(data),ctypes.addressof(raw))
    out=Blob()
    library=ctypes.WinDLL('crypt32',use_last_error=True)
    op=library.CryptProtectData if protect else library.CryptUnprotectData
    ok=op(ctypes.byref(src),None,None,None,None,1,ctypes.byref(out))
    try:
        if not ok:
            raise ValueError('Windows 无法访问本机密钥，请使用原用户登录或重新保存设置。')
        return ctypes.string_at(out.data,out.size)
    finally:
        ctypes.memset(raw,0,len(raw))
        if out.data:
            ctypes.memset(out.data,0,out.size)
            ctypes.windll.kernel32.LocalFree(ctypes.c_void_p(out.data))


def path(root):
    return Path(root)/'deepseek-user.dpapi'


def save(root,key,model):
    if not re.fullmatch(r'sk-[A-Za-z0-9_-]{16,180}',key) or not re.fullmatch(r'[a-zA-Z0-9_.-]{1,64}',model) or key in model:
        raise ValueError('请检查 DeepSeek API 密钥和模型名称。')
    target=path(root)
    encrypted=crypt(json.dumps([model,key],separators=(',',':')).encode('utf8'),True)
    tmp=target.with_suffix('.'+uuid4().hex+'.tmp')
    try:
        with tmp.open('xb') as out:
            out.write(encrypted)
        os.replace(tmp,target)
    finally:
        tmp.unlink(missing_ok=True)


def read(root):
    target=path(root)
    if not target.is_file() or target.is_symlink() or target.stat().st_size>8192:
        raise ValueError('当前 Windows 用户未配置 DeepSeek。')
    model,key=json.loads(crypt(target.read_bytes(),False))
    return model,key


def info(root):
    if os.name!='nt' or not path(root).is_file():
        return {'saved':False}
    try:
        return {'saved':True,'model':read(root)[0]}
    except (OSError,ValueError,TypeError):
        return {'saved':False,'unavailable':True}

