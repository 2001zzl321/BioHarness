"""Verify the saved slot is bound to the official host. No network access."""
import os
from uuid import uuid4

import pytest
from fastapi.testclient import TestClient
from backend import windows_model as wm
from backend import app as app_module


@pytest.mark.skipif(os.name != 'nt', reason='Requires Windows DPAPI')
def test_local_encryption_and_revocation(tmp_path,monkeypatch):
    calls=[]
    def check(url,model,key):
        calls.append((url,model,key))
        return {'ok': True}
    monkeypatch.setattr(app_module,'check_model',check)
    key='sk-'+uuid4().hex
    settings=dict(model='deepseek-flash',api_key=wm.SLOT)
    with TestClient(app_module.create_app(data_root=tmp_path)) as c:
        assert not c.get('/api/models/local').json()['saved']
        assert c.post('/api/models/local',json=dict(settings,api_key=key)).json()==dict(saved=True,model='deepseek-flash')
        assert key.encode() not in wm.path(tmp_path).read_bytes()
        assert key not in c.get('/api/models/local').text
        assert c.post('/api/models/check',json=settings).json()=={'ok':True}
        assert calls==[(wm.BASE,'deepseek-flash',key)]
        assert c.delete('/api/models/local').json()=={'saved':False}
        assert c.post('/api/models/check',json=settings).status_code==400
        assert not wm.path(tmp_path).exists()


def test_saved_slot_binding(tmp_path,monkeypatch):
    def unused(*_):
        pytest.fail('must reject the host without opening the credential')
    monkeypatch.setattr(wm,'read',unused)
    with TestClient(app_module.create_app(data_root=tmp_path)) as c:
        for endpoint in ['/api/models/local','/api/models/check','/api/runs/demo/chat']:
            r=c.post(endpoint,json={'api_key':wm.SLOT,'base_url':wm.BASE+'.invalid'})
            assert r.status_code==400

