"""Exercise the same worker with exact small synthetic and optional live engines."""
import json
import os
import sys
import subprocess

import pytest

ad = pytest.importorskip('anndata')
np = pytest.importorskip('numpy')
pd = pytest.importorskip('pandas')
from scipy import sparse
from backend import communication_stats as cs


def run_stats(tmp, *, engine=1, samples=None, flat=False, threshold=.1):
    labels = np.repeat([0, 1], 25)
    genes = ['CXCL12','CXCR4','CCL5','CCR5','CCL3','CCR1','CCL4','CCR3','CCL11','GAPDH','ACTB']
    counts = np.tile([[20,0,20,0,20,0,20,0,20,50,50]], (50, 1))
    counts[25:, :9] = 20 - counts[25:, :9]
    if flat:
        counts[:, :9] = 10
    mx = sparse.csr_matrix(counts)
    a = ad.AnnData(X=mx, var=pd.DataFrame(index=genes))
    if samples is not None:
        a.obs['sample_id'] = samples
    a.layers['counts'] = mx
    source = tmp / 'test.h5ad'
    a.write_h5ad(source)
    p = dict(lr_perms=19, min_pct=threshold, lr_min_cells=3, seed=7, fdr=.05, lr_engine=engine)
    result = cs.analyze(source, tmp, [dict(name='A'),dict(name='B')], labels,
                        [['CXCL12','CXCR4'],['CCL5','CCR5']],
                        [dict(source=0,target=1),dict(source=1,target=0)], p, [], lambda *args: None)
    json.dumps(result, allow_nan=False)
    return result, pd.read_csv(tmp/'lr_stats.csv')


def test_permutations_controls_and_bh(tmp_path):
    result, table = run_stats(tmp_path)
    assert result['family_size'] == 4 and result['tests'] == 2
    assert result['discoveries'] == 0
    assert list(table.p_value) == [.05, .05]
    assert list(table.p_adj) == [.1, .1]
    assert np.allclose(table.score, np.sqrt((20e4/200)*(20e4/180)))
    assert result == run_stats(tmp_path)[0]
    _, table = run_stats(tmp_path, flat=True)
    assert len(table) == 4 and (table.p_value == 1).all()


def test_wholly_disjoint_samples_do_not_produce_cross_sample_hits(tmp_path):
    sample = ['one'] * 25 + ['two'] * 25
    result, table = run_stats(tmp_path, samples=sample)
    assert result['sample_count'] == 2 and result['tests'] == 0 and table.empty
    rows = pd.read_csv(tmp_path/'lr_samples.csv')
    assert not rows.eligible.any() and rows.candidate_score.isna().all()
    with pytest.raises(ValueError, match='逐样本'):
        run_stats(tmp_path, samples=sample, engine=2)
    with pytest.raises(ValueError, match='缺失'):
        run_stats(tmp_path, samples=sample[:-1]+[''])


def test_stratification_preserves_cell_composition(tmp_path):
    sample = ['one'] * 20 + ['two'] * 5 + ['one'] * 5 + ['two'] * 20
    result, table = run_stats(tmp_path, samples=sample)
    assert result['sample_count'] == 2 and len(table) == 2
    rows = pd.read_csv(tmp_path/'lr_samples.csv')
    assert rows.eligible.all() and list(rows.source_cells) == [20, 5, 5, 20]


def test_liana_if_available(tmp_path):
    pytest.importorskip('liana')
    result, frame = run_stats(tmp_path, engine=2)
    assert result['engine'].startswith('LIANA+')
    assert set(frame.ligand) == {'CXCL12', 'CCL5'}
    assert (frame.p_value >= .05).all()
    assert (frame.p_adj >= frame.p_value).all()
    expected = (np.log1p(20e4/200)+np.log1p(20e4/180))/2
    assert np.allclose(frame.score, expected)
    assert np.allclose(frame.p_adj, .1)
    _, flat = run_stats(tmp_path, engine=2, flat=True)
    assert len(flat)==4 and (flat.p_value==1).all()


@pytest.mark.skipif(not os.environ.get('BIOHARNESS_RSCRIPT'), reason='optional R installation')
def test_cellchat_if_available(tmp_path):
    result, frame = run_stats(tmp_path, engine=3)
    assert result['engine'].startswith('CellChat')
    assert len(frame) and set(frame.source) == {0,1}
    assert frame.interaction.notna().all()
    assert np.allclose(frame.p_value, (frame.engine_p*19+1)/20)
    assert (frame.loc[frame.score==0,'engine_p']==1).all()
    assert not list(tmp_path.glob('bh-lr-*'))


@pytest.mark.skipif(os.name!='nt', reason='Windows process tree cleanup')
def test_windows_cancellation_kills_downstream_process(tmp_path):
    import ctypes
    from ctypes.wintypes import HANDLE,DWORD,BOOL
    from time import monotonic,sleep
    kernel=ctypes.WinDLL('kernel32',use_last_error=True)
    kernel.OpenProcess.argtypes,kernel.OpenProcess.restype=(DWORD,BOOL,DWORD),HANDLE
    kernel.WaitForSingleObject.argtypes,kernel.WaitForSingleObject.restype=(HANDLE,DWORD),DWORD
    kernel.CloseHandle.argtypes=[HANDLE]
    command=[sys.executable,'-I','-B','-c',
             "import os,time,pathlib; pathlib.Path('child.pid').write_text(str(os.getpid())); time.sleep(30)"]
    # Load only the worker helper in a separate process. The parent test can
    # then terminate that worker exactly as CellJobs.cancel does.
    code=("import sys,json; "
          "from pathlib import Path; "
          "sys.path[:]=json.loads(sys.argv[1]); "
          "from backend.communication_stats import _run_child; "
          "_run_child(sys.argv[2:],Path.cwd(),40)")
    paths=json.dumps([os.path.abspath(p) for p in sys.path])
    process=subprocess.Popen([sys.executable,'-I','-B','-c',code,paths,*command],
                             cwd=tmp_path,creationflags=subprocess.CREATE_NO_WINDOW)
    pid_file=tmp_path/'child.pid'
    handle=None
    try:
        until=monotonic()+35
        while monotonic()<until and process.poll() is None and not (pid_file.is_file() and pid_file.stat().st_size):
            sleep(.03)
        handle=kernel.OpenProcess(0x00100000,False,int(pid_file.read_text()))
        assert handle and kernel.WaitForSingleObject(handle,0)==258
        process.terminate()
        process.wait(timeout=5)
        assert kernel.WaitForSingleObject(handle,3000)==0
    finally:
        if handle:
            kernel.CloseHandle(handle)
        if process.poll() is None:
            process.terminate()
            process.wait(timeout=5)
