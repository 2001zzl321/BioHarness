"""Select local specialist runtimes without accepting paths or commands from the UI."""
from pathlib import Path
import os
import shutil
import json


def config():
    path=Path(__file__).resolve().parents[2]/'BioHarness.local-engines.json'
    try:
        value=json.loads(path.read_text('utf-8-sig'))
        return value if isinstance(value,dict) else {}
    except (OSError,ValueError):
        return {}


def r_env(package):
    if package not in ('CellChat','MSstats','Seurat','limma'):
        return {}
    cfg=config()
    if package=='MSstats' and cfg.get('msstats_lib') and cfg.get('msstats_r') and not os.environ.get('BIOHARNESS_RSCRIPT'):
        lib=Path(cfg['msstats_lib'])
        exe=Path(cfg['msstats_r'])
        if lib.is_absolute() and exe.is_absolute() and (lib/'MSstats/DESCRIPTION').is_file() and exe.is_file():
            return {'BIOHARNESS_RSCRIPT':str(exe),'R_LIBS_USER':str(lib)}
    explicit = os.environ.get('BIOHARNESS_RSCRIPT')
    if explicit:
        return {'BIOHARNESS_RSCRIPT':explicit}
    found = shutil.which('Rscript')
    if found:
        return {'BIOHARNESS_RSCRIPT':found}
    if os.name == 'nt':
        # Prefer the installation containing the requested package. R versions
        # have different binary interfaces, so do not merge their libraries.
        for parent in (Path.home()/'R',Path(os.environ.get('ProgramFiles',r'C:\Program Files'))/'R'):
            for base in sorted(parent.glob('R-4.*'), reverse=True):
                script = base/'bin/Rscript.exe'
                if script.is_file() and (base/'library'/package/'DESCRIPTION').is_file():
                    return {'BIOHARNESS_RSCRIPT':str(script.resolve())}
    return {}


def omics_python(default, engine, root):
    if engine not in ('totalvi','squidpy'):
        return default
    explicit = os.environ.get('BIOHARNESS_OMICS_PYTHON') or config().get('omics_python')
    if explicit:
        return explicit
    return default
