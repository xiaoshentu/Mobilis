"""Portable, append-only run directories for source builds and installed packages."""
import datetime
import hashlib
import json
import os
import platform
import sys
import tempfile
from pathlib import Path
from importlib.metadata import version, PackageNotFoundError

ROOT=Path(__file__).resolve().parents[1]


def home():
    if os.environ.get('MOBILIS_RESULTS'):
        return Path(os.environ['MOBILIS_RESULTS']).resolve()
    if (ROOT/'tests/run_all.py').is_file() and (ROOT/'pyproject.toml').is_file():
        return ROOT/'Test_Results'
    return Path.home()/'Mobilis'/'Test_Results'


def _version():
    for line in Path(__file__).with_name('__init__.py').read_text(encoding='utf8').splitlines():
        if line.startswith('__version__ ='):
            return line.split('"')[1]
    return 'unknown'


def _dependencies():
    data={}
    for name in ['numpy','scipy','matplotlib']:
        try:
            data[name]=version(name)
        except PackageNotFoundError:
            pass
    return data


def _write(path,data):
    tmp=path.with_suffix('.tmp')
    tmp.write_text(json.dumps(data,ensure_ascii=False,indent=2,allow_nan=False),encoding='utf8')
    tmp.replace(path)


def digest(path):
    h=hashlib.sha256()
    with path.open('rb') as f:
        for chunk in iter(lambda:f.read(1048576),b''):
            h.update(chunk)
    return h.hexdigest()


class Run:
    def __init__(self,kind):
        base=home()
        base.mkdir(parents=True,exist_ok=True)
        now=datetime.datetime.now(datetime.timezone.utc)
        self.path=Path(tempfile.mkdtemp(prefix=now.strftime('%Y%m%dT%H%M%SZ_')+kind+'_',dir=str(base)))
        self.meta=dict(kind=kind,test_script=os.environ.get('MOBILIS_TEST_SCRIPT'),version=_version(),utc=now.isoformat(),python=platform.python_version(),
                       system=platform.system(),dependencies=_dependencies(),status='incomplete',tests=[])
        self.update()

    def update(self):
        _write(self.path/'manifest.json',self.meta)

    def record(self,script,result,seconds,extra=()):
        name=Path(script).name
        log=self.path/(name+'.log')
        text=result.stdout+'\n--- stderr ---\n'+result.stderr
        for root in sorted({str(ROOT),ROOT.as_posix()},key=len,reverse=True):
            text=text.replace(root,'.')
        text=text.replace(sys.base_prefix,'<python>')
        log.write_text(text,encoding='utf8')
        self.meta['tests'].append(dict(script=name,script_sha256=digest(Path(script)),
            exit_code=result.returncode,seconds=round(seconds,4),unexpected=list(extra)))
        self.update()

    def finish(self,status):
        self.meta.update(status=status,sha256={p.name:digest(p) for p in sorted(self.path.iterdir())
                         if p.is_file() and p.name!='manifest.json'})
        self.update()
        return self.path


def archive(kind,folder,names,errors):
    import shutil
    run=Run(kind)
    for name in names:
        shutil.copyfile(Path(folder)/name,run.path/name)
    run.meta['errors']=len(errors)
    return run.finish('partial' if errors else 'complete')


def single(result):
    run=Run('gui_tlt')
    _write(run.path/'transport.json',result)
    return run.finish('complete')
