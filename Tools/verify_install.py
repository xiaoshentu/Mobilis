"""Install the local wheel, then test imports from a clean directory in a fresh process."""
import ast
import os
from pathlib import Path
import subprocess
import sys
import tempfile
import traceback
import zipfile
from email.parser import BytesParser

CHECK = """
import os,sys
from importlib.metadata import distribution
from pathlib import Path
import mobility_tool as m
print('实际导入版本 / Imported:', m.__version__, flush=True)
print('实际导入位置 / Loaded:', m.__file__, flush=True)
dist=distribution('mobilis')
print('安装记录 / Installed:',dist.version,flush=True)
if m.__version__ != sys.argv[1] or dist.version != sys.argv[1]:
    raise SystemExit('版本不一致 / version mismatch')
if not Path(m.__file__).samefile(dist.locate_file('mobility_tool/__init__.py')):
    raise SystemExit('导入路径与安装记录不一致 / wrong package path')
import numpy, scipy, matplotlib, skimage, networkx
from PIL import Image
if tuple(map(int,sys.argv[1].split('.'))) >= (2,24,1):
    from mobility_tool import workbench, farm, interactive, gui_workbench, vault, gui_vault, legacy, scene3d, gui_scene, gui_start, model_edit, cell_edit, flow, gui_flow, gui_screen, gui_extras, gui, gui_docks
    for name in ('three.min.js','studio3d.html','three.LICENSE','demo_network.json','demo_orbitals.json'):
        if not (Path(m.__file__).parent/'assets'/name).is_file():
            raise SystemExit('Missing viewer component: '+name)
"""
def version(data):
    for node in ast.parse(data).body:
        if isinstance(node,ast.Assign) and any(getattr(n,'id','')=='__version__' for n in node.targets):
            return ast.literal_eval(node.value)
    raise ValueError('Missing __version__')

def run(app, verify_only=False):
    app=app.resolve()
    print('解释器 / Interpreter:',sys.executable,sys.version.split()[0],flush=True)
    print('程序目录 / App:',app,flush=True)
    target=version((app/'mobility_tool/__init__.py').read_bytes())
    print('目标版本 / Target:',target,flush=True)
    wheel=app/'dist'/('mobilis-'+target+'-py3-none-any.whl')
    with zipfile.ZipFile(wheel) as z:
        meta=BytesParser().parsebytes(z.read('mobilis-'+target+'.dist-info/METADATA'))
        if meta['Name'].lower()!='mobilis' or meta['Version']!=target or version(z.read('mobility_tool/__init__.py'))!=target:
            raise RuntimeError('安装文件版本不一致，请重新完整解压。')
    with tempfile.TemporaryDirectory(prefix='mobilis_check_') as folder:
        env=os.environ.copy()
        env.pop('PYTHONPATH',None)
        def call(args, e=env):
            subprocess.run([sys.executable,*args],cwd=folder,env=e,check=True)
        if not verify_only:
            user=[] if sys.prefix!=sys.base_prefix or hasattr(sys,'real_prefix') else ['--user']
            pip=['-m','pip','--disable-pip-version-check','install',*user]
            # Resolve dependencies without forcing upgrades of other scientific packages.
            call([*pip,str(wheel)])
            if os.name=='nt':
                try:
                    call([*pip,'--retries','1','--timeout','10','moderngl>=5.8'])
                except subprocess.CalledProcessError:
                    print('未安装图形加速扩展，将使用 CPU / CPU rendering available')
            try:
                call(['-c',CHECK,target])
            except subprocess.CalledProcessError:
                print('正在修复当前环境的 Mobilis 安装…',flush=True)
                call([*pip,'--force-reinstall','--no-deps',str(wheel)])
        print('独立导入核验 / Clean environment',flush=True)
        call(['-c',CHECK,target])
        if os.environ.get('PYTHONPATH'):
            print('核验原始搜索路径 / Checking original PYTHONPATH',flush=True)
            call(['-c',CHECK,target],os.environ.copy())
    print('[PASS] Mobilis '+target+' 已通过版本与导入路径核验。',flush=True)

if __name__=='__main__':
    try:
        run(Path(sys.argv[1]),'--verify-only' in sys.argv)
    except Exception as exc:
        print('[FAIL] 安装或验证失败，未确认可用。请核对解释器、安装包和环境路径。',flush=True)
        if isinstance(exc,subprocess.CalledProcessError):
            print('Exit code:',exc.returncode)
        else:
            traceback.print_exc()
        sys.exit(1)
