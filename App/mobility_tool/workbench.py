"""Managed, portable research projects. Commands come only from the built-in recipes."""
import csv, hashlib, json, math, os, platform, shutil, subprocess, sys, tempfile, time, uuid
from pathlib import Path
from contextlib import contextmanager
from importlib import metadata
from . import __version__
from .parallel_limits import worker_count

FILES = {'crystal':['cif'], 'film':['gro','species','pairs'], 'orbital':['fchk']}
DEFAULT = {
 'crystal':dict(T='300',lh='',le='',carrier='hole',cutoff='4',steps='3000',walkers='2000',seed='1',scale='bench'),
 'film':dict(T='300',res='',frames='20',jobs='2',minimum='5',carrier='hole',radius='20'),
 'orbital':dict(iso='0.035',width='1600',spin='alpha',spacing='0.16',columns='2',cm='17.8',dpi='600')}
# Required upstream products. Independent branches can be reordered or disabled.
GRAPH={'crystal':{'diagnose':[], 'network':[], 'kmc':['diagnose']},
       'film':{'sites':[], 'lambda':['sites']},
       'orbital':{'orbitals':[], 'surfaces':[], 'plate':['orbitals']}}
FIELDS={'diagnose':'T lh le cutoff scale','network':'carrier T cutoff seed scale','kmc':'T carrier cutoff steps walkers seed scale',
        'sites':'frames res jobs radius carrier','lambda':'minimum T res carrier',
        'orbitals':'iso width spin spacing','surfaces':'iso spin spacing','plate':'columns cm dpi'}
PRODUCTS={'diagnose':['diagnosis.json'],'kmc':['kmc.json'],'sites':['film_sites.csv','film.json','film.png'],
          'lambda':['lambda.json'],'network':['network.html','network.json','crystal.png'],
          'orbitals':['pair.png','pair_HOMO.png','pair_LUMO.png','pair.json'],
          'surfaces':['orbitals.html'],'plate':['figure.png','figure.pdf','layout.json']}
def uid():
    return time.strftime('%Y%m%d-%H%M%S-')+uuid.uuid4().hex[:10]

def read(p):
    return json.loads(Path(p).read_text(encoding='utf-8'))

def write(p,data):
    p=Path(p)
    tmp=p.with_name('.'+uuid.uuid4().hex+'.tmp')
    try:
        tmp.write_text(json.dumps(data,ensure_ascii=False,indent=2,allow_nan=False),encoding='utf8')
        for wait in (.05,.1,.2,.4,.8,1.6,None):
            try:
                os.replace(tmp,p)
                break
            except PermissionError:      # another program is reading the file (Windows sharing rule)
                if wait is None:
                    raise
                time.sleep(wait)
    finally:
        tmp.unlink(missing_ok=True)

def digest(p):
    h=hashlib.sha256()
    with p.open('rb') as f:
        for buf in iter(lambda:f.read(1048576),b''):
            h.update(buf)
    return h.hexdigest()

def inventory(p):
    if not p.exists() or p.is_symlink():
        raise ValueError('Missing or linked input / 文件缺失或为链接 '+str(p))
    if p.is_file():
        if not p.stat().st_size:
            raise ValueError('Empty file / 空文件 '+str(p))
        return {p.name:digest(p)}
    result={}
    for f in sorted(p.rglob('*')):
        if f.is_symlink() or getattr(f,'is_junction',lambda:False)():
            raise ValueError('Linked path '+str(f))
        if f.is_file():
            result[f.relative_to(p).as_posix()]=digest(f)
    if not result:
        raise ValueError('Empty directory / 空目录 '+str(p))
    return result

def inside(root,rel):
    p=root/rel
    if not p.resolve().is_relative_to(root.resolve()):
        raise ValueError('Path outside project / 路径超出项目目录')
    return p

@contextmanager
def lock(root):
    # Kernel releases this lock even after a crash. Do not unlink the shared inode.
    with (root/'.active').open('a+b') as f:
        if not f.tell():
            f.write(b'0'); f.flush()
        f.seek(0)
        try:
            if os.name=='nt':
                import msvcrt
                msvcrt.locking(f.fileno(),msvcrt.LK_NBLCK,1)
            else:
                import fcntl
                fcntl.flock(f,fcntl.LOCK_EX|fcntl.LOCK_NB)
        except OSError as e:
            raise ValueError('Project busy / 项目正在运行或目录不支持锁定') from e
        yield

def load(root):
    d=read(Path(root)/'work.json')
    if d.get('schema')!=1 or d.get('goal') not in GRAPH:
        raise ValueError('Invalid Mobilis workspace')
    if d['goal']=='crystal':
        d['params'].setdefault('scale','1')     # projects saved before 2.24.2 used unscaled couplings
    return d

def order(d):
    graph=GRAPH[d['goal']]
    nodes=d['nodes']
    if not nodes or len(nodes)!=len(set(nodes)) or set(nodes)-set(graph):
        raise ValueError('Invalid or duplicate stages / 任务节点无效')
    for i,n in enumerate(nodes):
        if not set(graph[n])<=set(nodes[:i]):
            raise ValueError(n+' requires / 缺少前置节点 '+', '.join(graph[n]))
    return nodes

def save(root,goal,inputs,params,nodes=None,layout=None,revision=None,source=""):
    root=Path(root).resolve()
    if not root.name or goal not in FILES:
        raise ValueError('Choose a dedicated project folder')
    root.mkdir(exist_ok=True,parents=True)
    with lock(root):
        exists=(root/'work.json').exists()
        if exists:
            old=load(root)
            if old['revision']!=revision or old['goal']!=goal:
                raise ValueError('Reopen the project / 项目已变化，请重新打开')
        elif any(x.name not in ('.active','Inputs') for x in root.iterdir()):
            raise ValueError('Use an empty project directory / 请使用空目录')
        if set(params)-set(DEFAULT[goal]):
            raise ValueError('Unknown parameter')
        d=dict(schema=1,goal=goal,revision=uid(),version=__version__,source=source,layout=layout or {},
               params={**DEFAULT[goal],**params},nodes=list(GRAPH[goal]) if nodes is None else nodes,inputs={})
        order(d)
        for key in FILES[goal]:
            if not str(inputs.get(key,'')).strip():
                continue
            src=Path(inputs[key]).expanduser().resolve()
            if src.is_dir()!=(key=='species') or src in (root,*root.parents):
                raise ValueError('Invalid input / 输入路径不正确 '+str(src))
            inv=inventory(src)
            fp=hashlib.sha256(json.dumps(inv,sort_keys=True).encode()).hexdigest()
            dest=inside(root,Path('Inputs')/key/fp[:16]/src.name)
            if not dest.exists():
                dest.parent.mkdir(parents=True,exist_ok=True)
                if src.is_dir():
                    shutil.copytree(src,dest)
                else:
                    shutil.copy2(src,dest)
            if inventory(dest)!=inv:
                raise ValueError('Snapshot changed / 输入快照已变化，请重新导入')
            d['inputs'][key]=dict(file=dest.relative_to(root).as_posix(),sha=fp)
        for name in ('Runs','History'):
            inside(root,name).mkdir(exist_ok=True)
        write(root/'History'/(d['revision']+'.json'),d)
        write(root/'work.json',d)
    return d

def memory():
    try:
        if os.name=='nt':
            import ctypes
            class M(ctypes.Structure):
                _fields_=[('length',ctypes.c_uint32),('load',ctypes.c_uint32),('total',ctypes.c_uint64),('avail',ctypes.c_uint64),('rest',ctypes.c_uint64*5)]
            m=M(); m.length=ctypes.sizeof(m)
            if ctypes.windll.kernel32.GlobalMemoryStatusEx(ctypes.byref(m)):
                return m.avail
        elif Path('/proc/meminfo').exists():
            return int(next(x for x in Path('/proc/meminfo').read_text().splitlines() if x.startswith('MemAvailable:')).split()[1])*1024
    except (OSError,ValueError,StopIteration,AttributeError):
        pass
    return None

def resources(path,jobs=1):
    path=Path(path)
    while not path.exists() and path!=path.parent:
        path=path.parent
    if not path.is_dir():
        raise ValueError('Output directory required')
    with tempfile.NamedTemporaryFile(dir=path):
        pass
    cpu=getattr(os,'process_cpu_count',os.cpu_count)() or 1
    free=shutil.disk_usage(path).free
    if free<1024**2:
        raise ValueError('Insufficient disk / 磁盘空间不足')
    mem=memory()
    return dict(cpu=cpu,requested=int(jobs),effective=worker_count(jobs,cpu),
                ram_available_GiB=round(mem/2**30,2) if mem else None,disk_free_GiB=round(free/2**30,2))

def environment(root):
    info=dict(version=__version__,executable=sys.executable,module=str(Path(__file__).resolve()),
              runtime=platform.python_version(),packages={})
    for pkg in ('numpy','scipy','networkx','matplotlib','scikit-image','Pillow'):
        info['packages'][pkg]=metadata.version(pkg)
    # Check the environment a separate job launched outside App would see.
    with tempfile.TemporaryDirectory() as tmp:
        proc=subprocess.run([sys.executable,'-c','import mobility_tool as m;print(m.__version__);print(m.__file__)'],
                            cwd=tmp,encoding='utf8',errors='replace',capture_output=True,
                            env=dict(os.environ,PYTHONIOENCODING='utf-8'),timeout=35)
        info['external']=proc.stdout.strip().splitlines()[-2:] if not proc.returncode else []
    return info

def paths(root,d):
    out={}
    for k,record in d['inputs'].items():
        if k not in FILES[d['goal']]:
            raise ValueError('Unknown input')
        p=inside(root/'Inputs',Path(record['file']).relative_to('Inputs'))
        if hashlib.sha256(json.dumps(inventory(p),sort_keys=True).encode()).hexdigest()!=record['sha']:
            raise ValueError(k+' input changed / 输入被修改，请重新导入')
        out[k]=p
    return out

def check(root,d=None):
    root=Path(root).resolve()
    d=d or load(root)
    report=dict(errors=[],warnings=[],goal=d['goal'])
    try:
        nodes=order(d)
        p=d['params']
        if set(p)!=set(DEFAULT[d['goal']]) or not all(isinstance(x,str) for x in p.values()):
            raise ValueError('Invalid project parameters')
        if any(not str(p[k]).strip() for k in p):
            raise ValueError('Missing parameter / 参数未填写 '+', '.join(k for k in p if not str(p[k]).strip()))
        for k in set(' '.join(FIELDS[n] for n in nodes).split()) | ({'lh','le'} if 'network' in nodes else set()):
            v=p[k]
            if k=='scale':
                from . import ehtscale
                ehtscale.parse(v)
                continue
            if k in ('carrier','spin','res'):
                if k=='res' and (not v.strip() or '=' in v):
                    raise ValueError('Missing residue / 请指定残基名')
                continue
            if not math.isfinite(float(v)) or float(v)<0 or (k!='seed' and not float(v)):
                raise ValueError('Invalid value / 参数无效 '+k)
            if k in ('jobs','frames','minimum','steps','walkers','seed','width','columns','dpi'):
                int(v)
        if p.get('carrier','hole') not in ('hole','electron') or p.get('spin','alpha') not in ('alpha','beta'):
            raise ValueError('Invalid carrier or spin')
        report['resources']=r=resources(root,p.get('jobs',1))
        for name in ('Inputs','History','Runs'):
            inside(root,name)
        if d['goal']=='film' and not 1<=int(p['jobs']):
            raise ValueError('jobs >= 1')
        report['environment']=e=environment(root)
        if not e['external'] or e['external'][0]!=__version__:
            report['warnings'].append('External jobs may load another release / 外部作业版本不匹配或未安装，请运行 Tools/Install.bat')
        if r['effective']!=r['requested']:
            report['warnings'].append('Workers adjusted / 并行上限调整 %s → %s'%(r['requested'],r['effective']))
        if r['disk_free_GiB']<1 or (r['ram_available_GiB'] or 99)<2:
            report['warnings'].append('Low free memory or disk / 内存或磁盘余量低')
        files=paths(root,d)
        for k in FILES[d['goal']]:
            if k=='pairs' and 'lambda' not in nodes:
                continue
            if k not in files:
                raise ValueError('Missing input / 缺少输入 '+k)
        if d['goal']=='crystal':
            from .crystal import read_cif,find_molecules
            mol=find_molecules(read_cif(str(files['cif'])))
            if not mol:
                raise ValueError('No molecules')
            report['molecules']=len(mol)
            from . import ehtscale
            if ehtscale.is_unit(ehtscale.parse(p['scale'])):
                report['warnings'].append('Unscaled EHT couplings, mobility about 5–7 times low. Set EHT scale to bench / 耦合未校准，迁移率约低 5–7 倍，建议把“EHT 耦合校准”改为 bench')
            if 'kmc' in nodes:
                if int(p['walkers'])<2:
                    raise ValueError('walkers >= 2')
                report['warnings'].append('KMC is a hopping model. Review diagnosis / KMC 假定跳跃输运，请核对机制诊断')
        elif d['goal']=='film':
            from .morphology import read_gro
            from .filmexc import load_species,map_film
            from .filmcoupling import read_pairs_csv
            nf=int(p['frames'])
            frames=read_gro(str(files['gro']))[-nf:]
            if len(frames)!=nf:
                raise ValueError('Not enough frames / 轨迹帧数不足')
            species=load_species(str(files['species']))
            state='cation' if p['carrier']=='hole' else 'anion'
            if state not in species['dq']:
                raise ValueError('Missing charge state / 缺少电荷态 '+state)
            report['warnings']+=species.get('notes',[])
            counts=[len(map_film(f,{p['res']:species})) for f in frames]
            if not counts[0] or len(set(counts))>1 or any(set(f['resname'])!={p['res']} for f in frames):
                raise ValueError('Inconsistent single-species trajectory / 残基或数量不一致')
            report.update(frames=nf,molecules=counts[0],sites=sum(counts))
            r['effective']=min(r['effective'],sum(counts))
            import numpy as np
            if any(not np.array_equal(f['resid'],frames[0]['resid']) or f['names']!=frames[0]['names']
                   or not np.all(np.isfinite(f['X'])) for f in frames):
                raise ValueError('Inconsistent trajectory topology or coordinates / 分子顺序或坐标异常')
            if nf<20:
                report['warnings'].append('Short trajectory / 短轨迹不足以证明统计收敛')
            if 'lambda' in nodes:
                pairs=read_pairs_csv(str(files['pairs']))
                if not 2<=int(p['minimum'])<=nf or not pairs or any(
                        not 0<=q['frame']<nf or not 0<=min(q['i'],q['j'])<=max(q['i'],q['j'])<counts[0]
                        or q['res_i']!=p['res'] or q['res_j']!=p['res'] for q in pairs):
                    raise ValueError('Check pair frames, indices and species / 核对近邻表帧号、分子编号和残基')
        else:
            from .wavefunction import Wavefunction
            w=Wavefunction(str(files['fchk']))
            occ=w.nalpha if p['spin']=='alpha' else w.nbeta
            if not 0<occ<w.nmo:
                raise ValueError('Occupied and vacant orbitals required')
            if p['spin']=='beta' and not w.open_shell:
                raise ValueError('No beta channel / 无独立 beta 轨道')
            if not .08<=float(p['spacing'])<=.35 or not 320<=int(p['width'])<=5000:
                raise ValueError('Spacing 0.08–0.35 Å, width 320–5000 px')
            if 'plate' in nodes and not (1<=int(p['columns'])<=2 and 4<=float(p['cm'])<=30 and 72<=int(p['dpi'])<=900):
                raise ValueError('Columns 1–2, width 4–30 cm, dpi 72–900')
            report['orbitals']=w.nmo
    except Exception as exc:
        report['errors'].append(str(exc) or type(exc).__name__)
    return report

def execute_stage(name,p,files,parents,folder,workers):
    # Run in a fresh interpreter in the stage's own output directory.
    from .cli import main
    f={k:str(v) for k,v in files.items()}
    if name=='diagnose':
        main(['diagnose',f['cif'],'--lam-h',p['lh'],'--lam-e',p['le'],'--temp',p['T'],'--cutoff',p['cutoff'],
              '--no-phonons','--eht-scale',p['scale'],'--json','diagnosis.json'])
    elif name=='kmc':
        main(['kmc',f['cif'],'--lam',p['lh' if p['carrier']=='hole' else 'le'],'--carrier',p['carrier'],
              '--temp',p['T'],'--cutoff',p['cutoff'],'--steps',p['steps'],'--walkers',p['walkers'],
              '--seed',p['seed'],'--eht-scale',p['scale'],'--json','kmc.json'])
    elif name=='sites':
        main(['site-disorder','--gro',f['gro'],'--species',p['res']+'='+f['species'],'--frames',p['frames'],
              '--z-period','box','--radius',p['radius'],'--states','cation' if p['carrier']=='hole' else 'anion',
              '--jobs',str(workers),'--temperature',p['T'],'--out','film'])
    elif name=='lambda':
        main(['film-lambda','--species',p['res']+'='+f['species'],'--sites',str(Path(parents['sites'])/'film_sites.csv'),
              '--pairs',f['pairs'],'--temperature',p['T'],'--min-frames',p['minimum'],'--out','lambda'])
    elif name=='orbitals':
        main(['orbital-fig',f['fchk'],'--studio','--spin',p['spin'],'--width',p['width'],'--iso',p['iso'],
              '--spacing',p['spacing'],'--out','pair.png'])
    elif name=='plate':
        from .figpanel import compose
        images=[Path(parents['orbitals'])/('pair_'+k+'.png') for k in ('HOMO','LUMO')]
        settings=dict(width_cm=float(p['cm']),cols=int(p['columns']),dpi=int(p['dpi']))
        for ext in ('png','pdf'):
            compose(images,'figure.'+ext,**settings)
        write('layout.json',dict(settings,panels=[x.name for x in images]))
    elif name in ('network','surfaces'):
        from .interactive import network,orbitals
        if name=='network':
            network(f['cif'],p,Path(folder))
        else:
            orbitals(f['fchk'],p,Path(folder))
    else:
        raise ValueError('Unknown stage')

def artifacts(folder,n,p,report):
    files={}
    for name in PRODUCTS[n]:
        x=folder/name
        if not x.is_file() or x.is_symlink() or not x.stat().st_size:
            raise ValueError('Missing output / 缺少结果 '+name)
        if x.suffix=='.json' and not read(x):
            raise ValueError('Empty result '+name)
        if x.suffix=='.png':
            from PIL import Image
            with Image.open(x) as im:
                im.verify()
        files[name]=digest(x)
    if n=='sites':
        keys=set()
        with (folder/'film_sites.csv').open(encoding='utf-8-sig') as fh:
            for row in csv.DictReader(fh):
                k=(int(row['frame']),int(row['mol']))
                if k in keys or not 0<=k[0]<report['frames'] or not 0<=k[1]<report['molecules'] or row['res']!=p['res'] or not math.isfinite(float(row['E_cation_eV' if p['carrier']=='hole' else 'E_anion_eV'])):
                    raise ValueError('Invalid or duplicate site / 位点无效或重复')
                keys.add(k)
        if len(keys)!=report['sites']:
            raise ValueError('Incomplete sites / 位点数不完整')
    if n=='lambda':
        item=read(folder/'lambda.json')['outer'].get(p['carrier'],{})
        if not item.get('n_pairs') or not math.isfinite(item['median_eV']):
            raise ValueError('No eligible pairs / 未找到满足要求的近邻对')
    return files

def geometry_note(folder):
    geo=read(folder/'film.json').get('geometry',{})
    flexible=sorted(r for r,g in geo.items() if g['geometry']=='md')
    if flexible:
        return ('Flexible molecule, MD coordinates used: outer λ also counts intramolecular vibrations (upper bound) / '
                '柔性分子使用了 MD 坐标，外重组能含分子内振动，只能作上限：'+', '.join(flexible))
    return None

def signature(n,d,parents,report,version=__version__):
    keys=set(FIELDS[n].split())
    if n=='network':
        keys.add('lh' if d['params']['carrier']=='hole' else 'le')
    if n=='sites':
        keys.add('T')
    inputs={'sites':['gro','species'],'lambda':['pairs','species'],'plate':[]}.get(n,list(d['inputs']))
    spec=[version,report['environment']['packages'],n,{k:d['params'][k] for k in keys if k in d['params']},
          {k:d['inputs'][k]['sha'] for k in inputs},parents]
    return hashlib.sha256(json.dumps(spec,sort_keys=True).encode()).hexdigest()

def history(root):
    for q in sorted((Path(root)/'Runs').glob('*/run.json'),reverse=True):
        try:
            v=read(q)
            if isinstance(v,dict) and isinstance(v.get('stages'),dict):
                yield q,v
        except (OSError, ValueError):
            continue

def cached(root,n,sig,p,report):
    for q,v in history(root):
        item=v['stages'].get(n,{})
        if item.get('status')!='done' or item.get('key')!=sig:
            continue
        try:
            path=inside(root,q.parent/n)
            if artifacts(path,n,p,report)==item['products']:
                return path,item['products']
        except (OSError,KeyError,ValueError,TypeError):
            continue
    return None

def run(root,fresh=False,notify=None,stop=None,expected=None,max_workers=None):
    root=Path(root).resolve()
    with lock(root):
        d=load(root)
        order(d)
        inside(root,'Runs')
        if expected and d['revision']!=expected:
            raise ValueError('Workspace changed / 请重新打开项目')
        for q,prior in history(root):
            if prior.get('status')=='running':
                prior['status']='interrupted'
                for x in prior['stages'].values():
                    if x['status']=='running':
                        x['status']='interrupted'
                write(q,prior)
        folder=inside(root,'Runs')/uid()
        folder.mkdir(parents=True)
        report=check(root,d)
        if max_workers and not report["errors"]:
            report["resources"]["effective"]=min(max_workers,report["resources"]["effective"])
        state=dict(version=__version__,snapshot_sha256=digest(root/"work.json"),id=folder.name,revision=d['revision'],status='running',fresh=fresh,
                   preflight=report,stages={n:dict(status='pending') for n in d['nodes']})
        def update():
            write(folder/'run.json',state)
            if notify:
                notify(json.loads(json.dumps(state)))
        update()
        current=None
        try:
            if report['errors']:
                raise ValueError('; '.join(report['errors']))
            files=paths(root,d)
            p=d['params']
            finished={}
            for n in order(d):
                if stop is not None and stop.is_set():
                    state['status']='paused'
                    break
                current=state['stages'][n]
                parents=GRAPH[d['goal']][n]
                sig=signature(n,d,{k:[state['stages'][k]['key'],state['stages'][k]['products']] for k in parents},report)
                current.update(key=sig,status='running')
                update()
                hit=None if fresh else cached(root,n,sig,p,report)
                if hit:
                    out,products=hit
                else:
                    out=folder/n
                    out.mkdir()
                    current['path']=out.relative_to(root).as_posix()
                    update()
                    payload=[n,p,{k:str(v) for k,v in files.items()},{k:str(finished[k]) for k in parents},str(out),report['resources']['effective']]
                    code='import sys,json;sys.path.insert(0,sys.argv[1]);from mobility_tool.workbench import execute_stage;execute_stage(*json.loads(sys.stdin.buffer.read()))'
                    env=dict(os.environ,PYTHONUTF8='1',MPLBACKEND='Agg',OMP_NUM_THREADS='1',MKL_NUM_THREADS='1',OPENBLAS_NUM_THREADS='1')
                    env.pop('MOBILIS_PARSE_ONLY',None)
                    with (out/'stage.log').open('wb') as log:
                        proc=subprocess.run([sys.executable,'-u','-c',code,str(Path(__file__).resolve().parents[1])],
                            input=json.dumps(payload).encode(),cwd=out,env=env,stdout=log,stderr=subprocess.STDOUT)
                    if proc.returncode:
                        raise ValueError(n+' failed / 运行失败 '+(out/'stage.log').read_text(errors='replace')[-560:])
                    paths(root,d)
                    products=artifacts(out,n,p,report)
                finished[n]=out
                if n=='sites':
                    note=geometry_note(out)
                    if note and note not in state.setdefault('notes',[]):
                        state['notes'].append(note)
                current.update(status='reused' if hit else 'done',path=out.relative_to(root).as_posix(),products=products)
                update()
            else:
                state['status']='done'
        except Exception as exc:
            state.update(status='failed',error=str(exc))
            if current is not None:
                current.update(status='failed')
        update()
        return state

def action(a):
    root=Path(a.file).resolve()
    if a.action=='workspace':
        settings=dict(kv.split('=',1) for kv in a.set)
        inputs={k:settings.pop(k) for k in FILES[a.goal] if k in settings}
        nodes=a.nodes.split(',') if a.nodes else None
        if (root/'work.json').is_file():        # change only what was given
            d=load(root)
            inputs={k:settings.pop(k) for k in FILES[d['goal']] if k in settings} | inputs
            inputs={**{k:str(v) for k,v in paths(root,d).items() if k not in inputs},**inputs}
            source=settings.pop('source',d.get('source',''))
            value=save(root,d['goal'],inputs,{**d['params'],**settings},nodes or d['nodes'],d.get('layout'),d['revision'],source=source)
        else:
            value=save(root,a.goal,inputs,settings,nodes,source=settings.pop('source',''))
    elif a.action=='inspect':
        value=check(root)
    elif a.action in ('resume','fresh'):
        value=run(root,fresh=a.action=='fresh')
    elif a.action=='history':
        value=[s for _,s in history(root)]
    else:
        from . import farm
        if a.action=='enqueue':
            if not a.queue:
                raise ValueError('--queue required')
            value=str(farm.submit(root,a.queue,a.capacity,a.ram))
        elif a.action=='worker':
            value=str(farm.worker(root,a.capacity,a.once))
        elif a.action=='release':
            value=farm.release(root)
        else:
            value=farm.list_queue(root)
    print(json.dumps(value,indent=2,ensure_ascii=True))
    if isinstance(value,dict) and (value.get('errors') or value.get('status')=='failed'):
        raise SystemExit(2)
