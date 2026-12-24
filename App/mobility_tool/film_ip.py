"""Paired vertical IP jobs and matched, molecule-level statistics."""
import csv
import re
import json
import os
import subprocess
from collections import defaultdict
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor
import numpy as np
from . import filmconf as fc
from .film_design import widths
from .result_archive import Run,digest

STATES=('neutral','cation','neutral_emb','cation_emb')


def generate(a):
    from .cli import _parse_species
    from .morphology import read_gro
    species=_parse_species(a.species)
    if len(species)!=1 or min(a.molecules,a.frames)<2 or a.radius<=0 or a.nproc<1:
        raise ValueError('one species, >=2 molecules and frames, positive radius and cores required')
    sp=next(iter(species.values()))
    if any('neutral charges: built-in' in n or 'no ESP fit' in n for n in sp['notes']):
        raise ValueError('explicit fitted neutral charges required for embedding')
    if not np.isfinite(sp['q0']).all() or abs(sum(sp['q0']))>.01:
        raise ValueError('invalid neutral charges')
    frames=read_gro(a.gro)
    if len(frames)<a.frames:
        raise ValueError('not enough MD frames')
    ids=np.linspace(0,len(frames)-1,a.frames,dtype=int)
    levels=fc.eht_levels([frames[i] for i in ids],species)
    by=defaultdict(list)
    for r in levels:
        r['frame']=int(ids[r['frame']])
        by[r['mol']].append(r)
    if len(by)<a.molecules or any(len(v)!=a.frames for v in by.values()):
        raise ValueError('unbalanced trajectory or too few molecules')
    sampled=np.random.default_rng(a.seed).choice(sorted(by),a.molecules,replace=False)
    picks=[r for i in sorted(sampled) for r in by[i]]
    root=Path(a.export)
    root.mkdir(parents=True,exist_ok=False)
    method,basis=a.level.split('/',1)
    fc.export_conformers(str(root),frames,species,picks,method,basis,a.nproc,a.mem,a.radius,
                         'box' if a.bulk else None,STATES[:2],hole_only=True)
    config=dict(seed=a.seed,radius_A=a.radius,level=a.level,nproc=a.nproc,mem=a.mem,
                bulk=a.bulk,trajectory_sha256=digest(Path(a.gro)),jobs=len(picks)*4)
    (root/'ip_settings.json').write_text(json.dumps(config,indent=1),encoding='utf8')
    print(root,config)


def energy(path):
    if not path.is_file():
        return None
    text=path.read_text(errors='replace')
    normal=text.rfind('Normal termination of Gaussian')
    if normal<0 or normal<max(text.rfind('Error termination'),text.rfind('Entering Gaussian System'),text.rfind('SCF Done:')):
        return None
    values=re.findall(r'SCF Done:\s+E\(\S+\)\s*=\s*([+-]?[\d.]+(?:[EeDd][-+]?\d+)?)',text)
    if not values:
        return None
    x=float(values[-1].replace('D','E').replace('d','e'))
    return x if np.isfinite(x) else None


def _value(folder,state,exe):
    inp=folder/(state+'.gjf')
    for ext in ('.log','.out'):
        path=folder/(state+ext)
        if path.exists() and (not inp.exists() or path.stat().st_mtime_ns>=inp.stat().st_mtime_ns):
            value=energy(path)
            if value is not None:
                return value
    if exe is None or not inp.is_file():
        return None
    env=os.environ.copy()
    scratch=folder/('scratch_'+state)
    scratch.mkdir(exist_ok=True)
    env.update(GAUSS_SCRDIR=str(scratch),GAUSS_EXEDIR=str(exe.parent),PATH=str(exe.parent)+os.pathsep+env.get('PATH',''))
    output=folder/(state+'.log')
    if output.exists():
        import time
        output.rename(folder/(state+'.'+str(time.time_ns())+'.old'))
    result=subprocess.run([str(exe),inp.name,output.name],cwd=folder,env=env)
    return energy(output) if result.returncode==0 else None


def summarize(samples):
    by=defaultdict(list)
    for r in samples:
        by[r['mol']].append(r)
    usable=[v for v in by.values() if len(v)>1]
    if len(usable)<3:
        return dict(status='insufficient')
    result=dict(status='paired',used_molecules=len(usable))
    for k in ['gas','embedded','difference']:
        arrays=[np.array([r[k] for r in group])*1000 for group in usable]
        result[k]=widths([x.mean() for x in arrays],[x.std(ddof=1) for x in arrays],list(map(len,arrays)))
    return result


def collect(a):
    root=Path(a.folder).resolve()
    with (root/'conformers.csv').open(encoding='utf-8-sig') as f:
        rows=list(csv.DictReader(f))
    if not rows or len({r['res'] for r in rows})!=1 or len({int(r['conf']) for r in rows})!=len(rows) or len({(int(r['frame']),int(r['mol'])) for r in rows})!=len(rows):
        raise ValueError('empty, mixed or duplicated conformers')
    exe=Path(a.g16).resolve() if a.g16 else None
    if a.workers<1 or (exe and not exe.is_file()):
        raise ValueError('check workers and g16.exe path')
    run=Run('paired_ip')
    def work(r):
        folder=root/("conf_%03d"%int(r['conf']))
        if not folder.resolve().is_relative_to(root):
            raise ValueError('invalid job directory')
        e=[_value(folder,k,exe) for k in STATES]
        result=dict(mol=int(r['mol']),frame=int(r['frame']),conf=int(r['conf']),res=r['res'],
                    missing=[k for k,v in zip(STATES,e) if v is None])
        if not result['missing']:
            gas=(e[1]-e[0])*fc.HARTREE2EV
            emb=(e[3]-e[2])*fc.HARTREE2EV
            result.update(gas=gas,embedded=emb,difference=emb-gas)
        return result
    lock=root/'.paired_ip_running'
    if exe:
        lock.mkdir()
    try:
        with ThreadPoolExecutor(a.workers) as pool:
            values=list(pool.map(work,rows))
    finally:
        if exe:
            lock.rmdir()
    valid=[v for v in values if not v['missing']]
    report=dict(complete=len(valid),requested=len(rows),units='eV',stats=summarize(valid),rows=values,
                input_sha256=digest(root/'conformers.csv'))
    if (root/'ip_settings.json').exists():
        report['settings']=json.loads((root/'ip_settings.json').read_text(encoding='utf8'))
    (run.path/'paired.json').write_text(json.dumps(report,indent=1,allow_nan=False),encoding='utf8')
    with (run.path/'paired.csv').open('w',encoding='utf-8-sig',newline='') as f:
        w=csv.DictWriter(f,fieldnames='res conf frame mol gas embedded difference missing'.split())
        w.writeheader()
        for v in values:
            w.writerow(dict(v,missing='|'.join(v['missing'])))
    bad=len(valid)<len(rows)
    print(run.finish('partial' if bad else 'complete'),report['stats'])
    if bad:
        raise ValueError('incomplete conformers; see paired.csv')


def register(sub):
    p=sub.add_parser('film-ip-export',help='Sample an MD trajectory and prepare four vertical-IP jobs per conformer')
    p.add_argument('--gro',required=True,help='MD trajectory GRO')
    p.add_argument('--species',nargs='+',required=True,help='residue=batch folder with fitted charges')
    p.add_argument('--export',required=True,help='new input folder')
    p.add_argument('--bulk',action='store_true',help='periodic along z as well as x and y')
    p.add_argument('--molecules',type=int,default=12,help='number of molecules sampled without replacement')
    p.add_argument('--frames',type=int,default=4,help='frames per molecule')
    p.add_argument('--seed',type=int,default=1,help='random seed')
    p.add_argument('--radius',type=float,default=15.,help='embedding radius in Angstrom')
    p.add_argument('--level',default='wB97XD/6-31G(d)',help='Gaussian method/basis')
    p.add_argument('--nproc',type=int,default=8,help='cores per job')
    p.add_argument('--mem',default='8GB',help='memory per job')
    p.set_defaults(func=generate)
    p=sub.add_parser('film-ip',help='Read matched gas and embedded IP. Pass --g16 to execute missing input jobs.')
    p.add_argument('folder',help='directory containing conformers.csv')
    p.add_argument('--g16',help='optional g16.exe path for missing jobs')
    p.add_argument('--workers',type=int,default=1,help='parallel jobs')
    p.set_defaults(func=collect)
