"""Read-only discovery and explicit import of standalone scientific outputs."""
import csv, json, math, os, re, shutil, tempfile, zipfile
from pathlib import Path, PurePosixPath
from contextlib import contextmanager
from datetime import datetime, timezone
from . import vault as v, workbench as w
from .gaussian_io import HARTREE2EV

EXT={'.log','.out','.fchk','.fch','.csv','.json','.txt'}
NUM=r'[+-]?(?:\d+(?:\.\d*)?|\.\d+)(?:[eEdD][+-]?\d+)?'

def number(x):
    if isinstance(x,bool):
        raise ValueError('Invalid number')
    f=float(str(x).replace('D','e').replace('d','e'))
    if not math.isfinite(f):
        raise ValueError('Non-finite result / 非有限值')
    return f

def logs(file):
    engine=None
    status='unknown'
    metrics={}
    params={}
    notes=[]
    route=False
    with file.open(encoding='utf-8-sig',errors='replace') as fh:
        for line in fh:
            s=line.strip()
            if not s:continue
            if re.search(r'Entering Gaussian System|Gaussian (?:09|16|03):|Entering Link 1\s*=|^--Link1--|^Link1:\s+Proceeding',s,re.I):
                if engine=='adf':raise ValueError('Mixed engines')
                engine='gaussian'
                if status!='unknown' or s.startswith(('Link1:', '--Link1--')):
                    status='unknown'
                    metrics.clear()
                    params.clear()
            if s.startswith('#') and engine=='gaussian':
                route=True
                params['route']=s[:1200]
                if status!='unknown':
                    status='unknown'
                    metrics.clear()
                continue
            if route:
                if s.startswith('---'):route=False
                else:params['route']=(params['route']+' '+s)[:1200]
            if 'SCF Done:' in s:
                m=re.search(r'SCF Done:\s+E\(([^)]+)\)\s*=\s*('+NUM+r')\s+A\.U\.',s,re.I)
                if m:
                    if engine=='adf':raise ValueError('Mixed engines')
                    engine='gaussian'
                    status='unknown'
                    params['scf_method']=m[1]
                    metrics['SCF']=[number(m[2]),'Hartree']
            if 'Normal termination of Gaussian' in s or 'Error termination' in s and engine=='gaussian':
                engine='gaussian'
                status='done' if 'Normal termination' in s else 'failed'
            if 'Charge transfer integrals relevant for' in s or re.match(r'^V for (hole|electron) transfer\s*:',s,re.I):
                if engine=='gaussian':raise ValueError('Mixed engines')
                engine='adf'
            if engine=='adf':
                m=re.match(r'^V for (hole|electron) transfer\s*:\s*('+NUM+r')\s*(eV|meV|hartree|au|a\.u\.)$',s,re.I)
                if m:
                    key='V_'+m[1].lower()
                    if key in metrics:raise ValueError('Multiple V blocks / 多组耦合，请拆分')
                    metrics[key]=[number(m[2])*{'ev':1000,'mev':1}.get(m[3].lower(),1000*HARTREE2EV),'meV']
                    status='unknown'
                elif re.match(r'^V for (hole|electron) transfer\s*:',s,re.I):
                    raise ValueError('Missing or invalid V unit / 耦合数值或单位不明')
                if re.search(r'\bNORMAL TERMINATION\b',s,re.I) and not re.search('error|not normal',s,re.I):status='done'
                if re.search(r'ERROR TERMINATION|ABNORMAL TERMINATION',s,re.I):status='failed'
    if not engine or (engine=='adf' and not metrics):return None
    if engine=='gaussian':
        notes.append('末步 SCF 能量，不代表相关后能量 / Final-step SCF only')
    else:
        notes.append('带符号有效耦合 V / Signed effective coupling')
    if status!='done':
        notes.append('末步报错或缺少结束标志 / Failed or unconfirmed termination')
        if engine=='gaussian' or status=='failed':metrics.clear()
    return engine,status,metrics,params,notes

def table(file):
    with file.open(encoding='utf-8-sig',newline='') as f:
        reader=csv.DictReader(f)
        names=reader.fieldnames or []
        if len(names)!=len(set(names)):raise ValueError('Duplicate column')
        site=[n for n in ('E_cation_eV','E_anion_eV') if n in names]
        pair=[n for n in ('J_hole_meV','J_electron_meV') if n in names]
        if site and {'frame','mol','res'}<=set(names):kind='sites'
        elif pair and {'frame','i','j'}<=set(names):kind='pairs'
        else:return None
        frames=set()
        seen=set()
        species=set()
        count=0
        for row in reader:
            frame=int(row['frame'])
            if frame<0 or None in row:raise ValueError('Invalid frame or row')
            frames.add(frame)
            if kind=='sites':
                mol=int(row['mol'])
                if mol<0 or (frame,mol) in seen or not row['res'].strip():raise ValueError('Invalid or duplicate site / 位点无效或重复')
                seen.add((frame,mol))
                species.add(row['res'])
            elif min(int(row['i']),int(row['j']))<0:raise ValueError('Invalid pair')
            for k in (site if kind=='sites' else pair):number(row[k])
            count+=1
    if not count:raise ValueError('Empty table')
    notes=['只统计表内覆盖，缺帧与重复近邻需复核 / Coverage only']
    if len(frames)<20:notes.append('短轨迹，未确认收敛 / Short sample')
    return kind,'unknown',{'frames':[len(frames),'count'],kind:[count,'count']},dict(residues=sorted(species),columns=names),notes

def structured(file):
    if file.stat().st_size>128*1024**2:raise ValueError('JSON >128 MiB')
    a=w.read(file)
    if not isinstance(a,dict):return None
    out={}
    notes=[]
    params={}
    def add(k,val,u):
        out[k]=[number(val),u]
    if 'outer' in a and isinstance(a['outer'],dict):
        kind='lambda'
        for carrier in ('hole','electron'):
            entry=a['outer'].get(carrier)
            if not entry or entry.get('median_eV') is None:continue
            add('λ_out_median_'+carrier,entry['median_eV'],'eV')
            for key in ['frames','n_pairs']:
                x=number(entry[key])
                if x<=0 or not x.is_integer():raise ValueError('Invalid count')
                add(key+'_'+carrier,x,'count')
            if number(entry['frames'])<20 or number(entry['n_pairs'])<2:notes.append(carrier+' 样本覆盖不足 / Limited coverage')
        if not out:raise ValueError('Missing λ_out')
        if 'temperature' in a:params['T_K']=number(a['temperature'])
    elif isinstance(a.get('stats'),list) and any(isinstance(s,dict) and 'sigma_total_eV' in s for s in a['stats']):
        kind='film'
        for s in a['stats']:
            key=str(s['state'])+'_'+str(s['res'])
            if 'σ_total_'+key in out:raise ValueError('Duplicate statistics')
            add('σ_total_'+key,s['sigma_total_eV'],'eV')
            add('frames_'+key,s['frames'],'count')
            if number(s['frames'])<20:notes.append('短轨迹 / Short sample')
    elif {'mu_avg','mu_tensor_cm2_Vs','hops'}<=a.keys():
        kind='kmc'
        if a.get('completed') is not True or a.get('unfinished',0) or a['hops']<a.get('target_hops',0):
            return kind,'incomplete',{},params,['KMC 未确认完成 / KMC incomplete']
        add('μ_avg',a['mu_avg'],'cm²/(V·s)')
        if a.get('mu_avg_err') is not None:add('μ_avg_err',a['mu_avg_err'],'cm²/(V·s)')
        add('hops',a['hops'],'count')
    elif 'carriers' in a and 'eht_scale' in a:
        kind='diagnosis'
        for k,b in a['carriers'].items():
            add('J_max_'+k,b['J_max_meV'],'meV')
            add('2|J|/λ_'+k,b['two_J_over_lambda'],'1')
            notes.append(k+' '+b['regime'])
        params={k:a[k] for k in ['T','lambda','eht_scale'] if k in a}
    elif isinstance(a.get('orbitals'),list) and 'iso_au' in a:
        kind='orbital'
        params=dict(spin=a.get('spin','unknown'),iso=number(a['iso_au']))
        for r in a['orbitals']:
            if r['label'] in ('HOMO','LUMO'):add(r['label'],r['energy_eV'],'eV')
        if len(out)==2:add('Δε',out['LUMO'][0]-out['HOMO'][0],'eV')
    else:return None
    if not out:raise ValueError('No finite metrics')
    return kind,'unknown',out,params,notes

def identify(file):
    ext=file.suffix.lower()
    if ext=='.csv':return table(file)
    if ext=='.json':return structured(file)
    if ext in ('.fch','.fchk'):
        from .wavefunction import Wavefunction
        wf=Wavefunction(str(file))
        data={}
        for spin in (('alpha','beta') if wf.open_shell else ('alpha',)):
            vals={o['label']:number(o['energy_eV']) for o in wf.orbitals(spin) if o['label'] in ('HOMO','LUMO')}
            if len(vals)==2:vals['Δε']=vals['LUMO']-vals['HOMO']
            data.update({k+'_'+spin:[val,'eV'] for k,val in vals.items()})
        if not data:raise ValueError('No orbital energies')
        return 'fchk','unknown',data,dict(nalpha=wf.nalpha,nbeta=wf.nbeta),['轨道能量，需结合日志确认终止状态 / Check corresponding log']
    return logs(file)

def linked(p):
    return p.is_symlink() or bool(getattr(p.stat(),'st_file_attributes',0)&1024)

@contextmanager
def sources(src):
    if linked(src):raise ValueError('Linked source')
    if src.is_dir():
        def files():
            def error(e):raise e
            for parent,dirs,names in os.walk(src,onerror=error):
                folder=Path(parent)
                if 'work.json' in names:
                    dirs.clear()
                    yield (folder.relative_to(src)/'work.json').as_posix(),'Use Archive project / 请用归档当前项目'
                    continue
                dirs[:]=sorted(k for k in dirs if not linked(folder/k))
                for n in sorted(names):
                    f=folder/n
                    if f.suffix.lower() in EXT and not linked(f) and f.is_file():
                        yield f.relative_to(src).as_posix(),f
        yield files()
    elif src.suffix.lower()=='.zip':
        with zipfile.ZipFile(src) as z:
            def members():
                seen=set()
                total=0
                for item in z.infolist():
                    name=item.filename
                    if item.is_dir() or Path(name).suffix.lower() not in EXT:continue
                    total+=item.file_size
                    if total>16*1024**3 or len(seen)>=50000:raise ValueError('ZIP limit exceeded')
                    if name in seen:raise ValueError('Duplicate ZIP path / 压缩包内重名')
                    seen.add(name)
                    if name.startswith('/') or '\\' in name or '..' in name.split('/') or ':' in name or (item.external_attr>>28)==10:
                        yield name,'Unsafe ZIP path / 非法路径'
                    elif item.file_size>2*1024**3 or item.flag_bits&1:
                        yield name,'Encrypted or >2 GiB'
                    else:yield name,(z,item)
            yield members()
    elif src.is_file() and src.suffix.lower() in EXT:yield [(src.name,src)]
    else:raise ValueError('Unsupported source / 不支持的文件')

@contextmanager
def materialize(ref):
    if isinstance(ref,str):raise ValueError(ref)
    if isinstance(ref,Path):
        yield ref
        return
    z,item=ref
    with tempfile.TemporaryDirectory() as tmp:
        target=Path(tmp)/('result'+Path(item.filename).suffix.lower())
        with z.open(item) as inp,target.open('xb') as out:
            shutil.copyfileobj(inp,out,1024**2)
        yield target

def describe(f,name,src):
    sha=w.digest(f)
    result=identify(f)
    if not result:return dict(file=name,error='Unknown format / 未识别')
    goal,status,metrics,params,notes=result
    if sha!=w.digest(f):raise ValueError('Changed during scan')
    v.encode([metrics,params,notes])
    rel=PurePosixPath(name)
    label=(rel.parts[0] if len(rel.parts)>1 else src.name if src.is_dir() else src.stem)
    return dict(file=name,material=label,sha=sha,goal=goal,status=status,metrics=metrics,params=params,notes=notes,size=f.stat().st_size)

def scan(source):
    src=Path(source).absolute()
    rows=[]
    with sources(src) as files:
        for name,ref in files:
            try:
                with materialize(ref) as f:rows.append(describe(f,name,src))
            except Exception as e:
                rows.append(dict(file=name,error=str(e) or type(e).__name__))
    return rows

def save_one(db,src,f,row):
    name=row['file']
    material=row['material'].strip()
    if not material:raise ValueError('Material ID required')
    sha=row['sha']
    uid='legacy-'+v.hashtext(v.encode([material,name,sha]))
    if db.execute('SELECT 1 FROM runs WHERE id=?',(uid,)).fetchone():
        v.get(db,uid)
        return 'existing'
    status=row['status']
    grade='incomplete' if status in ('failed','incomplete') or (row['goal']=='gaussian' and status!='done') else 'review'
    issues=['独立历史文件，未核验完整运行环境和输入 / Standalone output, incomplete provenance']
    if status=='unknown':issues.append('无法从单文件确认整项任务成功 / Job completion unverified')
    a=dict(grade=grade,metrics=row['metrics'],issues=issues,notes=row['notes'])
    d=dict(goal=row['goal'],params=row['params'],nodes=[],source=name,inputs={})
    run=dict(id=uid,status=status,preflight={},version='unknown',stages={})
    data=v.encode(dict(project=d,run=run,files={name:sha},assessment=a,material=material,archive_version=w.__version__,
        legacy=dict(source=src.name,relative=name,size=row['size'],imported=datetime.now(timezone.utc).isoformat())))
    v.store(db,f,sha)
    db.execute('INSERT INTO runs VALUES(?,?,?,?,?,?,?)',(uid,material,d['goal'],status,grade,data,v.hashtext(data)))
    db.executemany('INSERT INTO metrics VALUES(?,?,?,?)',[(uid,k,*x) for k,x in a['metrics'].items()])
    return 'added'

def ingest(database,source,rows):
    src=Path(source).absolute()
    dest=Path(database).expanduser().resolve()
    if dest.is_relative_to(src.resolve()):raise ValueError('Database must be outside source / 材料库须放在源目录外')
    selected={r['file']:r for r in rows if 'sha' in r}
    result={k:'rejected: source missing' for k in selected}
    if not selected:return result
    with sources(src) as files,v.connect(dest) as db:
        for name,ref in files:
            if name not in selected:continue
            try:
                with materialize(ref) as f:
                    row=describe(f,name,src)
                    if row.get('sha')!=selected[name]['sha']:raise ValueError('Changed since preview / 预览后文件已改变')
                    row['material']=selected[name]['material']
                    db.execute('BEGIN IMMEDIATE')
                    outcome=save_one(db,src,f,row)
                    db.commit()
                    result[name]=outcome
            except Exception as e:
                db.rollback()
                result[name]='rejected: '+str(e)
    return result

def export(database,uid,dest):
    dest=Path(dest).resolve()
    if dest.exists():raise FileExistsError(str(dest))
    dest.parent.mkdir(exist_ok=True,parents=True)
    with v.connect(database) as db,tempfile.TemporaryDirectory(dir=dest.parent) as tmp:
        a=v.get(db,uid)
        name=a['legacy']['relative']
        ext=Path(name).suffix.lower()
        if ext not in EXT:raise ValueError('Invalid extension')
        folder=Path(tmp)/'export'
        folder.mkdir()
        with (folder/('result'+ext)).open('xb') as out:
            v.stream(db,a['files'][name],out)
        w.write(folder/'origin.json',a)
        folder.rename(dest)
    return str(dest)
