"""Local, transactionally archived workbench runs. Only trusted local databases."""
import hashlib, json, math, sqlite3, tempfile, shutil, os
from contextlib import contextmanager
from pathlib import Path
from . import workbench as w

def encode(data):
    return json.dumps(data,sort_keys=True,ensure_ascii=False,allow_nan=False)

def hashtext(s):
    return hashlib.sha256(s.encode()).hexdigest()

@contextmanager
def connect(path):
    path=Path(path).expanduser().resolve()
    path.parent.mkdir(parents=True,exist_ok=True)
    db=sqlite3.connect(path,timeout=20)
    try:
        db.execute('PRAGMA trusted_schema=OFF')
        v=db.execute('PRAGMA user_version').fetchone()[0]
        if v==0 and not db.execute('select 1 from sqlite_master').fetchone():
            db.executescript("""
            BEGIN IMMEDIATE;
            CREATE TABLE IF NOT EXISTS runs(id TEXT PRIMARY KEY, material TEXT, goal TEXT,
                status TEXT, label TEXT, data TEXT, checksum TEXT);
            CREATE INDEX IF NOT EXISTS by_material ON runs(material,goal);
            CREATE TABLE IF NOT EXISTS metrics(run TEXT, name TEXT, value REAL, unit TEXT,
                PRIMARY KEY(run,name));
            CREATE TABLE IF NOT EXISTS chunks(sha TEXT, part INTEGER, block BLOB, PRIMARY KEY(sha,part));
            PRAGMA user_version=22600;
            COMMIT;""")
        elif v!=22600:
            raise ValueError('Choose a Mobilis database / 请选择材料库文件')
        with db:
            yield db
    finally:
        db.close()

def unscaled(d):
    """Crystal projects saved before the EHT scale was a parameter were run with scale 1."""
    if d['goal']!='crystal' or 'scale' in d['params']:
        return d
    return dict(d,params=dict(d['params'],scale='1'))

UNSCALED='未缩放 EHT 耦合，迁移率约低 5–7 倍 / Unscaled EHT couplings, mobility about 5–7 times low'

def late_issues(a):
    """Known problems of a record that was archived before they were checked."""
    if unscaled(a['project']) is not a['project'] and UNSCALED not in a['assessment']['issues'] \
            and {'J_max','μ_avg'}&set(a['assessment']['metrics']):
        return [UNSCALED]
    return []

def evaluate(d,r,docs):
    p=d['params']
    metrics={}
    issues=[]
    notes=[]
    def add(k,v,u):
        if type(v) not in (int,float) or not math.isfinite(v):
            raise ValueError('Invalid metric '+k)
        metrics[k]=[v,u]
    if r['status']!='done':
        issues.append('运行未完成，禁止作为最终结果 / Incomplete run')
    if not d.get('source','').strip():
        issues.append('参数来源未填写 / Parameter sources missing')
    if 'snapshot_sha256' not in r:
        issues.append('旧记录缺少完整快照摘要 / Legacy snapshot, partial verification')
    if 'diagnosis.json' in docs:
        a=docs['diagnosis.json']
        b=a['carriers'][p['carrier']]
        add('J_max',b['J_max_meV'],'meV')
        add('2|J|/λ',b['two_J_over_lambda'],'1')
        notes.extend([b['regime'],*a.get('warnings',[]),*b.get('warnings',[])])
        from . import ehtscale
        if ehtscale.is_unit(ehtscale.parse(unscaled(d)['params']['scale'])):
            issues.append(UNSCALED)
        else:
            notes.append('EHT 耦合已乘校准因子 / Calibrated EHT couplings: '+p['scale'])
        notes.append('不含声子。请核对主导二聚体耦合 / No phonons. Check dominant couplings')
        if 'intermediate' in b['regime'].lower() or b['two_J_over_lambda']>=1:
            issues.append('跳跃近似需复核 / Review hopping assumption')
    if 'kmc.json' in docs:
        a=docs['kmc.json']
        add('μ_avg',a['mu_avg'],'cm²/(V·s)')
        if a.get('mu_avg_err') is not None:
            add('μ_avg_err',a['mu_avg_err'],'cm²/(V·s)')
        if not a.get('completed') or a.get('unfinished') or a['hops']<a['target_hops']:
            issues.append('轨迹未完成 / Unfinished trajectories')
        if a['mu_avg']<=0 or a.get('mu_avg_err') is None or not 0<=a['mu_avg_err']<a['mu_avg']:
            issues.append('检查迁移率与误差 / Check mobility and uncertainty')
        notes.append('误差来自本次模拟。改变种子和轨迹长度检验收敛 / Vary seeds and trajectory length')
    if 'network.json' in docs:
        a=docs['network.json']
        add('edges',len(a['edges']),'count')
        notes.append('示例路径不用于估计迁移率 / Illustrative walk only')
    if 'film.json' in docs:
        a=next(s for s in docs['film.json']['stats'] if s['res']=='all' and s['state']==('cation' if p['carrier']=='hole' else 'anion'))
        add('σ_total',a['sigma_total_eV'],'eV')
        add('frames',a['frames'],'count')
        if a['frames']<20:
            issues.append('少于 20 帧，短轨迹 / Short trajectory (<20 frames)')
        s=a.get('sigma_static_eV') or a['sigma_total_eV']      # same limit and wording as film-network
        n=a['n']//max(a['frames'],1)
        from .errorrange import KB_EV,SIGMA_KT_MAX,sigma_interval
        from ._errorrange_text import TEXT
        x=s/(KB_EV*float(p['T']))
        if x>=SIGMA_KT_MAX:
            issues.append(TEXT['v_order'][0].format(x=x))
        ci=sigma_interval(s,n)
        if ci:
            notes.append(TEXT['v_sigma'][0].format(x=500*(ci[1]-ci[0])/1.96,n=n))
        notes.append('帧数不等于独立样本数。检查时间相关与独立形貌 / Check autocorrelation and independent films')
    issues.extend(r.get('notes',[]))      # e.g. outer λ of flexible molecules is an upper bound
    if 'lambda.json' in docs:
        a=docs['lambda.json']['outer'][p['carrier']]
        add('λ_out_median',a['median_eV'],'eV')
        add('pairs',a['n_pairs'],'count')
        add('λ_frames',a['frames'],'count')
        if a['frames']<20 or a['n_pairs']<2 or a['median_eV']<0:
            issues.append('核对外重组能、帧数和近邻覆盖 / Review λ, frames and pair coverage')
        notes.append('外重组能中位数不包含内重组能 / Outer contribution only')
    if 'pair.json' in docs:
        a={x['label']:x['energy_eV'] for x in docs['pair.json']['orbitals']}
        for key in ('HOMO','LUMO'):
            add(key,a[key],'eV')
        gap=a['LUMO']-a['HOMO']
        add('Δε',gap,'eV')
        if gap<=0:
            issues.append('核对轨道占据和自旋 / Check occupation and spin')
        notes.append('同一自旋的轨道能差，不能直接当作光学带隙 / Orbital separation, not optical gap')
    if not metrics:
        notes.append('无可评价的数值 / No scalar result')
    grade='incomplete' if r['status']!='done' else 'review' if issues else 'screen' if metrics else 'visual'
    return dict(grade=grade,metrics=metrics,issues=issues,notes=notes)

def stream(db,sha,out=None):
    h=hashlib.sha256()
    for (data,) in db.execute('SELECT block FROM chunks WHERE sha=? ORDER BY part',(sha,)):
        h.update(data)
        if out is not None:
            out.write(data)
    if h.hexdigest()!=sha:
        raise ValueError('Archive checksum mismatch / 存档数据损坏 '+sha)

def store(db,path,sha):
    if db.execute('SELECT 1 FROM chunks WHERE sha=? LIMIT 1',(sha,)).fetchone():
        stream(db,sha)
        return
    h=hashlib.sha256()
    with path.open('rb') as f:
        for i,b in enumerate(iter(lambda:f.read(1048576),b'')):
            h.update(b)
            db.execute('INSERT INTO chunks VALUES(?,?,?)',(sha,i,b))
    if h.hexdigest()!=sha:
        raise ValueError('Source changed during import / 归档时源文件发生变化')

def capture(db,root,q,material):
    r=w.read(q)
    if r['id']!=q.parent.name or r['status'] not in ('done','failed','paused','interrupted'):
        raise ValueError('Run unavailable / 运行尚未结束或记录无效')
    if Path(r['revision']).name!=r['revision']:
        raise ValueError('Invalid revision')
    f=w.inside(root,'History/'+r['revision']+'.json')
    if not f.exists() and (root/'queue.json').is_file() and 'snapshot_sha256' not in r:
        f=root/'work.json'
    d=w.read(f)
    if d['revision']!=r['revision'] or r.get('snapshot_sha256',w.digest(f))!=w.digest(f):
        raise ValueError('Revision mismatch / 历史参数被修改')
    stages=r['stages']
    if set(w.order(d))!=set(stages) or set(d['inputs'])!=set(w.FILES[d['goal']]):
        raise ValueError('Incomplete project / 项目记录不全')
    paths={}
    w.inside(root,'Inputs')
    for src in w.paths(root,d).values():
        for x in (src.rglob('*') if src.is_dir() else [src]):
            if x.is_file():
                paths[x.relative_to(root).as_posix()]=w.digest(x)
    docs={}
    for n in d['nodes']:
        item=stages[n]
        if item['status'] not in ('done','reused'):
            if r['status']=='done':
                raise ValueError('Inconsistent run status')
            continue
        parents={k:[stages[k]['key'],stages[k]['products']] for k in w.GRAPH[d['goal']][n]}
        if item['key'] not in [w.signature(n,x,parents,r['preflight'],r['version']) for x in (d,unscaled(d))]:
            raise ValueError('Stage signature mismatch / 计算参数不匹配 '+n)
        folder=w.inside(root,item['path'])
        if folder.parent.parent!=root/'Runs' or folder.name!=n:
            raise ValueError('Invalid output path')
        files=w.artifacts(folder,n,d['params'],r['preflight'])
        if files!=item['products']:
            raise ValueError('Result changed / 输出校验失败 '+n)
        for name,sha in files.items():
            paths[(folder/name).relative_to(root).as_posix()]=sha
            if name.endswith('.json'):
                docs[name]=w.read(folder/name)
    a=evaluate(d,r,docs)
    record=dict(project=d,run=r,files=paths,assessment=a,material=material,archive_version=w.__version__)
    old=db.execute('SELECT data,checksum FROM runs WHERE id=?',(r['id'],)).fetchone()
    if old:
        if hashtext(old[0])!=old[1] or any(json.loads(old[0])[k]!=record[k] for k in ('project','run','files','material')):
            raise ValueError('Conflicting run or material / 历史记录或材料标识冲突')
        for sha in set(paths.values()):
            stream(db,sha)
        return 'existing'
    for rel,sha in paths.items():
        store(db,root/rel,sha)
    data=encode(record)
    db.execute('INSERT INTO runs VALUES(?,?,?,?,?,?,?)',(r['id'],material,d['goal'],r['status'],a['grade'],data,hashtext(data)))
    db.executemany('INSERT INTO metrics VALUES(?,?,?,?)',[(r['id'],k,*v) for k,v in a['metrics'].items()])
    return 'added'

def archive(path,root,material):
    root=Path(root).resolve()
    material=material.strip()
    if not material or not (root/'work.json').is_file() or Path(path).expanduser().resolve().is_relative_to(root):
        raise ValueError('Choose a material ID and a local database outside the project / 填写材料编号，数据库放在项目外')
    results={}
    with w.lock(root),connect(path) as db:
        for q in sorted((root/'Runs').glob('*/run.json')):
            try:
                db.execute('BEGIN IMMEDIATE')
                results[q.parent.name]=capture(db,root,w.inside(root,q),material)
                db.commit()
            except Exception as exc:
                db.rollback()
                results[q.parent.name]='rejected: '+str(exc)
    return results

def source_names(db):
    return {uid:json.loads(data)['legacy']['relative'] for uid,data in
            db.execute("SELECT id,data FROM runs WHERE id LIKE 'legacy-%'")}

def search(path,query='',goal='',metric='',low=None,high=None):
    sql="SELECT id,material,goal,status,label FROM runs WHERE (?='' OR goal=?)"
    args=[goal,goal]
    if metric:
        sql+=' AND EXISTS(SELECT 1 FROM metrics WHERE run=runs.id AND name=?'
        args.append(metric)
        for op,v in [('>=',low),('<=',high)]:
            if v is not None:
                sql+=' AND value'+op+'?'
                args.append(float(v))
        sql+=')'
    with connect(path) as db:
        names=source_names(db) if query else {}
        return [row for row in db.execute(sql+' ORDER BY id DESC',args)
                if all(word in (' '.join(row)+' '+names.get(row[0],'')).casefold() for word in query.casefold().split())]

def get(db,uid,verify=True):
    row=db.execute('SELECT data,checksum,material,goal,status,label FROM runs WHERE id=?',(uid,)).fetchone()
    if not row or hashtext(row[0])!=row[1]:
        raise ValueError('Missing or damaged record / 记录不存在或已损坏')
    a=json.loads(row[0])
    if (a['material'],a['project']['goal'],a['run']['status'],a['assessment']['grade'])!=row[2:] or a['run']['id']!=uid:
        raise ValueError('Index mismatch')
    if {k:[v,u] for k,v,u in db.execute('SELECT name,value,unit FROM metrics WHERE run=?',(uid,))}!=a['assessment']['metrics']:
        raise ValueError('Metric index mismatch')
    if verify:
        for sha in set(a['files'].values()):
            stream(db,sha)
    return a

def diff(a,b):
    def flatten(x):
        d=x['project']
        e=x['run']['preflight'].get('environment',{})
        return dict(material=x['material'],source=d.get('source',''),goal=d['goal'],version=x['run']['version'],nodes=d['nodes'],
                    inputs={k:v['sha'] for k,v in d['inputs'].items()},runtime=e.get('runtime'),
                    packages=e.get('packages'),**d['params'])
    x,y=map(flatten,(a,b))
    return {k:[x.get(k),y.get(k)] for k in sorted(set(x)|set(y)) if x.get(k)!=y.get(k)}

def restore(path,uid,target):
    dest=Path(target).resolve()
    if dest.exists():
        raise ValueError('Choose a new folder / 目标目录必须不存在')
    dest.parent.mkdir(exist_ok=True,parents=True)
    with connect(path) as db,tempfile.TemporaryDirectory(dir=dest.parent) as tmp:
        a=get(db,uid)
        if 'legacy' in a:
            raise ValueError('Standalone file: use export / 独立文件请用 export 导出')
        d=a['project']
        base=Path(tmp)/'new'
        data=Path(tmp)/'data'
        for rel,sha in a['files'].items():
            f=w.inside(data,rel)
            f.parent.mkdir(exist_ok=True,parents=True)
            with f.open('xb') as out:
                stream(db,sha,out)
        src={k:w.inside(data,v['file']) for k,v in d['inputs'].items()}
        new=w.save(base,d['goal'],src,unscaled(d)['params'],d['nodes'],d['layout'],source=d.get('source',''))
        if new['inputs']!=d['inputs']:
            raise ValueError('Input inventory mismatch')
        ref=base/'Reference'
        ref.mkdir()
        if (data/'Runs').exists():
            (data/'Runs').rename(ref/'Runs')
        w.write(ref/'origin.json',a)
        if dest.exists():
            raise FileExistsError(str(dest))
        base.rename(dest)
    return str(dest)

def main():
    import argparse
    p=argparse.ArgumentParser()
    p.add_argument('database')
    s=p.add_subparsers(dest='cmd',required=True)
    add=s.add_parser('archive')
    add.add_argument('project')
    add.add_argument('material')
    find=s.add_parser('find')
    for k in ['query','goal','metric']:
        find.add_argument('--'+k,default='')
    for k in ['low','high']:
        find.add_argument('--'+k,type=float)
    for k in ['report','restore','diff']:
        sub=s.add_parser(k)
        sub.add_argument('id')
        if k!='report':
            sub.add_argument('other')
    for k in ('scan','import','export'):
        sub=s.add_parser(k)
        sub.add_argument('source')
        if k=='import':sub.add_argument('--material')
        if k=='export':sub.add_argument('target')
    a=p.parse_args()
    if a.cmd in ('scan','import','export'):
        from . import legacy
        if a.cmd=='export':
            print(legacy.export(a.database,a.source,a.target))
            return
        rows=legacy.scan(a.source)
        if a.cmd=='scan':
            print(json.dumps(rows,ensure_ascii=True,indent=2))
            return
        if a.material:
            for item in rows:item['material']=a.material
        output=legacy.ingest(a.database,a.source,rows)
        skipped={x['file']:x['error'] for x in rows if 'error' in x}
        print(json.dumps(dict(imported=output,skipped=skipped),ensure_ascii=True,indent=2))
        if not output or any(x.startswith('rejected') for x in output.values()):raise SystemExit(2)
        return
    if a.cmd=='archive':
        result=archive(a.database,a.project,a.material)
    elif a.cmd=='find':
        result=search(a.database,a.query,a.goal,a.metric,a.low,a.high)
    elif a.cmd=='restore':
        result=restore(a.database,a.id,a.other)
    else:
        with connect(a.database) as db:
            result=get(db,a.id)
            if a.cmd=='diff':
                result=diff(result,get(db,a.other))
    print(json.dumps(result,ensure_ascii=True,indent=2))
    if a.cmd=='archive' and (not result or any(x.startswith('rejected') for x in result.values())):
        raise SystemExit(2)
if __name__=='__main__':
    main()
