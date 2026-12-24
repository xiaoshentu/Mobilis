"""Finite cell scans on the full three-dimensional TLT Hamiltonian."""
import hashlib
import json
import os
from pathlib import Path
import numpy as np
from . import __version__
from .periodic_tlt import run_record, MAX_SITES
from .sparse_tlt import MAX_SPARSE


def _job(task):
    d,carrier,L,seed,kw,cache=task
    key=json.dumps([__version__,d,carrier,L,seed,kw],sort_keys=True,allow_nan=False)
    tag=hashlib.sha256(key.encode()).hexdigest()
    path=Path(cache)/(tag+'.json')
    if path.exists():
        try:
            obj=json.loads(path.read_text(encoding='utf8'))
            if obj['id']==tag and obj['checksum']==hashlib.sha256(json.dumps(obj['tensor']).encode()).hexdigest():
                return obj['tensor']
        except (ValueError,KeyError,TypeError):
            pass
    stream=int(np.random.SeedSequence([seed,L]).generate_state(1,dtype=np.uint64)[0])
    r=run_record(d,carrier,size=L,seed=stream,mode='full',**kw)
    if 'full' not in r:
        raise ValueError('finite component without periodic transport')
    m=dict(matrix=r['full']['tensor'],trace_se=r.get('trace_se_mu',0.),engine=r['engine'])
    tmp=path.with_suffix('.'+str(os.getpid())+'.tmp')
    tmp.write_text(json.dumps(dict(id=tag,tensor=m,checksum=hashlib.sha256(json.dumps(m).encode()).hexdigest()),allow_nan=False),encoding='utf8')
    tmp.replace(path)
    return m


def point(L,blocks):
    """Average tensors before diagonalization. Each seed is one independent block."""
    x=np.asarray(blocks,float)
    n=len(x)
    if x.shape!=(n,3,3) or n<2 or not np.isfinite(x).all() or not np.allclose(x,x.swapaxes(1,2)):
        raise ValueError('need at least two finite symmetric block tensors')
    mean=x.mean(0)
    p=np.linalg.eigvalsh(mean)[::-1]
    if p[0]<=0 or p[-1]<-1e-9*p[0]:
        raise ValueError('invalid mobility tensor')
    jack=np.linalg.eigvalsh((x.sum(0)-x)/(n-1))[:,::-1]
    se=np.std(jack,axis=0)*np.sqrt(n-1)
    mse=np.linalg.norm(x.std(0,ddof=1))/np.sqrt(n)
    return dict(L=L,blocks=x.tolist(),tensor=mean.tolist(),principal=p.tolist(),
                se=se.tolist(),tensor_se=float(mse))


def _fit(L,y,s,p):
    """Unweighted sensitivity model with independent block-SE propagation."""
    def weights(z):
        return np.linalg.pinv(np.column_stack((np.ones(len(z)),z**(-p))))
    w=weights(L)
    a,b=w@y
    pred=np.array([1.,L[-1]**(-p)])@weights(L[:-1])@y[:-1]
    return dict(power=p,limit=float(a),slope=float(b),se=float(np.linalg.norm(w[0]*s)),
                holdout=float(abs(pred-y[-1])),drop_first=float(abs(weights(L[1:])[0]@y[1:]-a)),
                residual=float(np.max(np.abs(a+b*L**(-p)-y))))


def assess(points,tol=.05):
    """Separate a finite-size plateau from eligibility for a scalar limit."""
    if not 0<tol<1 or not points:
        raise ValueError('need data and 0 < tolerance < 1')
    L=np.array([r['L'] for r in points],float)
    if np.any(np.diff(L)<=0):
        raise ValueError('sizes must increase')
    y=np.array([r['principal'][0] for r in points])
    s=np.array([r['se'][0] for r in points])
    m=np.array([r['tensor'] for r in points])
    ms=np.array([r['tensor_se'] for r in points])
    out=dict(plateau=False,estimate=None,models=[],reasons=[],steps=[])
    why=out['reasons']
    for j in range(1,len(y)):
        out['steps'].append(dict(L=int(L[j]),
          mu_bound=float((abs(y[j]-y[j-1])+2*np.hypot(s[j],s[j-1]))/y[j]),
          tensor_bound=float((np.linalg.norm(m[j]-m[j-1])+2*np.hypot(ms[j],ms[j-1]))/np.linalg.norm(m[j]))))
    if len(y)<3 or min(len(r['blocks']) for r in points)<4:
        why.append('insufficient')
        return out
    out['plateau']=all(max(r['mu_bound'],r['tensor_bound'])<=tol for r in out['steps'][-2:])
    if len(y)<4:
        why.append('insufficient')
        return out
    L,y,s=L[-5:],y[-5:],s[-5:]
    models=out['models']=[_fit(L,y,s,p) for p in (1,2)]
    a,b=[r['limit'] for r in models]
    scale=tol*y[-1]
    if min(a,b)<=0:
        why.append('nonpositive')
    if abs(a-b)>scale:
        why.append('model_spread')
    if max(r['se'] for r in models)*2>scale:
        why.append('sampling')
    if max(r['holdout'] for r in models)>scale:
        why.append('holdout')
    if max(r['drop_first'] for r in models)>scale:
        why.append('window')
    if max(r['residual'] for r in models)>scale:
        why.append('residual')
    if max(abs(a-y[-1]),abs(b-y[-1]))>2*scale:
        why.append('long_range')
    if not why:
        out['estimate']=dict(mu1=(a+b)/2,low=min(r['limit']-2*r['se'] for r in models),
                             high=max(r['limit']+2*r['se'] for r in models))
    return out


def scan(source,out,carrier='both',sizes=None,seeds=(1,2,3,4),workers=1,tol=.05,
         cutoff=4.,T=None,n_real=4,energy=5.,sigma=.3,site_meV=0.,progress=None,engine='dense',probes=12,tail=16.):
    from .audit_batch import _inputs
    from .size_report import save
    from concurrent.futures import ProcessPoolExecutor
    from contextlib import nullcontext
    if carrier not in ('hole','electron','both') or not 0<tol<1 or n_real<1 or workers<1:
        raise ValueError('check carrier, tolerance, realizations and workers')
    if len(set(seeds))!=len(seeds) or len(seeds)<2 or any(type(i)!=int or not 0<=i<2**32 for i in seeds):
        raise ValueError('use at least two distinct unsigned 32-bit seeds')
    if sizes is not None and (not sizes or list(sizes)!=sorted(set(sizes)) or
                              any(type(i)!=int or i<3 for i in sizes)):
        raise ValueError('sizes must be increasing distinct integers >=3')
    if engine not in ('auto','dense','sparse'):
        raise ValueError('unknown engine')
    limit=MAX_SITES if engine=='dense' else MAX_SPARSE
    kw=dict(engine=engine,probes=probes,tail=tail,T=T,n_real=n_real,energy=energy,sigma=sigma,site_meV=site_meV)
    out=Path(out)
    cache=out/'cache'
    cache.mkdir(parents=True,exist_ok=True)
    rows=[]; errors=[]; records=[]
    report=dict(version=__version__,settings=dict(**kw,tolerance=tol,carrier=carrier,sizes=sizes,
                seeds=seeds,cutoff=cutoff),rows=rows,errors=errors)
    from .parallel_limits import worker_count
    workers = worker_count(workers)
    with (ProcessPoolExecutor(max_workers=workers) if workers>1 else nullcontext()) as pool:
        for label,load in _inputs(Path(source),cutoff):
            try:
                d=load()
                json.dumps(d,allow_nan=False)
                cap=max((i for i in range(3,47) if d['n_sites']*i**3<=limit),default=0)
                grid=list(sizes) if sizes is not None else list(range(4,min(8,cap)+1))
                if sizes is None and len(grid)<4 and cap>=3:
                    grid.insert(0,3)
                if not grid or max(grid)>cap:
                    raise ValueError(f'maximum L={cap} under {limit} sites')
                records.append(d)
            except Exception as exc:
                errors.append([label,'input',str(exc)])
                continue
            for c in (['hole','electron'] if carrier=='both' else [carrier]):
                try:
                    meta=run_record(d,c,mode='classify',**kw)
                    if meta['rank']==0:
                        raise ValueError('no periodic paths')
                    if progress:
                        progress(f"{label} {c} L={grid}")
                    opts=kw.copy()
                    if engine=='auto':
                        opts['engine']='sparse' if max(grid)**3*d['n_sites']>MAX_SITES else 'dense'
                    tasks=[(d,c,L,s,opts,str(cache)) for L in grid for s in seeds]
                    values=list(pool.map(_job,tasks) if pool else map(_job,tasks))
                    n=len(seeds)
                    points=[]
                    for i,L in enumerate(grid):
                        blocks=values[i*n:(i+1)*n]
                        pt=point(L,[v['matrix'] for v in blocks])
                        pt['trace_se_mu']=float(np.linalg.norm([v['trace_se'] for v in blocks])/n)
                        pt['engine']=blocks[0]['engine']
                        points.append(pt)
                    result=assess(points,tol)
                    if any(2*p['trace_se_mu']>tol*p['principal'][0] for p in points[-5:]):
                        result.update(plateau=False,estimate=None)
                        result['reasons'].append('trace')
                    rows.append(dict(record=len(records),name=d['name'],carrier=c,model=meta['model'],
                                     T_K=meta['T_K'],warnings=meta['warnings'],rank=meta['rank'],
                                     points=points,**result))
                except Exception as exc:
                    errors.append([label,c,str(exc)])
    if not rows and not errors:
        raise ValueError('no matching inputs')
    return save(report,records,out),report


def _numbers(value):
    return [int(x) for x in value.split(',')]


def command(a):
    path,report=scan(a.source,a.out,a.carrier,a.sizes,a.seeds,a.workers,a.tol,
                     a.cutoff,a.temp,a.realizations,a.htau,a.sigma,a.site_mev,print,a.engine,a.probes,a.tail)
    print(path)
    if report['errors']:
        raise ValueError('incomplete scan, see report.html')


def register(sub):
    p=sub.add_parser('size-scan',help='Full 3D TLT finite-size and extrapolation diagnostics')
    p.add_argument('source',help='CIF, directory, manifest or signed network JSON')
    p.add_argument('--out',required=True,help='reuse the same folder to resume cached blocks')
    p.add_argument('--carrier',choices=['both','hole','electron'],default='both',help='carrier type')
    p.add_argument('--sizes',type=_numbers,help='increasing L, e.g. 4,5,6,7')
    p.add_argument('--seeds',type=_numbers,default=[1,2,3,4],help='comma-separated distinct seeds')
    p.add_argument('--workers',type=int,default=1,help='parallel jobs')
    p.add_argument('--tol',type=float,default=.05,help='relative tolerance, default .05')
    p.add_argument('--temp',type=float,help='temperature in K')
    p.add_argument('--realizations',type=int,default=4,help='per seed and size')
    p.add_argument('--htau',type=float,default=5.,help='inelastic energy in meV')
    p.add_argument('--sigma',type=float,default=.3,help='relative bond fluctuation')
    p.add_argument('--site-mev',type=float,default=0.,help='site standard deviation in meV')
    p.add_argument('--cutoff',type=float,default=4.,help='cutoff in Angstrom')
    from .sparse_tlt import options
    options(p)
    p.set_defaults(func=command)
