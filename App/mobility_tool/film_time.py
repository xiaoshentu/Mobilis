"""Finite-window site-energy disorder and temporal persistence of low-energy ranks."""
import csv
import numpy as np
from .reference204 import save


def grid(file,carrier):
    col={'hole':'E_cation_eV','electron':'E_anion_eV'}[carrier]
    values={}
    species=set()
    with open(file,encoding='utf-8-sig',newline='') as stream:
        reader=csv.DictReader(stream)
        if not {'frame','mol','res',col}.issubset(reader.fieldnames or []):
            raise ValueError('need frame, mol, res and '+col)
        for r in reader:
            key=int(r['frame']),int(r['mol'])
            if key in values:
                raise ValueError('duplicate frame and molecule')
            values[key]=float(r[col])
            species.add(r['res'].strip())
    fr=sorted({t for t,m in values})
    ids=sorted({m for t,m in values})
    if len(species)!=1 or '' in species or len(fr)*len(ids)!=len(values):
        raise ValueError('need a complete single-species grid')
    if len(fr)<3 or not np.all(np.diff(fr)==1):
        raise ValueError('need at least three consecutive frames')
    return fr,ids,np.array([[values[t,m] for m in ids] for t in fr])


def episodes(mask,ids,frames):
    records=[]
    for j,mol in enumerate(ids):
        changes=np.diff(np.r_[0,mask[:,j].astype(int),0])
        for a,b in zip(np.flatnonzero(changes==1),np.flatnonzero(changes==-1)):
            records.append(dict(mol=mol,start=frames[a],end=frames[b-1],samples=int(b-a),
                                left_censored=int(a==0),right_censored=int(b==len(frames))))
    return records


def analyze(x,frames,ids,q=.05,dt=None,limit=None,draws=999,seed=42):
    x=np.asarray(x,float)
    nt,n=x.shape
    if nt!=len(frames) or n!=len(ids) or nt<3 or n<3 or not np.isfinite(x).all():
        raise ValueError('invalid site grid')
    if not 0<q<.5 or (dt is not None and (not np.isfinite(dt) or dt<=0)):
        raise ValueError('quantile must be in (0, 0.5) and spacing must be positive')
    if not 99<=draws<=10000 or seed<0:
        raise ValueError('use 99 to 10000 permutations and a nonnegative seed')
    limit=min(nt-1,100) if limit is None else limit
    if not 1<=limit<nt:
        raise ValueError('max lag must be 1 through number of frames minus one')
    cut=np.quantile(x,q,axis=1)
    mask=x<cut[:,None]
    k=int(mask[0].sum())
    if k==0 or k!=int(np.ceil(q*(n-1))) or np.any(mask.sum(1)!=k):
        raise ValueError('unresolved tail or tied boundary, change quantile or use more precise energies')
    # Remove a separate offset for each frame, then each molecule's time mean.
    rel=x-x.mean(1,keepdims=True)
    fixed=rel.mean(0)
    fluct=rel-fixed
    total=float(np.mean(rel**2))
    dyn=float(np.mean(fluct**2))
    static=float(np.mean(fixed**2))
    if not np.isclose(total,static+dyn,rtol=1e-10,atol=1e-20):
        raise ArithmeticError('variance decomposition failed')
    lag=[]
    stay=mask.copy()
    for h in range(limit+1):
        m=nt-h
        if h:
            stay=stay[:-1]&mask[h:]
        denom=m*k
        hit=int((mask[:m]&mask[h:]).sum())
        continuous=int(stay.sum())
        a,b=fluct[:m],fluct[h:]
        scale=np.sqrt(np.sum(a*a)*np.sum(b*b))
        corr=float(np.sum(a*b)/scale) if scale>1e-24 else None
        lag.append(dict(lag=h,lag_ps=None if dt is None else h*dt,origins=m,
                        eligible=denom,overlap_sites=hit/m,endpoint=hit/denom,
                        uninterrupted=continuous/denom,returned=(hit-continuous)/denom,
                        fluctuation_acf=corr))
    runs=episodes(mask,ids,frames)
    grouped={i:[] for i in ids}
    for r in runs:
        grouped[r['mol']].append(r['samples'])
    sites=[dict(mol=i,relative_mean_meV=fixed[j]*1000,rms_dynamic_meV=np.sqrt(np.mean(fluct[:,j]**2))*1000,
                tail_frames=int(mask[:,j].sum()),fraction=float(mask[:,j].mean()),
                episodes=len(grouped[i]),longest_samples=max(grouped[i],default=0)) for j,i in enumerate(ids)]
    scans=[dict(frame=t,shift_eV=x[j].mean(),sigma_meV=x[j].std()*1000,
                threshold_eV=cut[j],tail_ids=' '.join(str(ids[u]) for u in np.flatnonzero(mask[j])))
           for j,t in enumerate(frames)]
    # Whole-frame permutations preserve site propensities and within-frame dependence.
    rng=np.random.default_rng(seed)
    overlap=None
    if nt<=1024:
        z=mask.astype(float)
        overlap=z@z.T
    null=np.empty(draws)
    for j in range(draws):
        order=rng.permutation(nt)
        if overlap is not None:
            matches=overlap[order[:-1],order[1:]].sum()
        else:
            matches=(mask[order[:-1]]&mask[order[1:]]).sum()
        null[j]=matches/((nt-1)*k)
    freq=mask.sum(0).astype(float)
    baseline=float((freq@(freq-1))/(nt*(nt-1)*k))
    observed=lag[1]['endpoint']
    s=dict(frames=nt,sites=n,quantile=q,tail_size=k,distinct_tail=int((freq>0).sum()),
           total_meV=1000*np.sqrt(total).item(),static_meV=1000*np.sqrt(static).item(),
           dynamic_meV=1000*np.sqrt(dyn).item(),dynamic_variance_fraction=dyn/total if total else None,
           adjacent=observed,uniform_baseline=k/n,time_shuffle_expected=baseline,
           excess_adjacent=observed-baseline,shuffle025=float(np.quantile(null,.025)),
           shuffle975=float(np.quantile(null,.975)),p_upper=float((1+np.count_nonzero(null>=observed))/(draws+1)),
           lag1_acf=lag[1]['fluctuation_acf'],longest_samples=max(r['samples'] for r in runs),
           left_censored=sum(r['left_censored'] for r in runs),right_censored=sum(r['right_censored'] for r in runs),
           dt_ps=dt,max_lag=limit,permutations=draws,seed=seed,
           warnings=[msg for cond,msg in [(k<5,'few tail sites'),(nt<10,'short series'),
                     (lag[1]['fluctuation_acf'] is None,'undefined dynamic correlation'),
                     (dt is None,'frame lags only')] if cond])
    return s,dict(lags=lag,episodes=runs,sites=sites,frames=scans,
                  permutations=[dict(draw=i,adjacent=float(v)) for i,v in enumerate(null)])


def plot(path,s,tables):
    from matplotlib.figure import Figure
    from matplotlib.backends.backend_agg import FigureCanvasAgg
    fig=Figure(figsize=(11,7),constrained_layout=True)
    FigureCanvasAgg(fig)
    axes=fig.subplots(2,2).ravel()
    teal,navy,red='#00796b','#193a59','#bc552b'
    fig.suptitle('Mobilis    /    Low-energy site persistence     ·     %d sites, %d frames, lower %g%%' %
                 (s['sites'],s['frames'],100*s['quantile']),color=navy,fontsize=15)
    for a in axes:
        for edge in ('top','right'):
            a.spines[edge].set_visible(False)
        a.grid(axis='y',alpha=.15)
        a.set_axisbelow(True)
    l=tables['lags']
    x=[r['lag_ps'] if s['dt_ps'] else r['lag'] for r in l]
    unit='Lag (ps)' if s['dt_ps'] else 'Lag (frames)'
    a=axes[0]
    a.bar(['All','Site means','Fluctuations'],[s[k+'_meV'] for k in ('total','static','dynamic')],color=[navy,teal,red])
    a.set_ylabel('RMS energy (meV)')
    a=axes[1]
    for k,title,c in [('endpoint','At both ends',navy),('uninterrupted','Every sample',teal),('returned','Left and returned',red)]:
        a.plot(x,[r[k] for r in l],'.-',label=title,color=c)
    a.set(xlabel=unit,ylabel='Conditional fraction',ylim=(-.03,1.05))
    a.legend(frameon=False,fontsize=8)
    a=axes[2]
    a.axhline(0,color=navy,lw=.7)
    a.plot(x,[np.nan if r['fluctuation_acf'] is None else r['fluctuation_acf'] for r in l],'.-',color=teal)
    if s['lag1_acf'] is None:
        a.text(.5,.6,'Lag 1 undefined',transform=a.transAxes,ha='center')
    a.set(xlabel=unit,ylabel='Fluctuation autocorrelation',ylim=(-1.05,1.05))
    a=axes[3]
    a.hist([r['adjacent'] for r in tables['permutations']],bins=24,color=navy)
    a.axvline(s['adjacent'],color=red,label='Observed')
    a.set(xlabel='Adjacent retention after frame shuffling',ylabel='Permutations')
    a.legend(frameon=False)
    fig.savefig(path/'persistence.png',dpi=135)


def run(a):
    frames,ids,x=grid(a.sites,a.carrier)
    s,d=analyze(x,frames,ids,a.quantile,a.dt_ps,a.max_lag,a.draws,a.seed)
    s['carrier']=a.carrier
    return save('film_time',[a.sites],d,s,render=plot)


def register(sub):
    p=sub.add_parser('film-time',help='Dynamic disorder and low-energy site persistence in a molecular trajectory')
    p.add_argument('sites',help='site-disorder CSV with persistent molecule IDs')
    p.add_argument('--carrier',choices=['hole','electron'],default='hole',help='carrier energy convention')
    p.add_argument('--quantile',type=float,default=.05,help='lower-tail quantile')
    p.add_argument('--dt-ps',type=float,help='verified spacing between stored frames in ps')
    p.add_argument('--max-lag',type=int,help='maximum lag in frames, default min(100, frames minus one)')
    p.add_argument('--draws',type=int,default=999,help='whole-frame permutations, 99 through 10000')
    p.add_argument('--seed',type=int,default=42,help='random seed')
    p.set_defaults(func=run)
