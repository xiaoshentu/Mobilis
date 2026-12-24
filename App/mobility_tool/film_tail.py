"""Spatial and transport controls on a fixed, orthorhombic bulk snapshot."""
import numpy as np
from scipy.spatial import cKDTree
from . import filmkmc as K
from .filmcoupling import read_pairs_csv
from .reference204 import save


def snapshot(sites, pairs, carrier, frame, energy):
    st = K.STATE[carrier]
    rows = [r for r in sites if energy == 'mean' or r['frame'] == frame]
    fr = sorted({r['frame'] for r in rows})
    if frame not in fr or len({r['res'] for r in rows}) != 1:
        raise ValueError('need single-species sites including requested frame')
    ids = sorted({r['mol'] for r in rows})
    obs = {(r['frame'], r['mol']): r.get(st, np.nan) for r in rows}
    if len(ids)<4 or len(obs)!=len(rows) or len(rows)!=len(ids)*len(fr):
        raise ValueError('duplicate or incomplete site grid, or fewer than four sites')
    values = np.array([[obs[t,m] for m in ids] for t in fr])
    if not np.isfinite(values).all():
        raise ValueError('missing or nonfinite energy')
    pp = [p for p in pairs if p['frame']==frame]
    if not pp:
        raise ValueError('no pairs for requested frame')
    seen=set()
    for p in pp:
        i,j=p['i'],p['j']
        if i==j or i not in ids or j not in ids or any(p[k]!=rows[0]['res'] for k in ('res_i','res_j')):
            raise ValueError('incompatible species or molecule index')
        key=(i,j,*p['image']) if i<j else (j,i,*[-v for v in p['image']])
        if key in seen:
            raise ValueError('duplicate or reversed image')
        seen.add(key)
    net=K.build_network(rows,pp,carrier,frames='single',frame=frame)
    if len(net['i'])!=len(pp) or not all(np.isfinite(net[k]).all() for k in ('pos','r','J2')):
        raise ValueError('merged pairs or nonfinite network')
    net['eps']=values.mean(axis=0)
    img=np.array([p['image'] for p in pp])
    dr=net['pos'][net['j']]-net['pos'][net['i']]
    delta=net['r']-dr
    if np.linalg.matrix_rank(img)!=3:
        raise ValueError('all three independent bulk image directions required')
    box=(img*delta).sum(0)/(img**2).sum(0)
    err=float(np.max(abs(delta-img*box)))
    if min(box)<=0 or err>0.01 or np.any(np.linalg.norm(net['r'],axis=1)<1e-6):
        raise ValueError('inconsistent frame, nonorthogonal cell or invalid hop vectors')
    check_winding(net,img)
    # Restore exact periodic closure instead of transporting rounding errors.
    net['r']=dr+img*box
    return net,box,err,fr


def check_winding(net,img):
    edges=[[] for _ in net['mol']]
    for i,j,v,w in zip(net['i'],net['j'],img,net['J2']):
        if w>0:
            edges[i].append((j,v))
            edges[j].append((i,-v))
    shifts={0:np.zeros(3,dtype=int)}
    stack=[0]
    cycles=[]
    while stack:
        i=stack.pop()
        for j,v in edges[i]:
            end=shifts[i]+v
            if j not in shifts:
                shifts[j]=end
                stack.append(j)
            elif np.any(end!=shifts[j]):
                cycles.append(end-shifts[j])
    if len(shifts)!=len(edges) or not cycles or np.linalg.matrix_rank(cycles)!=3:
        raise ValueError('positive couplings must form one connected 3D spanning network')


def radial(pos,e,box,step,draws,seed):
    radius=min(box)/2
    if step<=0 or not np.isfinite(step) or not 2<=radius/step<=10000:
        raise ValueError('choose a positive bin width giving 2 to 10000 bins in half a box')
    ij=cKDTree(pos%box,boxsize=box).query_pairs(radius,output_type='ndarray')
    if not len(ij):
        raise ValueError('no site pairs inside half box')
    i,j=ij.T
    d=pos[i]-pos[j]
    dist=np.linalg.norm(d-box*np.rint(d/box),axis=1)
    if min(dist)<1e-6:
        raise ValueError('coincident sites')
    nb=int(np.ceil(radius/step))
    bins=np.minimum((dist/step).astype(int),nb-1)
    count=np.bincount(bins,minlength=nb)
    z=e-e.mean()
    if z.std()<1e-12:
        raise ValueError('constant energies have undefined spatial correlation')
    z=z/z.std()
    def calc(x):
        return np.bincount(bins,x[i]*x[j],minlength=nb)/np.maximum(count,1)
    corr=calc(z)
    rng=np.random.default_rng(seed)
    null=np.array([calc(rng.permutation(z)) for _ in range(draws)])
    lo,hi=np.quantile(null,[.025,.975],axis=0)
    rows=[]
    for b in np.flatnonzero(count):
        rows.append(dict(left_A=b*step,right_A=min(radius,(b+1)*step),
                         mean_A=float(dist[bins==b].mean()),pairs=int(count[b]),
                         C=float(corr[b]),shuffle025=float(lo[b]),shuffle975=float(hi[b])))
    return rows


def length(rows):
    # Operational decay length relative to first populated, resolved positive shell.
    good=[r for r in rows if r['pairs']>=30]
    if not good or good[0]['C']<=max(0,good[0]['shuffle975']):
        return None
    base=good[0]
    target=base['C']/np.e
    for a,b in zip(good,good[1:]):
        if not np.isclose(a['right_A'],b['left_A']):
            break
        if b['C']<=target:
            return float(a['mean_A']-base['mean_A']+(b['mean_A']-a['mean_A'])*(a['C']-target)/(a['C']-b['C']))
    return None


def solve(net,e,T,lam):
    n=dict(net,eps=e)
    i,j,r,k=K.edge_rates(n,lam,0,T,model='marcus')
    if not np.isfinite(k).all() or len(k)!=2*np.count_nonzero(net['J2']):
        raise ValueError('rate overflow or underflow')
    res=K.exact_mobility(n,i,j,r,k,T)
    if res['components']!=1:
        raise ValueError('disconnected positive-rate network')
    mu=np.diag(res['mu_tensor_cm2_Vs'])
    if not np.isfinite(mu).all() or mu.mean()<=0:
        raise ValueError('invalid transport solution')
    pi=np.exp(-(e-e.min())/(K.KB_EV*T))
    pi/=pi.sum()
    return float(mu.mean()),mu,pi,np.bincount(i,k,minlength=len(e))


def analyze(net,box,T,lam,q,step,draws,seed):
    if not np.isfinite([T,lam,q]).all() or min(T,lam)<=0 or not 0<q<.5 or draws<20 or draws>10000 or seed<0:
        raise ValueError('positive temperature and lambda, 0<q<0.5, 20..10000 draws and nonnegative seed required')
    e=net['eps']
    bins=radial(net['pos'],e,box,step,draws,seed)
    cut=float(np.quantile(e,q))
    mask=e<cut
    cap=np.maximum(e,cut)
    if not mask.any() or cap.std()<1e-12:
        raise ValueError('tail not resolved at selected quantile')
    scaled=(e-e.mean())*cap.std()/e.std()+e.mean()
    mu,xyz,pi,escape=solve(net,e,T,lam)
    clipped=solve(net,cap,T,lam)[0]
    matched=solve(net,scaled,T,lam)[0]
    rng=np.random.default_rng(np.random.SeedSequence([seed,1]))
    shuffle=[dict(draw=k,mu=solve(net,rng.permutation(e),T,lam)[0]) for k in range(draws)]
    lo,med,hi=np.quantile([v['mu'] for v in shuffle],[.025,.5,.975])
    sites=[dict(mol=m,E_eV=float(e[i]),tail=int(mask[i]),equilibrium=float(pi[i]),
                escape_per_s=float(escape[i]),mean_wait_ps=float(1e12/escape[i]))
           for i,m in enumerate(net['mol'])]
    s=dict(n=len(e),edges=len(net['i']),sigma_meV=float(e.std(ddof=1)*1000),
           depth_meV=float((np.median(e)-cut)*1000),threshold_eV=cut,
           tail_n=int(mask.sum()),tail_occupation=float(pi[mask].sum()),
           effective_sites=float(1/(pi@pi)),decay_from_first_shell_A=length(bins),
           mu_xyz=xyz.tolist(),mu=mu,mu_clipped=clipped,mu_scaled=matched,
           sigma_clipped_meV=float(cap.std(ddof=1)*1000),clip_ratio=clipped/mu,
           clip_vs_scaled=clipped/matched,shuffle025=float(lo),shuffle_median=float(med),
           shuffle975=float(hi),original_over_shuffle=float(mu/med))
    return s,dict(radial=bins,sites=sites,shuffles=shuffle)


def run(a):
    n,box,err,frames=snapshot(K.read_sites(a.sites),read_pairs_csv(a.pairs),a.carrier,a.frame,a.energy)
    s,tables=analyze(n,box,a.temperature,a.lam,a.quantile,a.bin_width,a.draws,a.seed)
    s.update(box_A=box.tolist(),closure_error_A=err,energy_frames=frames,
             model='zero-field Marcus, trace/3, cm^2/(V s)',**{k:getattr(a,k) for k in
             ('frame','energy','carrier','temperature','lam','quantile','bin_width','draws','seed')})
    return save('film_tail',[a.sites,a.pairs],tables,s,render=plot)


def register(sub):
    p=sub.add_parser('film-tail',help='Spatial disorder and tail transport controls on one orthorhombic bulk graph')
    p.add_argument('sites',help='site-disorder CSV')
    p.add_argument('pairs',help='film-couplings CSV from the same structure')
    p.add_argument('--carrier',choices=['hole','electron'],default='hole',help='carrier energy convention')
    p.add_argument('--frame',type=int,default=0,help='fixed graph and position frame')
    p.add_argument('--energy',choices=['mean','snapshot'],default='mean',help='average energies by molecule or use graph frame')
    p.add_argument('--lam',type=float,required=True,help='total Marcus reorganization energy in eV')
    p.add_argument('--temperature',type=float,default=300,help='temperature in K')
    p.add_argument('--quantile',type=float,default=.05,help='lower-tail fraction before ties')
    p.add_argument('--bin-width',type=float,default=2,help='radial shell width in Angstrom')
    p.add_argument('--draws',type=int,default=100,help='permutations per control')
    p.add_argument('--seed',type=int,default=42,help='random seed')
    p.set_defaults(func=run)

def plot(path,s,tables):
    from matplotlib.figure import Figure
    from matplotlib.backends.backend_agg import FigureCanvasAgg
    fig=Figure(figsize=(11,7),facecolor='white',constrained_layout=True)
    FigureCanvasAgg(fig)
    axes=fig.subplots(2,2).ravel()
    green='#087c74'; navy='#163655'; orange='#bb5429'
    fig.suptitle('Mobilis   /   Energy tails and transport     ·     %s, %g K, frame %d, %s energies' %
                 (s['carrier'],s['temperature'],s['frame'],s['energy']),color=navy,fontsize=15)
    for ax in axes:
        ax.spines['top'].set_visible(False)
        ax.spines['right'].set_visible(False)
        ax.tick_params(colors=navy)
        ax.grid(axis='y',alpha=.15)
        ax.set_axisbelow(True)
    sites=tables['sites']
    a=axes[0]
    e=np.array([r['E_eV'] for r in sites])
    a.hist((e-np.median(e))*1000,bins=25,color=green)
    a.axvline(-s['depth_meV'],color=orange,label='lower %g%% threshold'%(s['quantile']*100))
    a.set(xlabel='Energy relative to median (meV)',ylabel='Sites')
    a.legend(frameon=False)
    a=axes[1]
    r=tables['radial']
    x=[b['mean_A'] for b in r]
    a.fill_between(x,[b['shuffle025'] for b in r],[b['shuffle975'] for b in r],
                   color='#dceae9',label='95% permutation range')
    a.plot(x,[b['C'] for b in r],'o-',color=green,ms=4)
    a.axhline(0,color=navy,lw=.7)
    a.set(xlabel='Separation (Å)',ylabel='Energy correlation')
    a.legend(frameon=False)
    a=axes[2]
    prob=np.array([r['equilibrium'] for r in sites])
    a.plot(np.arange(1,len(e)+1),np.cumsum(prob[e.argsort()]),color=green)
    a.scatter([s['tail_n']],[s['tail_occupation']],color=orange,label='tail occupancy %.2f%%'%(100*s['tail_occupation']))
    a.set(xscale='log',xlabel='Sites ranked by increasing energy',ylabel='Cumulative equilibrium probability',ylim=(0,1.05))
    a.legend(frameon=False,loc='lower right')
    a=axes[3]
    for k,key in enumerate(['mu','mu_scaled','mu_clipped','shuffle_median']):
        a.scatter(k,s[key],color=[navy,green,orange,navy][k],s=55)
    a.vlines(3,s['shuffle025'],s['shuffle975'],color=navy)
    a.set_xticks(range(4))
    a.set_xticklabels(['Original','Scaled','Clipped','Permuted'])
    a.set(yscale='log',ylabel='Mobility (cm²/V s)',xlim=(-.5,3.5))
    a.set_title('Clipped / scaled = %.3g'%(s['clip_vs_scaled']),color=navy)
    fig.savefig(path/'diagnosis.png',dpi=135)
