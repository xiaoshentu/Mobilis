"""3-D Gaussian TLT and matched comparisons with a layer on the same torus."""
import math
import numpy as np
from .periodic_layer import physical_edges, select_axes, layer_edges
from .network_audit import graph_from_record, ranks
from .frametlt import tlt_L2
from .mobility import KB_EV, HBAR_EVS

MAX_SITES = 1500


def analyze_graph(graph, sigma=.3):
    """sigma is relative or an original-edge-indexed map of absolute eV widths."""
    if not isinstance(sigma,dict) and (not math.isfinite(sigma) or sigma<0):
        raise ValueError("invalid relative disorder")
    entries = physical_edges(graph)
    if not entries or not np.isfinite(np.array([e[2] for e in graph['edges']],float)).all():
        raise ValueError("missing bonds or invalid Cartesian displacement")
    rms_edges = []
    widths = []
    for k,(i,j,v,w,m,t) in enumerate(graph["edges"]):
        s = float(sigma[k]) if isinstance(sigma,dict) else float(sigma)*abs(w)
        if not math.isfinite(s) or s < 0 or not math.isfinite(w):
            raise ValueError("non-finite coupling or invalid disorder")
        widths.append(s)
        rms_edges.append((i,j,v,math.hypot(w,s),m,t))
    weighted = dict(graph,edges=rms_edges)
    axes = select_axes(weighted,entries)
    layer = layer_edges(weighted,axes,entries)
    full_rank = ranks(weighted,entries)
    retained_rank = ranks(weighted,layer)
    strong = {str(k):ranks(weighted,entries,k/100) for k in (35,50,70)}
    power = {k:rms_edges[k][3]**2 for k,t in entries}
    total = math.fsum(power.values())
    if not total:
        raise ValueError("no nonzero coupling or fluctuation")
    included = {k for k,t in layer}
    loss = math.fsum(w for k,w in power.items() if k not in included)/total
    rank = max(full_rank)
    flags = []
    if any(x==0 for x in full_rank):
        flags.append("finite_sites")
    if any(a<min(2,b) for a,b in zip(retained_rank,full_rank)):
        flags.append("rank_loss")
    if not rank:
        rule = "finite"
    elif loss==0:
        rule = "exact_layer"
    elif rank<3 or loss>.01 or max(strong["35"])==3 or flags:
        rule = "full"
    else:
        rule = "verify_layer"
    info = dict(rank=rank,rank_per_site=full_rank,layer_rank_per_site=retained_rank,
                strong_ranks=strong,rank50=max(strong['50']),plane=''.join('abc'[a] for a in axes),
                total=len(entries),retained=len(layer),lost_power=loss,flags=flags,rule=rule,
                excluded=[k for k,t in entries if k not in included])
    return info,entries,widths


def _links(graph,entries,sizes):
    """Map cells to unique undirected links. Reject any periodic alias before allocation."""
    n=graph["n_sites"]
    cells=np.indices(sizes).reshape(3,-1).T
    src=[]; dst=[]
    for k,t in entries:
        i,j=graph['edges'][k][:2]
        src.append(n*np.arange(len(cells))+i)
        dst.append(n*np.ravel_multi_index(((cells+t)%sizes).T,sizes)+j)
    a,b=np.array(src).T.ravel(),np.array(dst).T.ravel()
    keys=np.minimum(a,b)*(n*len(cells))+np.maximum(a,b)
    if np.any(a==b) or len(np.unique(keys))!=len(keys):
        raise ValueError("periodic bonds alias in this supercell; increase --size")
    return a,b


def _plan(graph,entries,size,limit=MAX_SITES):
    n=graph["n_sites"]
    if size is not None:
        if isinstance(size,int):
            size=(size,)*3
        if len(size)!=3 or any(type(x) is not int or x<3 for x in size):
            raise ValueError("three cell counts >=3 required")
        sizes=tuple(size)
    else:
        side=max(3,round((512/n)**(1/3)))
        sizes=(side,)*3
    while True:
        if math.prod(sizes)*n>limit:
            raise ValueError(f"3D TLT limit {limit} sites; choose a smaller non-aliasing cell")
        try:
            return sizes,_links(graph,entries,sizes)
        except ValueError:
            if size is not None:
                raise
            sizes=tuple(x+1 for x in sizes)


def _stats(samples):
    mean=samples.mean(axis=0)
    val,vec=np.linalg.eigh(mean)
    return dict(tensor=mean.tolist(),principal=val[::-1].tolist(),directions=vec[:,::-1].T.tolist())


def _jk(x):
    return (x.sum(axis=0)-x)/(len(x)-1)


def _se(x):
    return float(np.sqrt((len(x)-1)*np.mean((x-x.mean())**2)))


def _relative(a,b):
    return float(100*(a/b-1)) if b>0 else None


def calculate(graph,carrier,T=300.,energy=5.,sigma=.3,size=None,n_real=8,seed=1,
              mode='compare',site_meV=0.,engine='dense',probes=12,tail=16.):
    """Shared cell-by-bond disorder and site energies, principal values after averaging."""
    if carrier not in ('hole','electron') or mode not in ('classify','adaptive','full','compare'):
        raise ValueError("invalid carrier or mode")
    if (not all(math.isfinite(x) for x in (T,energy,site_meV)) or min(T,energy)<=0
            or site_meV<0 or type(n_real) is not int or n_real<1 or type(seed) is not int or seed<0):
        raise ValueError("check temperature, energy, disorder, count and seed")
    out,entries,widths=analyze_graph(graph,sigma)
    out.update(carrier=carrier,T_K=T,energy_meV=energy,mode=mode)
    if mode=='classify' or out['rule']=='finite':
        out['selected']='none'
        return out
    from .sparse_tlt import MAX_SPARSE, operators, sparse_L2
    if engine not in ('dense','sparse','auto'):
        raise ValueError("unknown engine")
    sizes,(a,b)=_plan(graph,entries,size,MAX_SITES if engine=='dense' else MAX_SPARSE)
    nc=math.prod(sizes)
    n=nc*graph['n_sites']
    out.update(sizes=sizes,n_sites=n,n_real=n_real,seed=seed,site_meV=site_meV)
    excluded=set(out['excluded'])
    mask=np.tile([k in excluded for k,t in entries],nc)
    vectors=np.tile(np.array([graph["edges"][k][2] for k,t in entries],float),(nc,1))
    sparse=engine=='sparse' or (engine=='auto' and n>MAX_SITES)
    out['engine']='sparse' if sparse else 'dense'
    if sparse:
        out.update(probes=probes,tail=tail,diagnostics=[])
    else:
        D=np.zeros((n,n,3))
        D[a,b]=vectors
        D[b,a]=-vectors
    means=np.array([graph['edges'][k][3] for k,t in entries])
    sd=np.array([widths[k] for k,t in entries])
    rng=np.random.default_rng(seed)
    scale=1e-16/(2*KB_EV*T*(HBAR_EVS/(energy*.001)))
    full=[]; cut=[]
    compare=(mode=="compare" or (mode=="adaptive" and out["rule"]=="verify_layer"))
    exact=out["lost_power"]==0
    for index in range(n_real):
        J=means+sd*rng.standard_normal((nc,len(entries)))
        values=(-1 if carrier=='hole' else 1)*J.ravel()
        site=rng.normal(0,site_meV/1000,n) if site_meV else None
        def solve(values,label):
            if sparse:
                H,V=operators(n,a,b,values,vectors,site)
                q=np.random.SeedSequence([seed,index,193])
                m,info=sparse_L2(H,V,T,energy/1000.,probes,q,tail)
                info.update(network=label,realization=index,trace_se_mu=scale*info['trace_se_A2'])
                out['diagnostics'].append(info)
                return scale*m
            H=np.zeros((n,n))
            H[a,b]=H[b,a]=values
            if site is not None:
                H[np.diag_indices(n)]=site
            return scale*tlt_L2(H,D,T,energy/1000.)
        full.append(solve(values,'full'))
        if compare and not exact:
            values[mask]=0.
            cut.append(solve(values,'layer'))
    if sparse:
        out['trace_se_mu']=float(np.linalg.norm([d['trace_se_mu'] for d in out['diagnostics']
                                   if d['network']=='full'])/n_real)
    x=np.asarray(full)
    out['full']=_stats(x)
    out['selected']='full'
    if compare or (exact and mode=='adaptive'):
        y=x if exact else np.asarray(cut)
        out['layer']=_stats(y)
        a1=out['layer']['principal'][0]
        b1=out['full']['principal'][0]
        err=np.linalg.norm((y-x).mean(axis=0))
        den=np.linalg.norm(x.mean(axis=0))
        out.update(delta_pct=_relative(a1,b1),tensor_pct=float(100*err/den) if den else None,
                   paired_se=None,full_se=None)
        if n_real>1:
            fx=np.linalg.eigvalsh(_jk(x))[:,-1]
            fy=np.linalg.eigvalsh(_jk(y))[:,-1]
            out.update(paired_se=_se(fy-fx),full_se=_se(fx))
        if exact or (not sparse and out['rule']=='verify_layer' and n_real>=4 and den and out['tensor_pct']<=5
                and (abs(a1-b1)+2*out['paired_se'])<=.05*b1):
            out['selected']='layer'
    return out


def run_record(d,carrier,**kw):
    graph=graph_from_record(d,carrier)
    src=d["source"]
    if src['model']=='CIF_EHT':
        if src.get('phase')!='CEDS_chi' and kw.get('mode','compare')!='classify':
            raise ValueError("legacy EHT graph lacks site phase metadata; reload the CIF")
        if kw.get('T') is None:
            kw['T']=300.
        disorder=kw.get('sigma',.3)
    elif src['model']=='CEDS_MD':
        if kw.get("T") not in (None,src['T_K']):
            raise ValueError("temperature mismatch with CEDS_MD")
        kw['T']=src['T_K']
        kw['sigma']={k:d['stats'][str(g)][carrier]['std']/1000 for k,g in enumerate(graph['edge_group'])}
        disorder='MD'
    else:
        raise ValueError("unsupported input model")
    out=calculate(graph,carrier,**kw)
    out.update(name=d['name'],model=src['model'],sha256=d['sha256'],geometry=d['geometry'],
               warnings=d.get('warnings',[]),relative_sigma=disorder)
    return out
