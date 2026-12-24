"""Matched factorial transport on independent, single-species amorphous morphologies."""
import csv
import json
from pathlib import Path
from collections import defaultdict
import numpy as np
from . import filmkmc as km
from .filmcoupling import read_pairs_csv
from .result_archive import digest


def factorial(mu):
    missing=[k for k in 'ABCD' if mu.get(k) is None]
    if any(not np.isfinite(v) or v<=0 for v in mu.values() if v is not None):
        raise ValueError('mobilities must be positive and finite')
    if missing:
        return dict(missing=missing,dominant='incomplete')
    a,b,c,d=np.log10([mu[k] for k in 'ABCD'])
    conf=np.array([b-a,d-c])
    electro=np.array([c-a,d-b])
    x,y=abs(conf).mean(),abs(electro).mean()
    eta=float(x/(x+y)) if x+y>1e-12 else None
    main='mixed'
    if x+y<=1e-12:
        main='flat'
    elif conf.prod()>=0 and electro.prod()>=0:
        if abs(conf[0])>abs(electro[1])+1e-10 and abs(conf[1])>abs(electro[0])+1e-10:
            main='conformation'
        if abs(conf[0])<abs(electro[1])-1e-10 and abs(conf[1])<abs(electro[0])-1e-10:
            main='electrostatic'
    return dict(missing=[],conf_log10=conf.tolist(),electro_log10=electro.tolist(),
                interaction=float(d-b-c+a),eta=eta,dominant=main,
                conf_effect=float(conf.mean()),electro_effect=float(electro.mean()))


def widths(means,sd,count):
    means,sd,count=map(lambda v:np.array(v,float),(means,sd,count))
    if len(means)<2 or not np.isfinite([means,sd,count]).all() or min(count)<2 or min(sd)<0:
        raise ValueError('need >=2 molecules, each sampled >=2 times')
    dyn2=float(np.average(sd**2,weights=count-1))
    static2=float(means.var(ddof=1))
    corrected=static2-dyn2*np.mean(1/count)
    return dict(static_meV=static2**.5,dynamic_meV=dyn2**.5,corrected_meV=max(0.,corrected)**.5,
                unresolved=bool(corrected<=0),molecules=len(means),observations=int(sum(count)))


def descriptors(path):
    from .filmconf import rotatable_dihedrals
    from .gaussian_io import read_xyz
    from .multipole import read_gaussian_moments,analyse
    out={}
    if path.suffix.lower()=='.xyz':
        atoms=read_xyz(path)
        symbols=[a[0] for a in atoms]
        X=np.array([a[1:] for a in atoms])
    else:
        d=read_gaussian_moments(path)
        symbols,X=d['symbols'],np.array(d['X'])
        info=analyse(symbols,X,d['mu'],d['Q'])
        out['dipole_D']=info['dipole_D']
        if 'theta_DA' in info:
            out['quadrupole_norm_DA']=float(np.linalg.norm(info['theta_DA']))
    heavy=X[np.array(symbols)!='H']
    if len(heavy)<2:
        raise ValueError('need heavy atoms')
    s=np.linalg.svd(heavy-heavy.mean(0),compute_uv=False)
    out.update(heavy=len(heavy),torsions=len(rotatable_dihedrals(symbols,X)),
               Rg_A=float(np.linalg.norm(s)/np.sqrt(len(heavy))),thickness_ratio=float(s[-1]/s[0]))
    return out


def _table(rows):
    d={(s['frame'],s['mol']):s for s in rows}
    if len(d)!=len(rows) or not d:
        raise ValueError('duplicate or missing site records')
    return d


def static(x,net):
    e=x.mean(0)
    y=e-e.mean()
    i,j=net['i'],net['j']
    use=(i!=j)&(net['J2']>0)
    out=widths(e*1000,x.std(0,ddof=1)*1000,[len(x)]*len(e))
    out['edge_correlation']=float((y[i[use]]*y[j[use]]).mean()/y.var()) if y.var()>1e-24 and use.any() else None
    bins=np.floor(np.linalg.norm(net['r'],axis=1)/2).astype(int)
    out['spatial']=[]
    for k in sorted(set(bins[use])):
        m=use&(bins==k)
        out['spatial'].append(dict(from_A=int(k*2),count=int(m.sum()),
          C=float((y[i[m]]*y[j[m]]).mean()/y.var()) if y.var()>1e-24 else None))
    return out


def network(row,root):
    files={}
    def source(k):
        p=(root/row[k]).resolve()
        if not p.is_relative_to(root):
            raise ValueError('place inputs below manifest folder')
        files[k]=digest(p)
        return p
    a,c=[_table(km.read_sites(source(k))) for k in ('point','multipole')]
    if files['point']==files['multipole']:
        raise ValueError('identical point and multipole inputs')
    with source('levels').open(encoding='utf-8-sig') as f:
        levels=_table([dict(frame=int(r['frame']),mol=int(r['mol']),res=r['res'],shift=float(r['dE_cation_eV']))
                       for r in csv.DictReader(f)])
    frames=sorted({k[0] for k in a})
    mols=sorted({k[1] for k in a})
    if len(frames)<2 or len(mols)<2 or not a.keys()==c.keys()==levels.keys() or len(a)!=len(frames)*len(mols):
        raise ValueError('unmatched sites or incomplete frame grid')
    res=a[next(iter(a))]['res']
    for k,s in a.items():
        if not (s['res']==c[k]['res']==levels[k]['res']==res and np.isfinite(s['pos']).all()
                and np.allclose(s['pos'],c[k]['pos'],atol=1e-4,rtol=0)):
            raise ValueError('residue or coordinate mismatch')
    def array(d,key):
        return np.array([[d[f,m][key] for m in mols] for f in frames])
    A,C,S=array(a,'cation'),array(c,'cation'),array(levels,'shift')
    if not np.isfinite([A,C,S]).all():
        raise ValueError('nonfinite energies')
    if row['conf_model'] not in ('map','gauss'):
        raise ValueError('conf_model must be map or gauss')
    if row['conf_model']=='gauss' and not np.allclose(S,S[0],atol=1e-5,rtol=0):
        raise ValueError('expected one static shift per molecule')
    pairs=read_pairs_csv(source('pairs'))
    keys=set()
    for p in pairs:
        i,j,*t=p['key']
        key=(p['frame'],min(tuple(p['key']),(j,i,*[-x for x in t])))
        if key in keys or p['res_i']!=res or p['res_j']!=res or not np.isfinite([p[k] for k in ('dx','dy','dz','J_hole')]).all():
            raise ValueError('duplicate/reverse pair, species mismatch or nonfinite coupling')
        keys.add(key)
    if {p['frame'] for p in pairs}!=set(frames):
        raise ValueError('coupling frames do not match')
    net=km.build_network([a[k] for k in sorted(a)],sorted(pairs,key=lambda p:p['frame']),'hole')
    if net['dropped_pairs'] or net['mol']!=mols:
        raise ValueError('unknown endpoints')
    temp,lam,q,outer,hw,scale=[float(row[k]) for k in ('T','lambda_int','lambda_q','lambda_out','hw','J_scale')]
    if not np.isfinite([temp,lam,q,outer,hw,scale]).all() or min(temp,lam,outer,hw,scale)<=0 or not 0<=q<=lam:
        raise ValueError('invalid physical parameters')
    if row['model'] not in ('mlj','marcus'):
        raise ValueError('expected mlj or marcus')
    net['J2']*=scale**2
    mu={}; stats={}
    for k,x in zip('ABCD',(A,A+S,C,C+S)):
        state=dict(net,eps=x.mean(0))
        result=km.zero_field_mobility(state,{res:dict(q=q,cl=lam-q,hw=hw)},outer,temp,row['model'])
        mu[k]=float(result['mu_inplane'])
        if result['components']!=1 or mu[k]<1e-22:
            raise ValueError('disconnected or no resolvable in-plane transport')
        stats[k]=dict(**static(x,net),neff=result['n_eff_sites'],tensor=result['mu_tensor_cm2_Vs'].tolist())
    warnings=[]
    if min(s['neff'] for s in stats.values())<20:
        warnings.append('low_neff')
    if any(s['unresolved'] for s in stats.values()):
        warnings.append('static_unresolved')
    return dict(material=row['material'],replicate=row['replicate'],n=len(mols),frames=len(frames),mu=mu,
                stats=stats,factors=factorial(mu),warnings=warnings,files=files,
                descriptors=descriptors(source('structure')) if row.get('structure') else {},
                protocol=[temp,lam,q,outer,hw,scale,row['model'],row['conf_model'],res],
                backbone=[files['pairs'],files['point']])


def convergence(rows,tol=.1):
    groups=defaultdict(list)
    for r in rows:
        groups[r['material']].append(r)
    results=[]
    for name,items in groups.items():
        if len({tuple(x['protocol']) for x in items})!=1:
            raise ValueError(name+': different physical protocols; split the scan')
        for field in ('replicate',):
            if len({(x['n'],x[field]) for x in items})!=len(items):
                raise ValueError('duplicate morphology ID')
        if any(len({x['backbone'][k] for x in items})!=len(items) for k in (0,1)):
            raise ValueError('duplicate site or pair file; independent morphologies required')
        points=[]
        for n in sorted({r['n'] for r in items}):
            group=[r for r in items if r['n']==n]
            x=np.log([r['mu']['D'] for r in group])
            se=float(x.std(ddof=1)/np.sqrt(len(x))) if len(x)>1 else None
            pt=dict(n=n,count=len(x),geomean=float(np.exp(x.mean())),log_se=se,change_bound=None,
                    min_neff=min(r['stats']['D']['neff'] for r in group))
            if points and se is not None and points[-1]['log_se'] is not None:
                prev=points[-1]
                pt['change_bound']=float(np.expm1(abs(x.mean()-np.log(prev['geomean']))+2*np.hypot(se,prev['log_se'])))
            points.append(pt)
        ok=(len(points)>=3 and all(p['count']>=3 and p['min_neff']>=20 for p in points[-3:])
            and all(p['change_bound']<=tol for p in points[-2:]))
        results.append(dict(material=name,points=points,plateau=ok,tolerance=tol))
    return results
