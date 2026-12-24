"""Versioned literature mobility tables and predeclared material-level evaluation."""
import csv
import json
import math
import re
import sqlite3
import unicodedata
from collections import defaultdict
from contextlib import closing
from pathlib import Path

import numpy as np
from .result_archive import Run,digest
from .reference204 import write

COND='point_id material_id carrier method preparation temperature_K field_V_cm thickness_nm'.split()
OBS=COND+' mobility unit uncertainty doi location extraction'.split()
PRED=COND+' mobility unit low high'.split()
REG='material_id name structure_id scaffold role'.split()
UNITS={'cm2/Vs':1.,'m2/Vs':1e4,'cm^2/Vs':1.,'m^2/Vs':1e4}
COLUMNS=OBS+['qc']


def key(v):
    return unicodedata.normalize('NFKC',v).strip().casefold()


def rows(path,fields):
    with Path(path).open(encoding='utf-8-sig',newline='') as stream:
        reader=csv.DictReader(stream)
        names=reader.fieldnames or []
        if len(names)!=len(fields) or set(names)!=set(fields):
            raise ValueError('expected columns: '+','.join(fields))
        data=[]
        for i,r in enumerate(reader,2):
            if None in r or None in r.values():
                raise ValueError(f'bad CSV width at line {i}')
            data.append({k:r[k].strip() for k in fields})
    if not data:
        raise ValueError('empty input')
    return data


def val(x,zero=False):
    v=float(x)
    if not math.isfinite(v) or v<0 or (v==0 and not zero):
        raise ValueError('invalid measurement or condition: '+str(x))
    return v


def normalize(r,pred=False):
    r=r.copy()
    for k in ('point_id','material_id','preparation','carrier'):
        r[k]=key(r[k])
    if r['material_id'] in ('unknown','?','na','n/a'):
        raise ValueError('missing material identity')
    if not r['point_id'] or not r['material_id'] or r['carrier'] not in ('hole','electron'):
        raise ValueError('point_id, material_id and hole/electron required')
    r['method']=r['method'].upper()
    if r['method'] not in ('TOF','SCLC'):
        raise ValueError('explicit TOF or SCLC protocol required')
    missing=[]
    for k in ('temperature_K','field_V_cm','thickness_nm'):
        if r[k]=='':
            missing.append(k)
        else:
            r[k]=val(r[k],k=='field_V_cm')
    if r['preparation'] in ('','unknown','na','n/a','?','unspecified','未知'):
        missing.append('preparation')
    unit=unicodedata.normalize('NFKC',r['unit']).replace(' ','')
    if unit not in UNITS:
        raise ValueError('unknown mobility unit: '+unit)
    for k in ['mobility']+(['low','high'] if pred else ['uncertainty']):
        if k=='mobility' or r[k]!='':
            r[k]=val(val(r[k],k=='uncertainty')*UNITS[unit],k=='uncertainty')
    r['unit']='cm2/Vs'
    if pred:
        if missing:
            raise ValueError('incomplete prediction conditions: '+str(missing))
        if (r['low']=='')!=(r['high']=='') or (r['low']!='' and not r['low']<=r['mobility']<=r['high']):
            raise ValueError('interval must bracket prediction')
    else:
        r['doi']=re.sub(r'^https?://(dx\.)?doi\.org/','',key(r['doi']))
        if not re.fullmatch(r'10\.\d{4,9}/\S+',r['doi']) or not r['location']:
            raise ValueError('DOI and precise data location required')
        if r['extraction'] not in ('reported','digitized','synthetic'):
            raise ValueError('invalid extraction type')
        if r['doi'].startswith('10.0000/') != (r['extraction']=='synthetic'):
            raise ValueError('10.0000 is reserved for demonstrations')
        if r['extraction']=='digitized' and r['uncertainty'] in ('',0):
            missing.append('digitization_uncertainty')
        r['qc']='missing '+','.join(missing) if missing else 'ready'
    return r


def unique(data,field):
    out={}
    for r in data:
        if not r[field] or r[field] in out:
            raise ValueError('empty or duplicate '+field+': '+r[field])
        out[r[field]]=r
    return out


def read_db(path):
    with closing(sqlite3.connect(Path(path).resolve().as_uri()+'?mode=ro',uri=True)) as db:
        db.execute('PRAGMA trusted_schema=OFF')
        if db.execute('PRAGMA user_version').fetchone()[0]!=207:
            raise ValueError('expected Mobilis mobility database 207')
        db.row_factory=sqlite3.Row
        recs=[normalize({k:str(r[k]) for k in OBS}) for r in db.execute('SELECT * FROM measurements ORDER BY point_id')]
    check_obs(recs)
    return recs


def check_obs(data):
    unique(data,'point_id')
    seen=set()
    for r in data:
        sig=tuple(r[k] for k in ['doi','location']+COND[1:])
        if sig in seen:
            raise ValueError('duplicate source and conditions: '+r['point_id'])
        seen.add(sig)
    if len({r['extraction']=='synthetic' for r in data})!=1:
        raise ValueError('empty database or mixed demonstration and literature data')


def finish(run,inputs,s,partial=False):
    run.meta['inputs']=[dict(file=Path(p).name,sha256=digest(Path(p))) for p in inputs]
    txt=json.dumps(s,ensure_ascii=False,indent=2,allow_nan=False)
    (run.path/'summary.json').write_text(txt,encoding='utf8')
    print(txt)
    print(run.finish('partial' if partial else 'complete'))
    return run.path


def database(a):
    old=read_db(a.base) if a.base else []
    data=old+[normalize(r) for r in rows(a.measurements,OBS)]
    check_obs(data)
    run=Run('exp_db')
    with closing(sqlite3.connect(run.path/'mobility.sqlite')) as db:
        db.execute('PRAGMA user_version=207')
        numeric={'temperature_K','field_V_cm','thickness_nm','mobility','uncertainty'}
        cols=[k+(' REAL' if k in numeric else ' TEXT') for k in COLUMNS]
        db.execute('CREATE TABLE measurements ('+','.join(cols)+', PRIMARY KEY(point_id))')
        db.executemany('INSERT INTO measurements VALUES ('+','.join('?' for k in COLUMNS)+')',
                       [tuple(r[k] for k in COLUMNS) for r in data])
        db.commit()
    write(run.path/'normalized.csv',data)
    write(run.path/'sources.csv',[dict(doi=k,points=sum(r['doi']==k for r in data)) for k in sorted({r['doi'] for r in data})])
    template=[{k:(r[k] if k in COND or k=='unit' else '') for k in PRED}
              for r in data if r['qc']=='ready']
    write(run.path/'prediction_template.csv',template)
    ready=len(template)
    return finish(run,[a.measurements]+([a.base] if a.base else []),
                  dict(points=len(data),ready=ready,excluded=len(data)-ready,synthetic=data[0]['extraction']=='synthetic'),ready<len(data))


def plan(reg,pred):
    reg=[{k:key(v) for k,v in r.items()} for r in reg]
    lookup=unique(reg,'material_id')
    if any(v in ('','?','unknown','na','n/a','tbd','待核实') for r in reg for v in r.values()):
        raise ValueError('complete material identities required')
    for k in ('name','structure_id'):
        unique(reg,k)
    if any(not r['scaffold'] or r['scaffold'] in ('unknown','na','?','n/a') for r in reg):
        raise ValueError('scaffold identity required')
    if {r['role'] for r in reg}!={'development','holdout'}:
        raise ValueError('declare both development and holdout')
    groups=[{r['scaffold'] for r in reg if r['role']==role} for role in ('development','holdout')]
    if groups[0]&groups[1]:
        raise ValueError('scaffold leakage')
    pred=[normalize(r,True) for r in pred]
    unique(pred,'point_id')
    if {r['material_id'] for r in pred}!={k for k,r in lookup.items() if r['role']=='holdout'}:
        raise ValueError('predictions must cover exactly the holdout materials')
    return reg,pred


def freeze(a):
    reg,pred=plan(rows(a.registry,REG),rows(a.predictions,PRED))
    if not a.model_id.strip():
        raise ValueError('model ID required')
    tolerance=[val(v,True) for v in (a.temp_tol,a.field_tol,a.thickness_tol)]
    run=Run('exp_freeze')
    info=dict(format=207,model=a.model_id,registry=reg,predictions=pred,tolerance=tolerance,
              model_sha256=digest(Path(a.model_file)) if a.model_file else None)
    file=run.path/'frozen.json'
    file.write_text(json.dumps(info,ensure_ascii=False,indent=2,allow_nan=False),encoding='utf8')
    return finish(run,[a.registry,a.predictions]+([a.model_file] if a.model_file else []),
        dict(model=a.model_id,holdout_materials=len({r['material_id'] for r in pred}),planned=len(pred),sha256=digest(file)))


def evaluate(pred,obs,tols):
    refs=unique(obs,'point_id')
    matched=[];excluded=[]
    for r in pred:
        m=refs.get(r['point_id'])
        reasons=[]
        if not m:
            reasons=['missing observation']
        else:
            if m['qc']!='ready':
                reasons.append(m['qc'])
            for k in COND[1:5]:
                if r[k]!=m[k]:
                    reasons.append(k)
            for k,tol in zip(COND[5:],tols):
                if m[k]!='' and (abs(m[k]-r[k])>tol or
                                 (k=='field_V_cm' and (m[k]==0)!=(r[k]==0))):
                    reasons.append(k)
        if reasons:
            excluded.append(dict(point_id=r['point_id'],material_id=r['material_id'],reason=' | '.join(reasons)))
            continue
        y=m['mobility'];p=r['mobility']
        matched.append(dict(**{k:m[k] for k in COND},doi=m['doi'],location=m['location'],
            extraction=m['extraction'],experimental=y,uncertainty=m['uncertainty'],predicted=p,
            low=r['low'],high=r['high'],covered='' if r['low']=='' else int(r['low']<=y<=r['high']),
            log_error=math.log10(p)-math.log10(y)))
    return matched,excluded


def metrics(data,draws,seed):
    groups=defaultdict(list)
    for r in data:
        groups[r['material_id']].append(r['log_error'])
    by=[]
    for k,values in sorted(groups.items()):
        x=np.array(values)
        by.append(dict(material_id=k,n=len(x),mae_dex=float(abs(x).mean()),mse_dex2=float((x*x).mean()),bias_dex=float(x.mean())))
    ci=None
    if not by:
        return {},by
    ma=np.array([r['mae_dex'] for r in by])
    if len(ma)>=3:
        rng=np.random.default_rng(seed)
        boot=[rng.choice(ma,size=len(ma),replace=True).mean() for _ in range(draws)]
        ci=np.quantile(boot,[.025,.975]).tolist()
    cover=[r['covered'] for r in data if r['covered']!='']
    return dict(materials=len(by),macro_MAE_dex=float(ma.mean()),
        macro_RMSE_dex=float(np.sqrt(np.mean([r['mse_dex2'] for r in by]))),
        macro_bias_dex=float(np.mean([r['bias_dex'] for r in by])),
        bootstrap95_MAE=ci,interval_points=len(cover),point_coverage=float(np.mean(cover)) if cover else None),by


def validate(a):
    f=Path(a.frozen)
    manifest=json.loads((f.parent/'manifest.json').read_text(encoding='utf8'))
    if (f.name!='frozen.json' or manifest['kind']!='exp_freeze' or manifest['status']!='complete'
            or digest(f)!=manifest['sha256'][f.name]):
        raise ValueError('invalid or altered freeze archive')
    info=json.loads(f.read_text(encoding='utf8'))
    if info['format']!=207 or len(info['tolerance'])!=3 or not 100<=a.draws<=50000 or a.seed<0:
        raise ValueError('check archive format, draws and seed')
    reg,pred=plan(info['registry'],info['predictions'])
    obs=read_db(a.database)
    matched,bad=evaluate(pred,obs,info['tolerance'])
    used={r['point_id'] for r in pred}
    unused=[r for r in obs if r['point_id'] not in used]
    stats,by=metrics(matched,a.draws,a.seed)
    demo=obs[0]['extraction']=='synthetic'
    run=Run('exp_validate')
    for name,table in [('matched',matched),('excluded',bad),('unused',unused),('by_material',by)]:
        write(run.path/(name+'.csv'),table)
    strata=[]
    for method,carrier in sorted({(r['method'],r['carrier']) for r in matched}):
        group=[r for r in matched if r['method']==method and r['carrier']==carrier]
        st,_=metrics(group,a.draws,a.seed)
        strata.append(dict(method=method,carrier=carrier,points=len(group),**st))
    write(run.path/'by_protocol.csv',strata)
    if matched:
        plot(run.path,matched,demo,bool(bad))
    return finish(run,[f,a.database],dict(model=info['model'],synthetic=demo,planned=len(pred),
        declared_materials=sum(r['role']=='holdout' for r in reg),tolerance=info['tolerance'],matched=len(matched),
        excluded=len(bad),unused=len(unused),draws=a.draws,seed=a.seed,
        scope='matched subset only' if bad else 'all declared points',**stats),bool(bad))


def plot(path,data,demo,partial):
    from matplotlib.figure import Figure
    from matplotlib.backends.backend_agg import FigureCanvasAgg
    fig=Figure(figsize=(9,4.6),constrained_layout=True)
    FigureCanvasAgg(fig)
    a,b=fig.subplots(1,2)
    fig.suptitle(('SYNTHETIC DEMO   |   ' if demo else '')+'Mobility validation'+('   |   PARTIAL' if partial else ''))
    extent=[]
    for r in data:
        x,y=r['experimental'],r['predicted']
        col='#087e75' if r['method']=='TOF' else '#b45025'
        extent.extend([x,y])
        if r['uncertainty']!='' and x>r['uncertainty']:
            a.hlines(y,x-r['uncertainty'],x+r['uncertainty'],color=col)
        if r['low']!='':
            a.vlines(x,r['low'],r['high'],color=col)
        a.scatter(x,y,color=col)
        b.scatter(r['temperature_K'],r['log_error'],color=col)
    a.plot([min(extent)*.8,max(extent)*1.2],[min(extent)*.8,max(extent)*1.2],'--',color='#415568')
    a.set(xscale='log',yscale='log',xlabel='Measured (cm²/V s)',ylabel='Predicted (cm²/V s)')
    b.axhline(0,color='#415568',ls='--')
    b.set(xlabel='Temperature (K)',ylabel='log10(predicted / measured)')
    for name,col in [('TOF','#087e75'),('SCLC','#b45025')]:
        b.scatter([],[],color=col,label=name)
    b.legend(frameon=False)
    for ax in (a,b):
        ax.grid(alpha=.15)
    fig.savefig(path/'validation.png',dpi=180)
    fig.savefig(path/'validation.pdf')


def register(sub):
    p=sub.add_parser('exp-db',help='Import long-form TOF/SCLC observations into a new SQLite snapshot')
    p.add_argument('measurements',help='experimental points CSV')
    p.add_argument('--base',help='previous SQLite database file')
    p.set_defaults(func=database)
    p=sub.add_parser('exp-freeze',help='Freeze a scaffold-separated mobility prediction plan before evaluation')
    p.add_argument('registry',help='material registry CSV')
    p.add_argument('predictions',help='predicted mobility CSV')
    p.add_argument('--model-id',required=True,help='model version')
    p.add_argument('--model-file',help='optional model file')
    p.add_argument('--temp-tol',type=float,default=0.,help='absolute temperature tolerance in K')
    p.add_argument('--field-tol',type=float,default=0.,help='absolute field tolerance in V/cm')
    p.add_argument('--thickness-tol',type=float,default=0.,help='absolute thickness tolerance in nm')
    p.set_defaults(func=freeze)
    p=sub.add_parser('exp-validate',help='Compare frozen predictions with matched experimental observations')
    p.add_argument('frozen',help='frozen.json in original archive')
    p.add_argument('database',help='experimental SQLite database file')
    p.add_argument('--draws',type=int,default=2000,help='material bootstrap draws from 100 to 50000')
    p.add_argument('--seed',type=int,default=42,help='bootstrap seed')
    p.set_defaults(func=validate)
