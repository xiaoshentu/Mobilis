"""CLI and batch output for paired, fully periodic transport."""
import csv
import json
from pathlib import Path
from . import __version__
from .audit_batch import _inputs, _safe
from .periodic_tlt import run_record


def run(source,carrier="both",cutoff=4.,progress=None,**kw):
    rows, errors, records = [], [], []
    for label,load in _inputs(Path(source),cutoff):
        if progress:
            progress(label)
        try:
            d=load()
            if not isinstance(d['name'],str) or not isinstance(d.get('warnings',[]),list):
                raise ValueError("invalid network metadata")
            if not all(isinstance(w,str) for w in d.get('warnings',[])):
                raise ValueError("invalid warning")
            json.dumps(d,allow_nan=False)
        except Exception as exc:
            errors.append([label,"input",str(exc)])
            continue
        records.append(d)
        for c in (('hole','electron') if carrier=='both' else (carrier,)):
            try:
                row=run_record(d,c,**kw)
                row.update(record=len(records),input=label)
                json.dumps(row,allow_nan=False)
                rows.append(row)
            except Exception as exc:
                errors.append([label,c,str(exc)])
    if not records and not errors:
        raise ValueError("no matching networks")
    return dict(version=__version__,rows=rows,errors=errors,networks=records)


def export(report,folder):
    from .periodic_report import render
    folder=Path(folder)
    folder.mkdir(parents=True,exist_ok=True)
    names=['transport.json','transport.csv','transport.html','inputs.json','errors.csv']
    if any((folder/f).exists() for f in names):
        raise ValueError("choose a new output directory")
    html=render(report)
    for name,data in [('inputs.json',report['networks']),('transport.json',{k:v for k,v in report.items() if k!='networks'})]:
        (folder/name).write_text(json.dumps(data,ensure_ascii=False,allow_nan=False,indent=1),encoding='utf-8')
    fields=('record name carrier model mode engine probes tail trace_se_mu T_K energy_meV relative_sigma site_meV n_real seed sizes n_sites '
            'rank rank35 rank50 rank70 plane retained total lost_power rule selected '
            'full1 full2 full3 layer1 layer2 layer3 delta_pct tensor_pct paired_se full_se flags warnings sha256').split()
    with (folder/'transport.csv').open('w',newline='',encoding='utf-8-sig') as f:
        w=csv.writer(f)
        w.writerow(fields)
        for r in report['rows']:
            line=dict(r,flags='|'.join(r['flags']),warnings=' | '.join(r['warnings']),
                      sizes='x'.join(map(str,r.get('sizes',[]))))
            for k,v in r['strong_ranks'].items():
                line['rank'+k]=max(v)
            for k in ('full','layer'):
                for j,x in enumerate(r.get(k,{}).get('principal',[]),1):
                    line[k+str(j)]=x
            w.writerow([_safe(line.get(k)) for k in fields])
    with (folder/'errors.csv').open('w',newline='',encoding='utf-8-sig') as f:
        w=csv.writer(f)
        w.writerow(['source','stage','message'])
        for e in report['errors']:
            w.writerow(list(map(_safe,e)))
    (folder/'transport.html').write_text(html,encoding='utf-8')
    from .result_archive import archive
    archive('periodic',folder,names,report['errors'])
    return folder/'transport.html'


def command(a):
    data=run(a.source,a.carrier,a.cutoff,print,mode=a.mode,engine=a.engine,probes=a.probes,tail=a.tail,size=a.size,T=a.temp,
             sigma=a.sigma,site_meV=a.site_mev,n_real=a.realizations,seed=a.seed,energy=a.htau)
    path=export(data,a.out)
    print(f"{len(data['rows'])} results, {len(data['errors'])} errors. {path}")
    if data['errors']:
        raise ValueError("incomplete batch, check errors.csv")


def register(sub):
    p=sub.add_parser('periodic-tlt',help='Periodic network dimension and matched 3D vs layer TLT')
    p.add_argument('source',help='CIF, folder, history CSV manifest or signed inputs.json')
    p.add_argument('--out',required=True,help='new report directory')
    p.add_argument('--mode',choices=['compare','adaptive','full','classify'],default='compare',help='transport analysis mode')
    p.add_argument('--carrier',choices=['both','hole','electron'],default='both',help='carrier type')
    p.add_argument('--size',type=int,help='cells per axis, min 3, default near 512 total sites')
    p.add_argument('--temp',type=float,help='K, default 300 for CIF, fixed at source T for CEDS_MD')
    p.add_argument('--cutoff',type=float,default=4.,help='CIF atom cutoff in angstrom')
    p.add_argument('--htau',type=float,default=5.,help='inelastic energy in meV')
    p.add_argument('--sigma',type=float,default=.3,help='relative EHT bond disorder, MD uses exported widths')
    p.add_argument('--site-mev',type=float,default=0.,help='standard deviation of site energies in meV')
    p.add_argument('--realizations',type=int,default=8,help='disorder samples per seed')
    p.add_argument('--seed',type=int,default=1,help='random seed')
    from .sparse_tlt import options
    options(p)
    p.set_defaults(func=command)
