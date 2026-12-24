"""Read-only input discovery, isolated per-file failures and batch report export."""
import csv
import json
import math
from pathlib import Path
from . import __version__
from .audit_inputs import CARRIERS, from_cif
from .network_audit import audit_record, replay


def _relative(root, value):
    file = (root/value).resolve()
    if root not in file.parents or not file.is_file():
        raise ValueError("manifest entry must be a file below its directory")
    return file


def _inputs(path, cutoff):
    if path.is_dir():
        files = sorted((p for p in path.rglob('*') if p.is_file() and p.suffix.lower()=='.cif'),
                       key=lambda p: str(p.relative_to(path)))
        for p in files:
            yield p.relative_to(path).as_posix(), lambda p=p: from_cif(p,cutoff)
    elif path.suffix.lower()=='.cif':
        yield path.name, lambda: from_cif(path,cutoff)
    elif path.suffix.lower()=='.csv':
        with path.open(encoding='utf-8-sig',newline='') as f:
            reader=csv.DictReader(f)
            if not {'cif','md_csv','T_K'}<=set(reader.fieldnames or []):
                raise ValueError("manifest requires cif,md_csv,T_K")
            root=path.parent.resolve()
            for i,row in enumerate(reader,2):
                def load(row=row):
                    p=_relative(root,row['cif'])
                    if row['md_csv']:
                        return from_cif(p,cutoff,_relative(root,row['md_csv']),float(row['T_K']))
                    if row['T_K']:
                        raise ValueError("T_K without MD data")
                    return from_cif(p,cutoff)
                yield f"{i} {row['cif']}",load
    elif path.suffix.lower()=='.json':
        raw=json.loads(path.read_text(encoding='utf-8-sig'))
        for i,r in enumerate(raw if isinstance(raw,list) else [raw]):
            yield f"{path.name} #{i+1}",lambda r=r:r
    else:
        raise ValueError("expected a CIF directory, CIF, CSV manifest or network JSON")


def batch(source,cutoff=4.,trials=5,loss_limit=.05,recalculate=False,energy=5.,realizations=16,seed=1,progress=None):
    if not (1<=trials<=1000 and 0<=loss_limit<=1 and math.isfinite(cutoff) and cutoff>0 and
            math.isfinite(energy) and energy>0 and realizations>=1 and seed>=0):
        raise ValueError("invalid cutoff, loss threshold, trials or replay parameters")
    results,errors,networks=[],[],[]
    seen={}
    for label,load in _inputs(Path(source),cutoff):
        if progress:
            progress(label)
        try:
            d=load()
            if not isinstance(d['name'],str) or not d['name'].strip():
                raise ValueError("check name")
            if d['source']['model'] not in ('CIF_EHT','CEDS_MD'):
                raise ValueError('unknown network model')
            json.dumps(d,allow_nan=False)
            if (not isinstance(d.get("geometry"),str) or not isinstance(d.get("sha256"),str)
                    or not isinstance(d.get("warnings",[]),list)
                    or not all(isinstance(x,str) for x in d.get("warnings",[]))):
                raise ValueError("invalid source metadata")
            pair=[]
            for carrier in CARRIERS:
                row=audit_record(d,carrier,trials,loss_limit)
                row.update(input=label,network_id=len(networks)+1,duplicate_of=seen.get(d['geometry']))
                if recalculate and d['source']['model']=='CEDS_MD':
                    row['replay']=replay(d,carrier,energy,realizations,seed)
                    if any(abs(a-b)>max(.002,.01*abs(b)) for a,b in zip(
                            row['replay']['recomputed'],row['replay']['archived'])):
                        row['flags'].append("replay_difference")
                pair.append(row)
            seen.setdefault(d['geometry'],len(networks)+1)
            networks.append(d)
            results.extend(pair)
        except Exception as exc:
            errors.append(dict(input=label,error=f"{type(exc).__name__}: {exc}"))
    if not results and not errors:
        raise ValueError("no input networks found")
    if recalculate and results and not any("replay" in r for r in results):
        errors.append(dict(input="replay",error="no matched CEDS_MD records to replay"))
    return dict(version=__version__,trials=trials,loss_limit=loss_limit,networks=networks,
                rows=results,errors=errors,unique_geometry=len(seen))


def _safe(value):
    if isinstance(value,str) and value.lstrip().startswith(('=','+','-','@')):
        return "'"+value
    return value


def save(report,folder):
    from .audit_html import render
    folder=Path(folder)
    folder.mkdir(parents=True,exist_ok=True)
    fields=('network_id input name carrier model duplicate_of geometry sha256 sites bonds old_plane new_plane '
            'old_count new_count added removed old_loss new_loss rank rank50 old_rank new_rank '
            'legacy_changes image_tests rank_permutations flags notes T_K archived1 new1 archived2 new2 delta1_pct').split()
    names=['audit.json','networks.json','audit.csv','audit.html','errors.csv']
    if any((folder/n).exists() for n in names):
        raise ValueError("choose a new output directory to preserve existing audit files")
    from ._report_text import page
    html=page(render(report))
    for name,data in [('networks.json',report['networks']),('audit.json',{k:v for k,v in report.items() if k!='networks'})]:
        (folder/name).write_text(json.dumps(data,ensure_ascii=False,allow_nan=False,indent=1),encoding='utf-8')
    with (folder/'audit.csv').open('w',encoding='utf-8-sig',newline='') as f:
        w=csv.writer(f)
        w.writerow(fields)
        for row in report['rows']:
            d=dict(row,flags='|'.join(row['flags']),notes=' | '.join(row['notes']))
            if 'replay' in row:
                h=row['replay']
                d.update(T_K=h['T_K'],archived1=h['archived'][0],new1=h['recomputed'][0],
                         archived2=h['archived'][1],new2=h['recomputed'][1],delta1_pct=h['delta_pct'][0])
            w.writerow([_safe(d.get(k)) for k in fields])
    with (folder/'errors.csv').open('w',encoding='utf-8-sig',newline='') as f:
        w=csv.writer(f)
        w.writerow(['input','error'])
        for e in report['errors']:
            w.writerow([_safe(e['input']),_safe(e['error'])])
    (folder/'audit.html').write_text(html,encoding='utf-8')
    from .result_archive import archive
    archive('audit',folder,names,report['errors'])
    return folder/'audit.html'


def command(a):
    result=batch(a.source,a.cutoff,a.trials,a.loss_limit,a.replay,a.htau,a.realizations,a.seed,print)
    path=save(result,a.out)
    print(f"{len(result['networks'])} inputs, {len(result['rows'])} carrier rows, {len(result['errors'])} errors. {path}")
    if result['errors']:
        raise ValueError("partial audit: see errors.csv")


def register(sub):
    p=sub.add_parser('network-audit',help='Periodic layer audit of CIF files, CEDS history or exported graphs')
    p.add_argument('source',help='CIF file or directory, manifest CSV or networks.json')
    p.add_argument('--out',required=True,help='new output directory')
    p.add_argument('--cutoff',type=float,default=4.,help='CIF minimum-atom distance cutoff in angstrom')
    p.add_argument('--trials',type=int,default=5,help='periodic image tests per carrier')
    p.add_argument('--loss-limit',type=float,default=.05,help='review threshold for excluded fraction of J squared')
    p.add_argument('--replay',action='store_true',help='recalculate TLT for CEDS_MD records only')
    p.add_argument('--htau',type=float,default=5.,help='hbar/tau in meV for replay')
    p.add_argument('--realizations',type=int,default=16,help='disorder samples per seed')
    p.add_argument('--seed',type=int,default=1,help='random seed')
    p.set_defaults(func=command)
