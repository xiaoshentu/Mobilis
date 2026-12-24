"""Film reliability diagnostics. All mobility statistics use natural logs."""
import csv
import hashlib
import json
import math
from pathlib import Path

import numpy as np

from .mobility import KB_EV


def digest(path):
    h = hashlib.sha256()
    with open(path, 'rb') as stream:
        for part in iter(lambda: stream.read(1048576), b''):
            h.update(part)
    return h.hexdigest()


def number(x, zero=False):
    v = float(x)
    if not math.isfinite(v) or v < 0 or (not zero and v == 0):
        raise ValueError('Expected a finite ' + ('nonnegative' if zero else 'positive') + ' number')
    return v


def load(path):
    return json.loads(Path(path).read_text(encoding='utf-8-sig'))


def save(out, obj):
    path = Path(out)
    data = json.dumps(obj, indent=2, ensure_ascii=False, allow_nan=False)
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(data, encoding='utf-8')
    print(data if len(data) < 1800 else json.dumps(obj.get('summary', {}), ensure_ascii=False))
    print('Written:', path)


def audit(a, lj, car, lam, outer):
    source = 'manual' if a.lam_out is not None else (
        'lambda_json' if (lj or {}).get('kmc', {}).get(car, {}).get('lam_out') is not None else 'default')
    issues = []
    result = dict(lambda_int=lam, internal_source='manual' if a.lam else 'lambda_json',
                  lambda_out_eV=number(outer, True), outer_source=source,
                  flags=issues, temperature_K=number(a.temperature),
                  sites_sha256=digest(a.sites), pairs_sha256=digest(a.pairs))
    if lj is not None:
        if a.lambda_json:
            result['lambda_sha256'] = digest(a.lambda_json)
        else:
            result['outer_source'] = 'auto_contact'
        if source == 'manual':
            issues.append('manual_overrides_file')
        if source == 'lambda_json':
            p = lj.get('provenance', {})
            result['outer_metadata'] = p
            result['outer_diagnostics'] = {k:v for k,v in lj.get('outer',{}).get(car,{}).items() if k!='pairs'}
            if not p:
                issues.append('unverified_origin')
            for key in ('sites_sha256', 'pairs_sha256'):
                if p.get(key) and p[key] != result[key]:
                    issues.append('different_' + key.split('_')[0])
            if lj.get('temperature') != a.temperature and not lj.get('automatic'):
                issues.append('temperature_unverified_or_different')
            info = lj.get('outer', {}).get(car, {})
            if info.get('median_eV') != outer:
                issues.append('outer_value_unverified')
            issues.extend(info.get('flags', []))
    if source == 'lambda_json' and a.lambda_json and lj.get('provenance',{}).get('method')=='contact_gap_ddof1':
        if 'check_outer_scale' in issues:
            raise ValueError('Invalid outer energy scale. Verify energies before transport.')
    if source != 'lambda_json':
        issues.append(source + '_outer')
    if outer > 1:
        issues.append('large_outer')
    print(car, 'lambda_out / eV:', outer, source, ', '.join(issues))
    return result


def interval(logs):
    """Student t interval for the geometric mean of independent log-normal samples."""
    from scipy.stats import t
    if len(logs) < 2:
        return None
    delta = t.ppf(.975, len(logs)-1) * np.std(logs, ddof=1) / math.sqrt(len(logs))
    return [math.exp(float(np.mean(logs)) + x) for x in (-delta, delta)]


def assess(d, sigma_delta=0, wide=True):
    """wide: a numerical error range spanning more than a decade gives grade C (not used for the films of an
    ensemble, whose own spread replaces it)."""
    temp = number(d['T'])
    sizes = d['sizes']
    if not sizes or any(b['n'] <= a['n'] for a, b in zip(sizes, sizes[1:])):
        raise ValueError('Need strictly increasing network sizes')
    last = sizes[-1]
    values = [number(v) for v in last.get('mu_all', [])]
    center = number(last['mu'])
    if values and not math.isclose(math.log(center), float(np.mean(np.log(values))), abs_tol=1e-6):
        raise ValueError('mu disagrees with mu_all')
    width = max(number(x['sigma'], True) for x in d['species'].values())
    ratio = width / (KB_EV * temp)
    flags = list(d.get('audit', {}).get('flags', ['missing_audit']))
    if ratio >= 5:
        flags.append('high_disorder')
    if len(values) < 3:
        flags.append('few_networks')
    prev = number(sizes[-2]['mu']) if len(sizes) > 1 else None
    stable = bool(prev and abs(center/prev-1) < .10 and d.get('converged'))
    if not stable:
        flags.append('size_unresolved')
    ci = interval(np.log(values))
    if ci and ci[1]/center > 2:
        flags.append('wide_network_interval')
    res = dict(mu=center, networks=len(values), network_ci95=ci, sigma_kT=ratio,
               size_range=[min(prev, center), max(prev, center)] if prev else None,
               mu_inf=d.get('mu_inf'), stable=stable, flags=flags)
    if sigma_delta:
        if len(d['species']) != 1:
            raise ValueError('GDM sensitivity requires one species')
        delta = number(sigma_delta)/1000
        res['gdm_scenario'] = [center*math.exp((width**2-s**2)*(2/(3*KB_EV*temp))**2)
                               for s in (width+delta, max(0, width-delta))]
    from . import errorrange as ER
    res['error_range'] = d.get('error_range') or ER.network(d)
    too_wide = wide and any(k == 'wide' for k, _ in res['error_range']['reasons'])
    if too_wide:
        flags.append('wide_error_range')
    res['grade'] = 'C' if ratio >= 5 or not stable or len(values)<2 or too_wide else 'B'
    return res


def uq(a):
    d = load(a.network)['carriers'][a.carrier]
    result = assess(d, a.sigma_delta)
    result['audit'] = d.get('audit')
    result['network_sha256'] = digest(a.network)
    result['sigma_delta_meV'] = a.sigma_delta
    result['carrier'] = a.carrier
    print('Zero field:', result['grade'], result['mu'], result['flags'])
    from . import errorrange as ER
    ER.show(result['error_range'], a.carrier)
    save(a.out + '_uq.json', result)


def field_points(d):
    """Never pool low-density, density-dependent and transient mobility."""
    points = {}
    for source, key, records in [
        ('single', 'mu', d.get('mu_F', [])),
        ('density', 'mu', d.get('conditions', [])),
        ('tof_tangent', 'mu_tangent', d.get('tof', {}).get('rows', []))]:
        for rec in records:
            f = number(rec['F'], True)
            if f == 0:
                continue
            pair = (source, f)
            if pair in points:
                raise ValueError('Duplicate field')
            points[pair] = number(rec[key])
    return points


def ensemble(a):
    plan = load(a.plan)
    dirs, seeds = plan['dirs'], plan['seeds']
    if not dirs or len(set(dirs)) != len(dirs) or len(set(seeds)) != len(dirs) or len(seeds)!=len(dirs):
        raise ValueError('Need unique morphology directories and one distinct MD seed per directory')
    if not 0 < number(a.tolerance) < 1:
        raise ValueError('Tolerance must be between 0 and 1')
    seen, rows, logs, history = set(), [], [], []
    signature = None
    fields = {}
    for folder, seed in zip(dirs, seeds):
        base = (Path(a.plan).resolve().parent / folder).resolve()
        path = (base / a.filename).resolve()
        if base not in path.parents:
            raise ValueError('Network must be inside the morphology folder')
        d = load(path)['carriers'][a.carrier]
        p = d.get('audit', {})
        identity = p.get('sites_sha256')
        if not identity or identity in seen:
            raise ValueError('Duplicate sites or missing input fingerprints. Recompute film-network with 2.21.3')
        seen.add(identity)
        sig = [d['T'], d['model'], d['couplings'], d['correlated'], sorted(d['species']),
               [(x['n'], x['sites']) for x in d['sizes']], p['lambda_int'], p['protocol'],
               p['outer_source'], p.get('outer_metadata', {}).get('method')]
        if p['outer_source'] not in ('lambda_json','auto_contact'):
            sig.append(p['lambda_out_eV'])
        exp = {k:v for k,v in d.get('experiment',{}).items() if k!='site_density_cm3'}
        current = field_points(d)
        sig.extend([exp, sorted(current), {k:v['n'] for k,v in d['species'].items()}])
        for key, value in current.items():
            fields.setdefault(key, []).append(math.log(value))
        if signature is not None and signature != sig:
            raise ValueError('Incompatible transport protocols: ' + folder)
        signature = sig
        r = assess(d, wide=False)
        rows.append(dict(r, seed=seed, folder=folder, audit=p, network_sha256=digest(path)))
        logs.append(math.log(r['mu']))
        mu = math.exp(float(np.mean(logs)))
        ci = interval(logs)
        shift = abs(mu/history[-1]['mu']-1) if history else None
        history.append(dict(count=len(rows), mu=mu, ci95=ci, shift=shift))
    ok = len(rows)>=3 and ci[1]/mu-1 <= a.tolerance and max(x['shift'] for x in history[-2:]) <= a.tolerance
    reasons = sorted(set(f for r in rows for f in r['flags']))
    if len(set(r['audit']['network_seed'] for r in rows)) != len(rows):
        reasons.append('shared_network_seed')
    if not ok:
        reasons.append('morphology_unresolved')
    grade = 'C' if any(r['grade']=='C' for r in rows) else ('B' if reasons else 'A')
    summary = dict(mu=mu, ci95=ci, count=len(rows), grade=grade, flags=reasons, carrier=a.carrier,
                   morphology_stable=bool(ok), tolerance=a.tolerance,
                   log_sd=float(np.std(logs, ddof=1)) if len(rows)>1 else None)
    by_field = [dict(observable=k, field_V_cm=f, mu=math.exp(float(np.mean(v))), ci95=interval(v))
                for (k,f),v in sorted(fields.items())]
    from . import errorrange as ER
    summary['error_range'] = ER.ensemble(mu, ci, len(rows), grade == 'C')
    summary['error_range']['sigma_kT'] = max(r['sigma_kT'] for r in rows)
    save(a.out+'_ensemble.json', dict(summary=summary, history=history, runs=rows,
                                      experiment=exp, temperature_K=d['T'], by_field=by_field))
    ER.show(summary['error_range'], a.carrier)
    with open(a.out+'_convergence.csv','w',encoding='utf-8-sig',newline='') as stream:
        writer = csv.writer(stream)
        writer.writerow(['MD_seed','folder','mobility','running_geomean','low95','high95','relative_shift'])
        for row, h in zip(rows, history):
            writer.writerow([row['seed'],row['folder'],row['mu'],h['mu'],*(h['ci95'] or [None,None]),h['shift']])


def outer_result(sites_path, pairs_path, carrier, temperature, minimum, geometry):
    """Neutral-ensemble gap estimator on observed contacts only. Collapse image duplicates."""
    from .filmkmc import read_sites
    from .filmcoupling import read_pairs_csv
    temp = number(temperature)
    if minimum < 3:
        raise ValueError('At least three frames required')
    state = {'hole':'cation','electron':'anion'}[carrier]
    energies, names, frames = {}, {}, set()
    for s in read_sites(sites_path):
        i, f = s['mol'], s['frame']
        if (f,i) in energies or names.setdefault(i,s['res']) != s['res']:
            raise ValueError('Duplicate frame/site or changing molecular identity')
        if state not in s or not math.isfinite(s[state]):
            raise ValueError('Missing or non-finite site energy: '+state)
        energies[f,i] = s[state]
        frames.add(f)
    if len(set(names.values())) != 1:
        raise ValueError('A common outer lambda requires a neat film')
    contacts = {}
    observed = set()
    for p in read_pairs_csv(pairs_path):
        f, i, j = p['frame'], p['i'], p['j']
        if (f,i) not in energies or (f,j) not in energies or (
                names[i]!=p['res_i'] or names[j]!=p['res_j']):
            raise ValueError('Frame, molecule or species mismatch in pairs')
        if i == j:
            continue
        observed.add(f)
        i,j = sorted((i,j))
        contacts.setdefault((i,j), {})[f] = energies[f,j]-energies[f,i]
    if observed != frames:
        raise ValueError('Sites and contacts must cover identical frames')
    data = []
    for (i,j), gaps in sorted(contacts.items()):
        if len(gaps) >= minimum:
            v = number(np.var(list(gaps.values()),ddof=1)/(2*KB_EV*temp), True)
            data.append(dict(i=i, j=j, frames=len(gaps), lambda_eV=v))
    if not data:
        raise ValueError('No eligible pair. Check contacts and --min-frames')
    q1, med, q3 = np.percentile([r['lambda_eV'] for r in data], [25,50,75]).tolist()
    flags = []
    if min(r['frames'] for r in data) < 20:
        flags.append('few_frames')
    if len(data)<3:
        flags.append('few_pairs')
    if geometry!='qm':
        flags.append('geometry_unverified')
    if med<=0 or med>1:
        flags.append('check_outer_scale')
    info = dict(median_eV=med, q25_eV=q1, q75_eV=q3, flags=flags, frames=len(frames),
                n_pairs=len(data), excluded_pairs=len(contacts)-len(data), pairs=data)
    provenance = dict(method='contact_gap_ddof1', geometry=geometry, min_frames=minimum,
                      species=next(iter(names.values())), sites_sha256=digest(sites_path),
                      pairs_sha256=digest(pairs_path))
    return dict(temperature=temp, provenance=provenance, outer={carrier:info},
                kmc={carrier:dict(lam_out=med)}, summary=dict(carrier=carrier, lambda_out_eV=med, flags=flags))


def outer(a):
    result = check_geometry(outer_result(a.sites,a.pairs,a.carrier,a.temperature,a.min_frames,a.geometry),a.sites)
    save(a.out+'_lambda.json', result)


def site_record(sites):
    """Settings of the site-disorder run beside X_sites.csv (X.json), {} if absent."""
    p=Path(sites)
    j=p.with_name(p.name[:-len('_sites.csv')]+'.json') if p.name.endswith('_sites.csv') else None
    try:
        return load(j) if j is not None and j.is_file() else {}
    except ValueError:
        return {}


def check_geometry(result, sites):
    """Flag site energies computed on flexible MD coordinates: intramolecular vibrations enter lambda_out."""
    geo=site_record(sites).get('geometry') or {}
    used=geo.get(result['provenance']['species'],{}).get('geometry')
    if used:
        result['provenance']['geometry_recorded']=used
    if used=='qm' and result['provenance']['geometry']=='unknown':
        result['provenance']['geometry']='qm'
        for info in result['outer'].values():
            info['flags'][:]=[x for x in info['flags'] if x!='geometry_unverified']
    if used=='md':
        for info in result['outer'].values():
            info['flags'][:]=[x for x in info['flags'] if x!='geometry_unverified']+['md_geometry']
        print('[note] site energies use MD coordinates (flexible molecule): lambda_out also counts intramolecular '
              'vibrations, an upper bound')
    return result


def add_parsers(sub):
    for cmd, fun, help_text in [
        ('film-uq', uq, 'Zero-field mobility uncertainty and evidence grade'),
        ('film-ensemble', ensemble, 'Independent morphology convergence'),
        ('film-outer', outer, 'Outer reorganization energy from equilibrium contacts')]:
        p = sub.add_parser(cmd, help=help_text)
        p.add_argument('--carrier',choices=['hole','electron'],default='hole',help='Carrier')
        p.add_argument('--out',default=cmd.replace('-','_'),help='Output prefix')
        if fun is uq:
            p.add_argument('--network',required=True,help='film-network JSON')
            p.add_argument('--sigma-delta',type=float,default=0.,help='GDM sensitivity ± meV')
        elif fun is ensemble:
            p.add_argument('--plan',required=True,help='film-setup seeds.json')
            p.add_argument('--filename',default='film_network.json',help='Relative network JSON in each folder')
            p.add_argument('--tolerance',type=float,default=.25,help='Fractional tolerance')
        else:
            p.add_argument('--sites',required=True,help='Site energies CSV')
            p.add_argument('--pairs',required=True,help='Neighbour pairs CSV')
            p.add_argument('--temperature',type=float,default=300.,help='Equilibrium MD temperature / K')
            p.add_argument('--min-frames',type=int,default=5,help='Minimum contact frames')
            p.add_argument('--geometry',choices=['unknown','qm','md'],default='unknown',help='Declared site geometry')
        p.set_defaults(func=fun)


def auto_outer(a, lj):
    if (lj or {}).get('provenance',{}).get('method')=='contact_gap_ddof1':
        if not a.lam:
            raise ValueError('film-outer supplies only external lambda. Provide --lam too.')
        if any(c not in lj.get('kmc',{}) for c in a.carriers) and a.lam_out is None:
            raise ValueError('Outer energy file lacks requested carrier')
    if not getattr(a, 'outer_auto', False):
        return lj
    if a.lam_out is not None or lj is not None or not a.lam:
        raise ValueError('--outer-auto requires --lam and excludes --lambda-json and --lam-out')
    md = getattr(a, 'outer_temperature', None)
    md = 300. if md is None else number(md)
    print('lambda_out from an MD ensemble at', md, 'K (--outer-temperature)')
    combined = {'outer': {}, 'kmc': {}, 'temperature': md, 'automatic': True}
    for car in a.carriers:
        d = check_geometry(outer_result(a.sites, a.pairs, car, md, 5, 'qm'), a.sites)
        if 'check_outer_scale' in d['outer'][car]['flags']:
            raise ValueError('Check outer energy scale before use')
        combined['outer'].update(d['outer'])
        combined['kmc'].update(d['kmc'])
        combined['provenance'] = d['provenance']
    return combined
