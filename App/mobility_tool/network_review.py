"""Batch network review and optional geometry-checked partial DFT substitution."""
import argparse
import csv
import hashlib
import json
import math
from pathlib import Path
import numpy as np
from scipy.spatial.distance import cdist
from . import collective, __version__
from .ceds import crystal_pairs
from .crystal import find_molecules, read_cif
from .diagnose import diagnose
from .gaussian_io import read_geometry


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def records(path, required):
    with path.open(encoding='utf-8-sig',newline='') as f:
        reader = csv.DictReader(f)
        cols = reader.fieldnames or []
        if not set(required.split()) <= set(cols) or len(set(cols)) != len(cols):
            raise ValueError(f'{path}: expected {required}')
        for i,r in enumerate(reader,2):
            if None in r or None in r.values() or not r['name'].strip():
                raise ValueError(f'{path} line {i}')
            yield {k:v.strip() for k,v in r.items()}


def substitute(cif, rows, base, d, car):
    crys = read_cif(cif)
    mols = find_molecules(crys)
    n = max(len(m['symbols']) for m in mols)
    mols = [m for m in mols if len(m['symbols']) == n]
    pairs,_ = crystal_pairs(crys,mols,cutoff=d['cutoff_A'])
    values = {r['gid']:r['J_'+car] for r in d['pairs']}
    changes = {}
    for row in rows:
        path = (base/row['xyz']).resolve()
        if base.resolve() not in path.parents or path.suffix.lower() != '.xyz':
            raise ValueError('Expected relative XYZ below the coupling table')
        atoms = read_geometry(path)
        if int(row['n_a']) != n or len(atoms) != 2*n:
            raise ValueError(f'{path}: check fragment sizes')
        xyz = np.array([a[1:] for a in atoms])
        fp = np.sort(cdist(xyz[:n], xyz[n:]).ravel())
        hits = [p for p in pairs if np.max(abs(p['fingerprint']-fp))<0.03]
        if len(hits)!=1:
            raise ValueError(f'{path}: expected one contact fingerprint match, found {len(hits)}')
        p=hits[0]
        g=p['gid']
        expected=sorted(sorted(mols[p[k]]['symbols']) for k in ('ref','mol'))
        actual=sorted(sorted(a[0] for a in part) for part in (atoms[:n],atoms[n:]))
        J=float(row['J_'+car])
        if expected!=actual or g in changes or not math.isfinite(J):
            raise ValueError(f'{path}: composition, duplicate group or coupling error')
        changes[g]=dict(xyz=path.name,sha256=digest(path),eht_meV=values[g],dft_meV=J,
                        max_distance_error_A=float(max(abs(p['fingerprint']-fp))))
        values[g]=abs(J)
    return dict(replacements=changes, remaining_eht=sorted(set(values)-set(changes)),
                network=collective.analyze(d['periodic_edges'],values,d['Z'],d['lambda'][car],d['T']))


def run(panel, folder, table=None, T=300., cutoff=4.):
    data=list(records(table,'name xyz n_a J_hole J_electron')) if table else []
    output=[]
    seen=set()
    for entry in records(panel,'name carrier lam'):
        name,car,lam=entry['name'],entry['carrier'],float(entry['lam'])
        if (name,car) in seen or car not in ('hole','electron') or Path(name).name!=name:
            raise ValueError(f'Check crystal name and carrier: {name} {car}')
        seen.add((name,car))
        cif=folder/(name+'.cif')
        # diagnose evaluates both orbitals. Only the requested carrier is retained.
        d=diagnose(cif,lam,lam,T=T,cutoff=cutoff,phonons=False,uq=True)
        net=d['carriers'][car]['collective']
        if not net['sites']:
            raise ValueError(name+': '+net['status'])
        row=dict(name=name,carrier=car,lambda_eV=lam,cif_sha256=digest(cif),eht=net,
                 warnings=d['warnings']+d['carriers'][car]['warnings'],notes=d['notes'])
        selected=[r for r in data if r['name']==name]
        if table and not selected:
            raise ValueError(f'{name}: no matching DFT records')
        if selected:
            row['mixed']=substitute(cif,selected,table.parent,d,car)
        output.append(row)
    if not output:
        raise ValueError('Empty panel')
    return dict(version=__version__,T_K=T,cutoff_A=cutoff,phonons=False,scale='bench',
                panel_sha256=digest(panel),table_sha256=digest(table) if table else None,rows=output)


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('panel',type=Path,help='CSV: name,carrier,lam (eV)')
    parser.add_argument('folder',type=Path,help='folder containing name.cif')
    parser.add_argument('prefix',type=Path)
    parser.add_argument('--table',type=Path,help='CSV: name,xyz,n_a,J_hole,J_electron (meV)')
    parser.add_argument('--temp',type=float,default=300.)
    parser.add_argument('--cutoff',type=float,default=4.)
    a=parser.parse_args()
    result=run(a.panel,a.folder,a.table,a.temp,a.cutoff)
    from .network_html import export
    export(result,a.prefix)
    print(f"{len(result['rows'])} structures/carriers -> {a.prefix}.network.html")


if __name__=='__main__':
    main()
