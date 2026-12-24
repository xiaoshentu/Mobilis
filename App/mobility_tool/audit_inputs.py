"""Create replayable coupling networks from CIFs or matching CEDS exports."""
import csv
import hashlib
import io
import json
from pathlib import Path
import numpy as np
from .crystal import read_cif, find_molecules
from .ceds import CEDS, EHTSurface
from .periodic_layer import crystal_reference

CARRIERS = ("hole", "electron")


def digest(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def geometry_id(crys):
    # A duplicate-content hint, not an identification of polymorphs.
    atoms = sorted((s, *map(float, np.round(v % 1., 7) % 1.))
                   for s, v in zip(crys["symbols"], crys["frac"]))
    shape = (np.round(crys["cell"], 7).tolist(), atoms)
    return hashlib.sha256(json.dumps(shape).encode()).hexdigest()


def from_cif(path, cutoff=4., history=None, temperature=None):
    path = Path(path)
    if not np.isfinite(cutoff) or cutoff <= 0:
        raise ValueError("cutoff must be positive")
    before = digest(path)
    crys = read_cif(path)
    mols = find_molecules(crys)
    if not mols:
        raise ValueError("no molecular sites")
    size = max(len(m["symbols"]) for m in mols)
    active = [m for m in mols if len(m["symbols"]) == size]
    if len({tuple(sorted(m["symbols"])) for m in active}) > 1:
        raise ValueError("mixed molecular species require a supplied graph")
    ce = CEDS(crys, active, cutoff=cutoff, frame="all")
    notes = list(crys.get("warnings", [])) + list(ce.notes)
    if len(active) < len(mols):
        notes.append(f"largest-molecule selection omitted {len(mols)-len(active)} sites")
    if crys.get("disorder_info"):
        notes.append("CIF disorder: main component only")
    if not ce.pairs:
        raise ValueError("no neighbours at this cutoff")
    if history is None:
        if temperature is not None:
            raise ValueError("temperature requires a matched CEDS export")
        surfaces = {mirror: EHTSurface(ce.sym, ce.Y, mirror=mirror) for mirror in (False, True)}
        values = {}
        for p in ce.pairs:
            surf = surfaces[bool(p.get("mirror"))]
            values[p["gid"]] = {c: dict(mean=ce.chi(c,p["g"])*float(np.asarray(surf(np.array([p["q0"]]), c)).ravel()[0]))
                                for c in CARRIERS}
            for c in CARRIERS:
                if ce.characters[c].get(p["g"]) != ce.chi(c,p["g"]):
                    notes.append(f'G{p["gid"]} {c}: unresolved phase, CEDS fallback +1')
        source = dict(model="CIF_EHT", unit="meV", phase="CEDS_chi")
    else:
        values, source = _history(history, temperature, ce.pairs)
    if digest(path) != before:
        raise ValueError("source changed during audit")
    return dict(schema="mobilis-layer-input-1", name=path.stem, sha256=before,
                geometry=geometry_id(crys), cutoff_A=cutoff, n_sites=len(active),
                warnings=notes, omitted_sites=len(mols)-len(active), source=source,
                edges=[[int(i),int(j),v.tolist(),list(map(int,t)),int(g)]
                       for i,j,v,t,g in ce.edges if g in values],
                stats={str(g):r for g,r in values.items()}, **crystal_reference(crys, active))


def _history(path, temperature, pairs):
    """Load signed coupling statistics. Never fill missing thermal groups with EHT."""
    if temperature is None or not np.isfinite(temperature) or temperature <= 0:
        raise ValueError("choose a positive history temperature")
    raw = Path(path).read_bytes()
    blocks = raw.decode("utf-8-sig").replace("\r","").strip().split("\n\n")
    def section(i):
        return [r for r in csv.DictReader(io.StringIO(blocks[i].strip()))
                if float(r["T_K"]) == temperature]
    stats = {}
    distances = {p["gid"]:p["r_centroid"] for p in pairs}
    for r in section(0):
        g, c = int(r["group"]), r["carrier"]
        if g not in distances or not abs(distances[g]-float(r["r_centroid_A"])) <= .0006:
            raise ValueError(f"check CIF, cutoff and group G{g}: centroid mismatch")
        if c not in CARRIERS or c in stats.setdefault(g, {}):
            raise ValueError("duplicate or invalid carrier")
        mean, std = float(r["V_mean_meV"]), float(r["sigma_meV"])
        if not np.isfinite([mean,std]).all() or std < 0:
            raise ValueError("invalid thermal statistics")
        stats[g][c] = dict(mean=mean, std=std)
    if not stats or any(set(x)!=set(CARRIERS) for x in stats.values()):
        raise ValueError("missing temperature or carrier")
    matches = section(1)
    if len(matches)!=1:
        raise ValueError("need exactly one mobility reference at this temperature")
    reference = {c:[float(matches[0][key+c]) for key in ('mu_', 'mu2_')] for c in CARRIERS}
    if not np.isfinite(list(reference.values())).all():
        raise ValueError("invalid mobility reference")
    return stats, dict(model="CEDS_MD", unit="meV", T_K=temperature,
                       csv_sha256=hashlib.sha256(raw).hexdigest(), archived=reference,
                       unmodelled_groups=sorted(set(distances)-set(stats)))
