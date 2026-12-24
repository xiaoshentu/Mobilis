# -*- coding: utf-8 -*-
"""Molecular-crystal mobility benchmark (crystal-bench, v2.8).

One command from a folder of CIF files to a calculated-vs-measured table that ml-calib can calibrate:

    per crystal: built-in EHT couplings (benchmark scale) → dynamic disorder σ_J/J from the measured atomic
    displacement parameters (adp-disorder; default value when the CIF has none) → transient-localization
    mobility in the transport plane → zero-field hopping mobility (Marcus, exact homogenization formula) when a
    reorganization energy is known → 2|J|/λ, descriptors → one table row.

The built-in reference set (REFERENCE) holds measured single-crystal mobilities with method, direction, conditions,
source, a check level and a role. Level A: value read in the cited paper; B: value quoted by another paper. Only
core rows enter the calibration; cross-check rows (crystals of earlier Mobilis papers) are computed and compared
separately, and excluded rows only computed. Level-B rows and best-device maxima are left out of the calibration
unless asked for, because the calibration needs averages or ranges with an error bar.
"""
import csv
import glob
import math
import os
import re

import numpy as np

DEFAULT_SIGMA = 0.30          # σ_J/|J| when the CIF has no anisotropic displacement parameters
DEFAULT_HTAU_MEV = 5.0

# role: "core" (enters the calibration), "crosscheck" (crystals of earlier Mobilis papers: computed and compared, kept
# out of the calibration unless asked for), "excluded" (data already used elsewhere; computed only).
# kind: "avg" (device average ± sd), "range" (literature range lo–hi; μ = geometric mean, log spread = half the
# range), "max" (best device), "axis" (bulk time of flight along one axis).
def _r(name, carrier, mu, sd=None, kind="avg", lo=None, hi=None, method="", T=300, source="", structure="",
       level="A", role="core", direction="max"):
    if lo and hi:
        mu = math.sqrt(lo * hi)
        sd = mu * (math.sqrt(hi / lo) - 1.0)
    return {"name": name, "carrier": carrier, "mu_exp": mu, "mu_exp_sd": sd, "kind": kind, "lo": lo, "hi": hi,
            "direction": direction, "method": method, "T_K": T, "source": source, "structure": structure,
            "level": level, "role": role}


VONG = "Vong et al., J. Phys. Chem. Lett. 13, 5530 (2022), Table 1"
REFERENCE = [
    # ---- core set: not used in earlier Mobilis papers
    _r("TES-ADT", "hole", 1.2, 0.2, method="single-crystal OFET, anti isomer, literature average", source=VONG,
       structure="CCDC (anti isomer)"),
    _r("diF-TES-ADT", "hole", 2.2, 1.1, method="single-crystal OFET, anti isomer, literature average", source=VONG,
       structure="CCDC (anti isomer)"),
    _r("TIPS-pentacene", "hole", 0.65, 0.35, method="single-crystal OFET, literature average", source=VONG,
       structure="CCDC"),
    _r("BTBT", "hole", 0.024, 0.007, method="OFET, literature average", source=VONG, structure="CCDC"),
    _r("Ph-BTBT-C10", "hole", None, kind="range", lo=10.0, hi=18.0,
       method="blade-coated single-crystal film OFET, 5 devices: 2-probe 10 (lin) / 13 (sat), 4-probe 18; "
              "earlier best 14.7", source="Cho & Mori, Phys. Rev. Applied 5, 064017 (2016); Iino et al., "
              "Nat. Commun. 6, 6828 (2015)", structure="CCDC (Iino 2015, bilayer herringbone phase)"),
    _r("C10-DNTT", "hole", 12.0, kind="max", method="single-crystal OFET, best value",
       source="Uemura et al., Curr. Appl. Phys. 12, S87 (2012), quoted in Kraft et al., Org. Electron. 33 (2016)",
       structure="CCDC", level="B"),
    _r("C10-DNBDT-NW", "hole", 16.0, kind="max", method="single-crystal OFET, best device",
       source="Mitsui et al. (2014), quoted in Kubo et al., Nat. Commun. 7, 11156 (2016)", structure="CCDC",
       level="B"),
    _r("PDIF-CN2", "electron", None, kind="range", lo=1.0, hi=6.0,
       method="single-crystal OFET in vacuum, 6 devices (air 0.8-3)",
       source="Molinari et al., arXiv 0902.0875 (J. Am. Chem. Soc. 2009)", structure="CCDC"),
    _r("PhC2-BQQDI", "electron", 3.0, kind="max", method="single-crystal OFET (reliability 89%); Hall 4.08", T=296,
       source="Okamoto et al., Sci. Adv. 6, eaaz0632 (2020), DOI 10.1126/sciadv.aaz0632",
       structure="CCDC 1938483 (296 K)"),
    _r("C8-BQQDI", "electron", 0.33, kind="max", method="single-crystal OFET", T=296,
       source="Okamoto et al., Sci. Adv. 6, eaaz0632 (2020)", structure="CCDC 1938481"),
    _r("Ph-BQQDI", "electron", 1.0, kind="max", method="single-crystal OFET, best device", T=296,
       source="Yu et al., Commun. Chem. 4, 155 (2021), DOI 10.1038/s42004-021-00583-2", structure="CCDC 1997508"),
    _r("Cy6-BQQDI", "electron", 1.8, 0.21, method="single-crystal OFET, 12 devices (best 2.3)", T=296,
       source="Yu et al., Commun. Chem. 4, 155 (2021)", structure="CCDC 1997507"),
    _r("ChxC2-BQQDI", "electron", None, kind="range", lo=1.92, hi=2.35,
       method="single-crystal OFET, linear 1.92 / saturation 2.35", T=296,
       source="Kumagai et al., Mol. Syst. Des. Eng. (2025), DOI 10.1039/d4me00110a", structure="CCDC 2232687"),
    # ---- cross-check: crystals of earlier Mobilis papers; literature range harmonized
    _r("rubrene", "hole", None, kind="range", lo=9.25, hi=15.4,
       method="single-crystal OFET: literature average 9.25 ± 0.75; four-probe along b 15.4",
       source=VONG + "; Mobilis CPC and JCP papers (15.4 along b)", structure="orthorhombic Cmce; COD 2312007 "
       "(100 K)", role="crosscheck"),
    _r("C8-BTBT", "hole", None, kind="range", lo=6.0, hi=16.4,
       method="single-crystal OFET: literature average 6.0 ± 1.1; inkjet-printed single-crystal films 16.4 (mean)",
       source=VONG + "; Mobilis CPC paper (16.4 mean, 31.3 max)", structure="room-temperature phase (CCDC 679293)",
       role="crosscheck"),
    _r("DNTT", "hole", None, kind="range", lo=9.0, hi=10.0, method="single-crystal OFET, about 9 to approaching 10",
       source="Haas et al., Appl. Phys. Lett. 95, 022111 (2009); Xie et al., Adv. Mater. 25, 3478 (2013)",
       structure="CCDC 644240", level="B", role="crosscheck"),
    _r("pentacene", "hole", None, kind="range", lo=1.4, hi=35.0,
       method="FET on sublimed crystals 0.6-1.4; SCLC on purified crystals 35",
       source="as compiled in the Mobilis JCTC paper", structure="CCDC 114447", level="B", role="crosscheck"),
    # ---- excluded: the anisotropy test of the Mobilis CPC paper
    _r("naphthalene", "hole", 1.34, kind="axis", method="TOF, ultrapure crystal, b axis (a 0.79, c* 0.31)",
       source="Landolt-Börnstein (Karl), quoted in Lee et al., arXiv 2007.09603, Table I",
       structure="examples/test_run", level="B", role="excluded"),
    _r("naphthalene", "electron", 0.63, kind="axis", method="TOF, ultrapure crystal, b axis (a 0.58, c* 0.39)",
       source="Landolt-Börnstein (Karl), quoted in Lee et al., arXiv 2007.09603, Table I",
       structure="examples/test_run", level="B", role="excluded"),
]
KEYS = ("name", "carrier", "mu_exp", "mu_exp_sd", "kind", "lo", "hi", "direction", "method", "T_K", "source",
        "structure", "level", "role")
SD_MAX_LOG = 0.25             # assumed log10 spread of a best-device value (×1.8) when it enters the calibration
ROLES = ("core", "crosscheck", "excluded")


def norm(s):
    return re.sub(r"[^a-z0-9]", "", str(s).lower())


def reference(extra=None):
    """Built-in rows as dicts; rows of a user table (same column names, at least name and mu_exp) replace or add."""
    rows = [dict(r) for r in REFERENCE]
    if extra:
        for r in csv.DictReader(open(extra, newline="", encoding="utf-8-sig")):
            r = {k.strip(): (v.strip() if isinstance(v, str) else v) for k, v in r.items() if k}
            if not r.get("name"):
                continue
            d = {k: r.get(k) for k in KEYS}
            d["carrier"] = d.get("carrier") or "hole"
            for k in ("mu_exp", "mu_exp_sd", "T_K", "lo", "hi"):
                try:
                    d[k] = float(d[k]) if d.get(k) not in (None, "") else None
                except ValueError:
                    d[k] = None
            d["kind"] = d.get("kind") or "avg"
            d["direction"] = d.get("direction") or "max"
            d["level"] = d.get("level") or "user"
            d["role"] = d.get("role") if d.get("role") in ROLES else "core"
            if d.get("lo") and d.get("hi") and not d.get("mu_exp"):
                d.update({k: v for k, v in _r(d["name"], d["carrier"], None, lo=d["lo"], hi=d["hi"]).items()
                          if k in ("mu_exp", "mu_exp_sd")})
            d["source"] = d.get("source") or os.path.basename(extra)
            rows = [x for x in rows if not (norm(x["name"]) == norm(d["name"]) and x["carrier"] == d["carrier"])]
            rows.append(d)
    return rows


def checklist_rows(rows):
    seen, out = set(), []
    for r in rows:
        if r.get("role") == "excluded" or r["name"] in seen:
            continue
        seen.add(r["name"])
        out.append({"name": r["name"], "role": r.get("role", "core"), "carrier": r["carrier"],
                    "structure": r["structure"], "source": r["source"], "file_name": f"{r['name']}.cif"})
    return out


def match_cifs(folder, rows):
    """{cif path: [reference rows]} by file name (case, '-', '_' and spaces ignored); unmatched CIFs map to []."""
    out = {}
    for p in sorted(glob.glob(os.path.join(folder, "*.cif"))):
        stem = norm(os.path.splitext(os.path.basename(p))[0])
        out[p] = [r for r in rows if norm(r["name"]) == stem]
    return out


def read_lambda(name, lam_dir=None, lam_table=None, lam_all=None):
    """{carrier: λ (eV)} from <name>_lambda.json (reorg results), a CSV name,lambda_hole,lambda_electron or one value."""
    import json
    lam = {}
    if lam_dir:
        for p in glob.glob(os.path.join(lam_dir, "*_lambda.json")):
            if norm(os.path.basename(p)[:-len("_lambda.json")]) == norm(name):
                d = json.load(open(p, encoding="utf-8"))
                res = d.get("results", {})
                for c in ("hole", "electron"):
                    v = (res.get(c) or {}).get("lambda_eV")
                    if v is None:
                        v = (d.get("ip_ea", {}).get("lambda_h" if c == "hole" else "lambda_e") or {}).get("eV")
                    if v:
                        lam[c] = float(v)
    if lam_table:
        for r in csv.DictReader(open(lam_table, newline="", encoding="utf-8-sig")):
            if norm(r.get("name", "")) == norm(name):
                for c, keys in (("hole", ("lambda_hole", "lambda_h", "lambda")),
                                ("electron", ("lambda_electron", "lambda_e", "lambda"))):
                    v = next((r[k] for k in keys if r.get(k) not in (None, "")), None)
                    if v is not None:
                        lam[c] = float(v)
    if lam_all:
        for c in ("hole", "electron"):
            lam.setdefault(c, float(lam_all))
    return lam


J_MAIN_MIN = 5.0              # |J| (meV) below which an EHT coupling is too small to be rescaled by a ratio


def read_j_table(path):
    """{crystal: {group id: {'hole': J, 'electron': J, 'xyz': path or None}}} (meV) of DFT couplings of the
    calibration dimers: the CSV of eht-scale-fit (name, xyz, J_hole, J_electron; the group id is the xyz file name,
    G2.xyz → 2) or the same with a column group instead of xyz."""
    out, base = {}, os.path.dirname(os.path.abspath(path))
    with open(path, newline="", encoding="utf-8-sig") as fh:
        for r in csv.DictReader(fh):
            r = {k.strip(): (v or "").strip() for k, v in r.items() if k}
            xyz = r.get("xyz", "").replace("\\", "/")
            gid = r.get("group") or os.path.splitext(xyz.split("/")[-1])[0]
            gid = gid[1:] if gid[:1] in "Gg" else gid
            if not r.get("name") or not gid:
                raise ValueError(f"{path}: every row needs name and group (or xyz = <name>/G<group>.xyz)")
            row = {}
            for c in ("hole", "electron"):
                v = r.get("J_" + c, "")
                if v:
                    row[c] = float(v)
                    if not math.isfinite(row[c]):
                        raise ValueError(f"{path}: {r['name']} G{gid}: J_{c} = {v}")
            f = os.path.join(base, xyz) if xyz else ""
            row["xyz"] = f if f and os.path.isfile(f) else None
            row["n_a"] = int(r["n_a"]) if r.get("n_a") else None
            out.setdefault(norm(r["name"]), {})[gid] = row
    return out


def _xyz_distance(path, n_a):
    """Distance of the centroids of the two molecules of a dimer xyz file (Å)."""
    x = np.array([[float(v) for v in ln.split()[1:4]] for ln in open(path, encoding="utf-8").read().splitlines()[2:]
                  if ln.strip()])
    n = n_a or len(x) // 2
    return float(np.linalg.norm(x[:n].mean(0) - x[n:].mean(0)))


def apply_dft(coup, table, carrier):
    """Replace the (scaled) EHT couplings of one carrier by DFT values where the table has them, in place.

    The magnitude comes from DFT, the sign from EHT: orbital phases of separate DFT dimer jobs are arbitrary, whereas
    the EHT signs belong to one phase convention for the whole crystal and decide the interference in TLT. With a
    disorder ensemble the DFT value replaces the main component. Returns the report of what was replaced; coverage is
    the share of Σ m J² r² that has a DFT value (evaluated with the couplings finally used)."""
    rep = {"replaced": [], "missing": [], "warnings": []}
    num = den = 0.0
    for gid, row in coup.items():
        t = table.get(str(gid), {})
        old = float(row.get(carrier + "_main", row[carrier]))
        if carrier in t:
            if t.get("xyz"):
                r = _xyz_distance(t["xyz"], t.get("n_a"))
                if abs(r - row["r_centroid"]) > 0.05:
                    raise ValueError(f"G{gid}: the DFT dimer has a centroid distance of {r:.2f} Å, the crystal group "
                                     f"{row['r_centroid']:.2f} Å; the table belongs to another structure")
            new = abs(t[carrier])
            if carrier + "_rms" in row:
                if abs(old) >= J_MAIN_MIN:
                    f = new / abs(old)
                    for key in (carrier, carrier + "_rms", carrier + "_sd"):
                        row[key] *= f
                else:
                    row[carrier] = math.copysign(new, old)
                    row[carrier + "_rms"] = math.hypot(new, row[carrier + "_sd"])
                row[carrier + "_main"] = math.copysign(new, old)
            else:
                row[carrier] = math.copysign(new, old)
            row["dft"] = True
            rep["replaced"].append({"group": gid, "J_eht_meV": old, "J_dft_meV": new})
        w = row[carrier] ** 2 * row["r_centroid"] ** 2 * row.get("multiplicity", 1)
        den += w
        if row.get("dft"):
            num += w
        elif abs(row[carrier]) >= J_MAIN_MIN:
            rep["missing"].append({"group": gid, "J_eht_meV": old})
    rep["coverage"] = num / den if den > 0 else 0.0
    if rep["replaced"] and rep["coverage"] < 0.95:
        rep["warnings"].append("DFT couplings cover {c:.0%} of ΣJ²r²; missing: {m}".format(
            c=rep["coverage"], m=", ".join(f"G{x['group']}" for x in rep["missing"]) or "—"))
    return rep


def _bond_groups(crys, mols, coup, carrier, cutoff, keep):
    """Dimer-group id of every bond of the TLT supercell (same order as transport._bonds)."""
    from .kmc import graph_from_crystal
    from .transport import bond_index
    keys = list(coup)                                    # integer codes: group ids may be strings ('m1-3', v2.14.2)
    code = {gid: dict({carrier: float(i + 1)}, **({"fingerprint": coup[gid]["fingerprint"]}
                                                  if coup[gid].get("fingerprint") is not None else {}))
            for i, gid in enumerate(keys)}
    gc = graph_from_crystal(crys, mols, code, cutoff, carrier=carrier, signed=True)
    idx = bond_index(gc, keep)
    return [keys[int(round(gc["edges"][n][3] * 1000)) - 1] for n in idx]


def _bond_sigma(crys, mols, coup, adp, carrier, cutoff, keep, g, k_abs=None):
    """{bond index: σ (eV)} with the geometric mean of the two ADP bounds per dimer group.
    k_abs: EHT scale; groups with a DFT coupling then keep the absolute fluctuation k·σ_EHT, because replacing the mean
    coupling does not change how strongly the coupling responds to the motion."""
    from .transport import _bonds
    gid_of = _bond_groups(crys, mols, coup, carrier, cutoff, keep)
    bonds = _bonds(g, keep)
    rel, fix = {}, {}
    for grp in adp["groups"]:
        if k_abs and coup.get(grp["id"], {}).get("dft"):
            fix[grp["id"]] = k_abs * math.sqrt(max(grp[carrier]["sigma_meV"], 0)
                                               * max(grp[carrier]["sigma_lib_meV"], 0)) / 1000.0
        j = abs(grp[carrier]["J0_meV"])
        if j > 1e-6:
            rel[grp["id"]] = math.sqrt(max(grp[carrier]["sigma_meV"], 0) * max(grp[carrier]["sigma_lib_meV"], 0)) / j
    return {k: fix[gid_of[k]] if gid_of[k] in fix else rel.get(gid_of[k], DEFAULT_SIGMA) * abs(bonds[k][4])
            for k in range(len(bonds))}


def _add_static(sig, crys, mols, coup, static_sd, carrier, cutoff, keep, g):
    """Static (disorder-ensemble) spread σ_st of each dimer group added in quadrature to the dynamic σ of its bonds."""
    from .transport import _bonds
    gid_of = _bond_groups(crys, mols, coup, carrier, cutoff, keep)
    bonds = _bonds(g, keep)
    out = {}
    for k in range(len(bonds)):
        dyn = sig[k] if isinstance(sig, dict) else float(sig) * abs(bonds[k][4])
        st = static_sd.get(gid_of[k], 0.0) / 1000.0
        out[k] = math.sqrt(dyn ** 2 + st ** 2)
    return out


def d_eff(coup, carrier):
    """Effective number of coupled neighbours (participation number of J²) of the reference molecule,
    D_eff = (Σ_i J_i²)² / Σ_i J_i⁴ over all its neighbours (multiplicity counted): 2 for a one-dimensional stack,
    4–6 for a two-dimensional herringbone / brick-wall layer. Low D_eff = few channels, easily blocked by defects."""
    j2 = []
    for row in coup.values():
        if row.get("fingerprint") is not None:            # group of another molecule of the cell (v2.14.2)
            continue
        v = row.get(carrier + "_rms", row.get(carrier))
        if v is not None:
            j2 += [float(v) ** 2] * int(row.get("multiplicity", 1))
    s2, s4 = sum(j2), sum(x * x for x in j2)
    return s2 * s2 / s4 if s4 > 0 else None


SCAFFOLDS = (("bqqdi", "BQQDI"), ("adt", "ADT"), ("btbt", "BTBT"), ("dntt", "DNTT"), ("dnbdt", "DNBDT"),
             ("pentacene", "acene"), ("rubrene", "acene"), ("naphthalene", "acene"), ("anthracene", "acene"),
             ("pdi", "PDI"))


def scaffold(name):
    """Core family of a material name (for leave-one-family-out cross-validation in ml-calib --cv group)."""
    n = norm(name)
    for key, fam in SCAFFOLDS:
        if key in n:
            return fam
    return name


def auto_plane(graph, lattice):
    """Transport plane (two lattice axes) with the largest Σ J² r_∥² of all hops projected into it."""
    Lt = np.asarray(lattice, float)
    best, keep = -1.0, (0, 1)
    for k in (2, 0, 1):
        i, j = [x for x in range(3) if x != k]
        n = np.cross(Lt[i], Lt[j])
        n /= np.linalg.norm(n)
        s = sum(e[3] ** 2 * (np.dot(e[2], e[2]) - np.dot(e[2], n) ** 2) for e in graph["edges"])
        if s > best * (1 + 1e-9):
            best, keep = s, (i, j)
    return keep


def in_plane(mu, lattice, keep):
    """Principal values (descending) of a Cartesian 3×3 tensor restricted to the plane of two lattice axes."""
    Lt = np.asarray(lattice, float)
    u = Lt[keep[0]] / np.linalg.norm(Lt[keep[0]])
    v = Lt[keep[1]] - np.dot(Lt[keep[1]], u) * u
    v /= np.linalg.norm(v)
    P = np.stack([u, v], axis=1)
    return np.sort(np.linalg.eigvalsh(P.T @ np.asarray(mu) @ P))[::-1]


def compute(cif, carrier, lam=None, T=300.0, cutoff=4.0, eht_scale="bench", sigma=None, htau_meV=DEFAULT_HTAU_MEV,
            n_real=8, size=None, use_adp=True, adp_samples=40, plane=None, frontier="auto", disorder="auto",
            min_minor=None, dft_j=None):
    """All calculated quantities of one crystal and carrier (dict).
    frontier (v2.14): auto = frontier check (lone-pair σ orbital → π orbital, near-degenerate π orbitals → effective
    coupling), pi, plain (as before v2.14). disorder: auto = ensemble of the disorder variants when a minor component
    has occupancy ≥ min_minor (cifdisorder), major = main component only (as before v2.14).
    dft_j: DFT couplings of this crystal {group: {'hole': J, 'electron': J}} (read_j_table) replacing EHT values."""
    from . import ehtscale as ES
    from .crystal import find_molecules, read_cif
    from .kmc import analytic_equivalent_sites, graph_from_crystal
    from .transport import tlt_mobility
    from .workflow import eht_couplings_for_crystal
    from . import cifdisorder as CD
    crys = read_cif(cif)
    mols = find_molecules(crys)
    fr = None if frontier in (None, "", "plain") else frontier
    res0, coup = eht_couplings_for_crystal(crys, mols, cutoff, frontier=fr, all_refs=True)
    extra = {gid: r for gid, r in coup.items() if r.get("fingerprint") is not None}     # v2.14.2
    out = {"Z": len(mols), "warnings": [], "frontier": frontier or "plain", "disorder": "major"}
    if fr:
        out["frontier_check"] = {c: {k_: v for k_, v in d.items() if k_ != "weights"}
                                 for c, d in res0.get("frontier_check", {}).items()}
        out["warnings"] += res0.get("frontier_notes", [])
    ens = None
    if disorder == "auto":
        ens = CD.ensemble_couplings(cif, cutoff, min_minor if min_minor is not None else CD.MIN_MINOR,
                                    frontier=fr or "plain", crys=crys, mols=mols)
    k = ES.parse(eht_scale)
    if ens:
        out["disorder"] = "ensemble"
        out["disorder_variants"] = [{"label": v["label"], "p": v["p"]} for v in ens["variants"]]
        out["warnings"] += ens["warnings"]
        coup = {gid: dict(r) for gid, r in ens["groups"].items()}
        for gid, r in extra.items():                     # other molecules: no ensemble, main component only
            coup[gid] = dict(r, **{c + suf: r[c] for c in ("hole", "electron") for suf in ("_rms", "_main")},
                             **{c + "_sd": 0.0 for c in ("hole", "electron")})
        for row in coup.values():
            for c in ("hole", "electron"):
                f = ES.factor(k, c, row["weights"][c], row["d_min"]) if "model" in k else k[c]
                for key in (c, c + "_rms", c + "_sd", c + "_main"):
                    row[key] *= f
        sm = CD.summary({"groups": coup})[carrier]
        out["disorder_hop_ratio"] = sm["hop_ratio"]
        out["warnings"].append(
            "disorder ensemble ({v}): hopping Σ⟨J²⟩ / ΣJ²(main) = {r:.2f}, largest static spread σ_st/J = {s:.2f}"
            .format(v=", ".join(f"{x['label']} {x['p']:.2f}" for x in ens["variants"]), r=sm["hop_ratio"] or 0,
                    s=sm["max_rel_sd"]))
    else:
        ES.apply(coup, k)
    if dft_j:
        rep = apply_dft(coup, dft_j, carrier)
        out["dft_couplings"] = rep
        out["warnings"] += rep["warnings"]
    coup_hop = {gid: dict(r, **{c: r.get(c + "_rms", r[c]) for c in ("hole", "electron")}) for gid, r in coup.items()}
    g = graph_from_crystal(crys, mols, coup, cutoff, carrier=carrier, signed=True)
    ga = graph_from_crystal(crys, mols, coup_hop, cutoff, carrier=carrier)
    if extra:
        out["other_molecule_groups"] = len(extra)
        out["warnings"].append(f"{len(extra)} dimer group(s) of symmetry-inequivalent molecules computed from their own "
                               "geometry (main component; ADP σ and disorder ensemble refer to the reference molecule)")
    if g.get("unmatched_dimers"):
        out["warnings"].append(f"{g['unmatched_dimers']} dimer(s) match no coupling group and are left out")
    if not ga["edges"]:
        raise ValueError(f"{cif}: no coupled neighbours within {cutoff} Å")
    keep = tuple(sorted("abc".index(x) for x in plane)) if plane else auto_plane(ga, crys["lattice"])
    jmax = max(abs(e[3]) for e in ga["edges"]) * 1000.0
    out.update(J_max_meV=jmax, plane="".join("abc"[i] for i in keep), D_eff=d_eff(coup, carrier))
    sig, how = sigma, "given"
    if sig is None and use_adp:
        from . import adpdisorder as AD
        try:
            adp = AD.analyse(cif, T=T, cutoff=cutoff, n_samples=adp_samples)
            summ = adp["summary"].get(carrier)
            if summ:
                sig = _bond_sigma(crys, mols, coup, adp, carrier, cutoff, keep, g,
                                  k_abs=k[carrier] if dft_j else None)
                out["sigma_over_J"] = summ["sigma_over_J_mid"]
                how = f"ADP ({adp['T_meas']:g} K)"
                out["warnings"] += adp["warnings"]
        except ValueError as e:
            out["warnings"].append(str(e).split(": ", 1)[-1])
    if sig is None:
        sig, how = DEFAULT_SIGMA, "default"
        out["warnings"].append(f"σ_J/J = {DEFAULT_SIGMA:g} assumed (no ADP)")
    if not isinstance(sig, dict):
        out["sigma_over_J"] = float(sig)
    out["sigma_source"] = how
    if ens:
        sig = _add_static(sig, crys, mols, coup, {gid: r[carrier + "_sd"] for gid, r in coup.items()}, carrier,
                          cutoff, keep, g)
        out["sigma_source"] += " + static disorder"
    L = size or max(8, int(round(np.sqrt(600 / g["n_sites"]))))
    sizes = tuple(L if i in keep else 1 for i in range(3))
    t = tlt_mobility(g, T, carrier, sig, htau_meV / 1000.0, sizes, keep, n_real)
    w = in_plane(t["mu_tensor_cm2_Vs"], crys["lattice"], keep)
    out.update(mu_tlt_max=float(w[0]), mu_tlt_avg=float(0.5 * (w[0] + w[1])), L_A=t["L_A"],
               anisotropy=float(w[1] / w[0]) if w[0] > 0 else None)
    if lam:
        h = in_plane(analytic_equivalent_sites(ga, lam, T), crys["lattice"], keep)
        out.update(lambda_meV=lam * 1000.0, mu_hop_max=float(h[0]), mu_hop_avg=float(0.5 * (h[0] + h[1])),
                   j_over_lambda=2.0 * jmax / (lam * 1000.0))
    return out


def table_row(ref, calc):
    """Row of the ml-calib table (direction of the measurement chosen per reference row)."""
    d = "avg" if ref.get("direction") == "avg" else "max"
    sd = ref.get("mu_exp_sd")
    r = {"name": f"{ref['name']}" + ("" if ref["carrier"] == "hole" else " (e)"), "carrier": ref["carrier"],
         "mu_exp": ref.get("mu_exp"), "mu_exp_sd": sd, "mu_tlt": calc.get(f"mu_tlt_{d}"),
         "mu_hop": calc.get(f"mu_hop_{d}"), "j_over_lambda": calc.get("j_over_lambda"),
         "sigma_over_J": calc.get("sigma_over_J"), "log10_Jmax": math.log10(calc["J_max_meV"]),
         "anisotropy": calc.get("anisotropy"), "D_eff": calc.get("D_eff"), "level": ref.get("level"),
         "kind": ref.get("kind"), "role": ref.get("role", "core"), "group": scaffold(ref["name"]),
         "source": ref.get("source")}
    return r


def usable(ref, include_b=False, include_max=False, include_crosscheck=False):
    if ref.get("mu_exp") in (None, ""):
        return False
    role = ref.get("role", "core")
    if role == "excluded" or (role == "crosscheck" and not include_crosscheck):
        return False
    if ref.get("level") == "B" and not include_b:
        return False
    if ref.get("kind") == "max" and not include_max:
        return False
    return True


def exp_sd_for_calib(row):
    """mu_exp_sd for ml-calib: the measured spread, or a ×1.8 spread for best-device / single-axis values."""
    if row.get("mu_exp_sd"):
        return row["mu_exp_sd"]
    if row.get("mu_exp"):
        return row["mu_exp"] * (10 ** SD_MAX_LOG - 1)
    return None


TABLE_COLS = ("name", "carrier", "mu_exp", "mu_exp_sd", "mu_tlt", "mu_hop", "j_over_lambda", "sigma_over_J",
              "log10_Jmax", "anisotropy", "D_eff", "group", "level", "kind", "role", "source")


def write_table(rows, path):
    with open(path, "w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, TABLE_COLS, extrasaction="ignore")
        w.writeheader()
        for r in rows:
            w.writerow({k: ("" if r.get(k) is None else (f"{r[k]:.6g}" if isinstance(r[k], float) else r[k]))
                        for k in TABLE_COLS})
    return path


def summary(rows, roles=("core",)):
    """log10 error statistics of TLT, hopping and consensus against the measured values (rows with mu_exp and a
    role in roles)."""
    from .mlcalib import p_from_ratio
    out = {}
    for key in ("tlt", "hop", "consensus"):
        e = []
        for r in rows:
            y, t, h = r.get("mu_exp"), r.get("mu_tlt"), r.get("mu_hop")
            if not y or r.get("role", "core") not in roles:
                continue
            if key == "tlt" and t:
                z = math.log10(t)
            elif key == "hop" and h:
                z = math.log10(h)
            elif key == "consensus" and t and h and r.get("j_over_lambda") is not None:
                p = p_from_ratio(r["j_over_lambda"])
                z = p * math.log10(t) + (1 - p) * math.log10(h)
            elif key == "consensus" and t and not h:
                z = math.log10(t)
            else:
                continue
            e.append(z - math.log10(y))
        if e:
            e = np.array(e)
            out[key] = {"n": len(e), "mae_log": float(np.mean(np.abs(e))), "bias_log": float(np.mean(e)),
                        "factor": float(10 ** np.mean(np.abs(e))), "within3": float(np.mean(np.abs(e) <= math.log10(3)))}
    return out
