# -*- coding: utf-8 -*-
"""cif-audit and eht-scale-fit (v2.14): crystal structure check before a mobility calculation, and the element- and
distance-aware EHT scale fitted to DFT dimers."""
import csv
import glob
import json
import math
import os
from pathlib import Path

from .i18n import tr_cli as _t

T_FILE = "\n{f}: {sg}, Z = {z}, {n} atoms per molecule"
T_DIS_NONE = "  disorder: none (or minor components below {m:.0%})"
T_DIS = "  disorder: {k} variant(s) per molecule — {v}"
T_DIS_ROW = "    G{g:<3d} r {r:5.2f} Å  {c:<8s} main {a:7.1f}  ⟨J⟩ {b:7.1f}  √⟨J²⟩ {d:7.1f}  σ_st {s:6.1f} meV"
T_DIS_SUM = "  {c}: hopping Σ⟨J²⟩/ΣJ²(main) = {r:.2f}; largest σ_st/√⟨J²⟩ = {s:.2f}"
T_FR = "  {c:<8s} {lab}: π character {p:.2f}{lp}; π orbital {lab}{sh}; {n} orbital(s) in the coupling; gap to next π " \
       "orbital {g} eV; frontier weights {w}"
T_LP = " (lone pair)"
T_DEFF = "  D_eff (effective number of coupled neighbours, scaled couplings): hole {h}, electron {e}"
T_ADV = "  advice: {a}"
T_EXPORT = "  calibration dimers: {n} written to {d} (run the Gaussian jobs, then eht-scale-fit {root})"
T_OUT = "\noutputs: {a}, {b}"
A_LP = "{c}: the built-in {lab} is a lone-pair orbital; crystal-bench, tlt and kmc should use --frontier auto (default " \
       "of crystal-bench) or --pi, and the DFT orbital order should be checked"
A_DEG = "{c}: near-degenerate frontier π orbitals — use the effective coupling (crystal-bench --frontier auto, " \
        "film/ti --n-orb 2)"
A_DIS = "static disorder changes the hopping couplings by a factor {r:.2f} ({c}): use crystal-bench --disorder auto " \
        "(default)"
A_DIS_SIGN = "{c}: the sign of the strongest coupling depends on the variants (⟨J⟩ ≈ 0): band-like transport is " \
             "strongly suppressed; compare with the measured isomer ratio"
A_1D = "{c}: D_eff = {d:.1f} — essentially one-dimensional transport, very sensitive to defects and grain boundaries " \
       "(measured values are often far below the ideal-crystal prediction)"


def _f(v, fmt="{:.2f}"):
    return "—" if v is None else fmt.format(v)


def audit(cif, cutoff=4.0, eht_scale="bench", min_minor=0.10):
    """Structure check of one CIF: disorder ensemble, frontier orbitals, D_eff, advice (dict)."""
    from . import cifdisorder as CD
    from . import ehtscale as ES
    from .crystal import find_molecules, read_cif
    from .crystalbench import d_eff
    from .workflow import eht_couplings_for_crystal
    crys = read_cif(cif)
    mols = find_molecules(crys)
    res, coup = eht_couplings_for_crystal(crys, mols, cutoff, frontier="auto")
    k = ES.parse(eht_scale)
    ens = CD.ensemble_couplings(cif, cutoff, min_minor, frontier="auto", crys=crys, mols=mols)
    src = coup
    if ens:
        src = {gid: dict(r) for gid, r in ens["groups"].items()}
        for row in src.values():
            for c in ("hole", "electron"):
                f = ES.factor(k, c, row["weights"][c], row["d_min"]) if "model" in k else k[c]
                for key in (c, c + "_rms", c + "_sd", c + "_main"):
                    row[key] *= f
    else:
        ES.apply(src, k)
    chk = res["frontier_check"]
    out = {"cif": str(cif), "spacegroup": crys["spacegroup"], "Z": len(mols), "n_atoms": len(mols[0]["symbols"]),
           "warnings": list(crys["warnings"]) + res.get("frontier_notes", []),
           "disorder_info": crys.get("disorder_info", []), "frontier": chk, "eht_scale": ES.label(k),
           "D_eff": {c: d_eff(src, c) for c in ("hole", "electron")}, "advice": [],
           "groups": {str(g): {kk: v for kk, v in r.items() if kk != "weights"} for g, r in src.items()}}
    if ens:
        out["variants"] = ens["variants"]
        out["disorder_summary"] = CD.summary({"groups": src})
        out["warnings"] += ens["warnings"]
    for c, lab in (("hole", "HOMO"), ("electron", "LUMO")):
        if chk[c]["lone_pair"]:
            out["advice"].append(A_LP.format(c=c, lab=lab))
        if len(chk[c]["set"]) > 1:
            out["advice"].append(A_DEG.format(c=c))
        if ens:
            sm = out["disorder_summary"][c]
            if sm["hop_ratio"] and abs(math.log(sm["hop_ratio"])) > math.log(1.15):
                out["advice"].append(A_DIS.format(r=sm["hop_ratio"], c=c))
            top = max(src.values(), key=lambda r: abs(r[c + "_rms"]))
            if top[c + "_rms"] > 1e-6 and abs(top[c]) < 0.3 * top[c + "_rms"]:
                out["advice"].append(A_DIS_SIGN.format(c=c))
        d = out["D_eff"][c]
        if d is not None and d < 2.6:
            out["advice"].append(A_1D.format(c=c, d=d))
    return out, res


def export_calib(cif, res, coup, outdir, n_top=4, method="B3LYP", basis="6-31G(d)", nproc=8, mem="8GB"):
    """Gaussian dimer-projection jobs of the n_top strongest dimer groups (by max(|J_h|, |J_e|)) of one crystal, and
    a manifest calib.json for eht-scale-fit."""
    from .gaussian_io import write_xyz
    from .transfer_integral import generate_ti_inputs
    name = Path(cif).stem
    root = Path(outdir) / name
    root.mkdir(parents=True, exist_ok=True)
    a_atoms = [(s, *x) for s, x in res["atoms_a"]]
    order = sorted(res["groups"], key=lambda g: -max(abs(coup[g["id"]]["hole"]), abs(coup[g["id"]]["electron"])))
    man = {"kind": "mobilis-calib-dimers", "name": name, "cif": str(cif), "n_atoms_A": len(a_atoms), "dimers": []}
    for g in order[:n_top]:
        d = g["members"][0]
        b_atoms = [(s, *x) for s, x in d["atoms_b"]]
        stem = f"G{g['id']}"
        write_xyz(root / f"{stem}.xyz", a_atoms + b_atoms, f"{name} dimer group {g['id']} nA={len(a_atoms)}")
        generate_ti_inputs(root, dimer=root / f"{stem}.xyz", n_a=len(a_atoms), name=stem, method=method, basis=basis,
                           nproc=nproc, mem=mem)
        man["dimers"].append({"group": g["id"], "xyz": f"{stem}.xyz", "r_centroid": d["r_centroid"],
                              "J_eht_hole_raw": coup[g["id"]]["hole"], "J_eht_electron_raw": coup[g["id"]]["electron"]})
    lines = ["#!/bin/bash", f"# {name}: all calibration dimers (then: eht-scale-fit <folder>)"]
    for d in man["dimers"]:
        st = Path(d["xyz"]).stem
        for s_ in ("A", "B", "AB"):
            lines += [f"g16 < {st}_{s_}.gjf > {st}_{s_}.log", f"formchk {st}_{s_}.chk {st}_{s_}.fchk"]
    (root / "run_ti.sh").write_text("\n".join(lines) + "\n")
    (root / "calib.json").write_text(json.dumps(man, indent=1), encoding="utf-8")
    return root, len(man["dimers"])


def _cifs(path):
    p = Path(path)
    return sorted(glob.glob(str(p / "*.cif"))) if p.is_dir() else [str(p)]


def cmd_cif_audit(a):
    files = _cifs(a.cif)
    if not files:
        raise SystemExit(f"{a.cif}: no CIF files")
    reports, rows = [], []
    for f in files:
        try:
            rep, res = audit(f, a.cutoff, a.eht_scale, a.min_minor)
        except Exception as e:  # noqa: BLE001 — one bad CIF must not stop a folder
            print(f"\n{f}: failed — {e}")
            continue
        reports.append(rep)
        print(_t(T_FILE).format(f=os.path.basename(f), sg=rep["spacegroup"] or "?", z=rep["Z"], n=rep["n_atoms"]))
        if rep.get("variants"):
            print(_t(T_DIS).format(k=len(rep["variants"]), v=", ".join(f"{v['label']} {v['p']:.2f}"
                                                                         for v in rep["variants"])))
            for c in ("hole", "electron"):
                for g, r in sorted(rep["groups"].items(), key=lambda kv: -abs(kv[1][c + "_rms"]))[:3]:
                    print(_t(T_DIS_ROW).format(g=int(g), r=r["r_centroid"], c=c, a=r[c + "_main"], b=r[c],
                                               d=r[c + "_rms"], s=r[c + "_sd"]))
                sm = rep["disorder_summary"][c]
                print(_t(T_DIS_SUM).format(c=c, r=sm["hop_ratio"] or 0, s=sm["max_rel_sd"]))
        else:
            print(_t(T_DIS_NONE).format(m=a.min_minor))
        for c, lab in (("hole", "HOMO"), ("electron", "LUMO")):
            ch = rep["frontier"][c]
            w = ", ".join(f"{k} {v:.2f}" for k, v in sorted(ch["weights"].items(), key=lambda kv: -kv[1])[:4])
            print(_t(T_FR).format(c=c, lab=lab, p=ch["pi_char"], lp=_t(T_LP) if ch["lone_pair"] else "",
                                  sh=f"{ch['shift']:+d}" if ch["shift"] else "", n=len(ch["set"]),
                                  g=_f(ch["gap_eV"]), w=w))
        print(_t(T_DEFF).format(h=_f(rep["D_eff"]["hole"], "{:.1f}"), e=_f(rep["D_eff"]["electron"], "{:.1f}")))
        for w in rep["warnings"]:
            print("  [warning] " + _t(w))
        for adv in rep["advice"]:
            print(_t(T_ADV).format(a=_t(adv)))
        if a.export_calib:
            d, n = export_calib(f, res, _raw(res), a.export_calib, a.n_top, a.method, a.basis)
            print(_t(T_EXPORT).format(n=n, d=d, root=a.export_calib))
        for c in ("hole", "electron"):
            ch = rep["frontier"][c]
            rows.append({"cif": os.path.basename(f), "carrier": c, "spacegroup": rep["spacegroup"], "Z": rep["Z"],
                         "n_variants": len(rep.get("variants", [])) or 1,
                         "hop_ratio": (rep.get("disorder_summary", {}).get(c, {}).get("hop_ratio")),
                         "pi_character": ch["pi_char"], "lone_pair": ch["lone_pair"], "pi_shift": ch["shift"],
                         "n_orb": len(ch["set"]), "gap_next_pi_eV": ch["gap_eV"], "D_eff": rep["D_eff"][c],
                         "n_advice": len(rep["advice"])})
    stem = a.out or ("cif_audit" if len(files) > 1 else Path(files[0]).stem + "_audit")
    Path(stem + ".json").write_text(json.dumps(reports, indent=1, ensure_ascii=False, default=float), encoding="utf-8")
    with open(stem + ".csv", "w", newline="", encoding="utf-8") as fh:
        cols = ["cif", "carrier", "spacegroup", "Z", "n_variants", "hop_ratio", "pi_character", "lone_pair",
                "pi_shift", "n_orb", "gap_next_pi_eV", "D_eff", "n_advice"]
        w = csv.DictWriter(fh, cols)
        w.writeheader()
        for r in rows:
            w.writerow({k: ("" if r[k] is None else (f"{r[k]:.4g}" if isinstance(r[k], float) else r[k])) for k in cols})
    print(_t(T_OUT).format(a=stem + ".csv", b=stem + ".json"))


def _raw(res):
    """unscaled frontier-checked couplings of res (recomputed: the audit report holds scaled values)."""
    from .workflow import _frontier_couplings
    a_atoms = [(s, *x) for s, x in res["atoms_a"]]
    return _frontier_couplings(res, a_atoms, "auto")


# ----------------------------------------------------------------------------------------------
# eht-scale-fit
# ----------------------------------------------------------------------------------------------
T_FIT_N = "{n} dimers with DFT couplings ({m} crystals / molecules)"
T_FIT_MISS = "  {d}: no DFT result ({e})"
T_FIT_C = "  {c:<8s} n {n:<3d} a0 {a0:+.3f} (k = {k:.2f})  b {b:+.3f} /Å  {els}"
T_FIT_CV = "           leave-one-crystal-out error factor: adaptive {f1}  vs one constant {f0}"
T_FIT_OUT = "model written: {p} (use --eht-scale {p} in crystal-bench, cif-audit, tlt, kmc)"


def _collect(folder, degeneracy=0.1):
    """Rows for ehtscale.fit from calib.json manifests (cif-audit --export-calib) with finished Gaussian jobs."""
    from .eht import auto_couplings
    from .gaussian_io import read_geometry
    from .transfer_integral import calc_transfer_integrals
    from .workflow import _dmin
    rows, miss = [], []
    for man in sorted(glob.glob(os.path.join(folder, "**", "calib.json"), recursive=True)):
        m = json.loads(Path(man).read_text(encoding="utf-8"))
        root = Path(man).parent
        for d in m["dimers"]:
            stem = Path(d["xyz"]).stem
            f = {s: next((p for p in (root / f"{stem}_{s}.fchk", root / f"{stem}_{s}.fch") if p.exists()), None)
                 for s in ("A", "B", "AB")}
            if not all(f.values()):
                miss.append((f"{m['name']} {stem}", "fchk missing"))
                continue
            try:
                r = calc_transfer_integrals(f["A"], f["B"], f["AB"], degeneracy=degeneracy)["results"]
            except Exception as e:  # noqa: BLE001
                miss.append((f"{m['name']} {stem}", str(e)))
                continue
            at = read_geometry(root / d["xyz"])
            A, B = at[:m["n_atoms_A"]], at[m["n_atoms_A"]:]
            e = auto_couplings(A, B, mode="auto")
            for c, lab in (("hole", "HOMO"), ("electron", "LUMO")):
                jd = r[lab].get("J_deg_meV") if e[c + "_n_orb"] > 1 else None
                rows.append({"name": m["name"], "carrier": c, "J_eht": e[c],
                             "J_dft": jd if jd is not None else r[lab]["J_eff_meV"],
                             "weights": e["check"][c]["weights"], "d_min": _dmin(A, B), "dimer": f"{m['name']} {stem}"})
    return rows, miss


def _from_table(path):
    """CSV: name, xyz, n_a, J_hole, J_electron (DFT, meV) → rows for ehtscale.fit."""
    from .eht import auto_couplings
    from .gaussian_io import read_geometry
    from .workflow import _dmin
    rows = []
    base = Path(path).parent
    for r in csv.DictReader(open(path, newline="", encoding="utf-8-sig")):
        p = Path(r["xyz"])
        at = read_geometry(p if p.is_absolute() else base / p)
        n = int(r["n_a"])
        A, B = at[:n], at[n:]
        e = auto_couplings(A, B, mode="auto")
        for c in ("hole", "electron"):
            v = (r.get("J_" + c) or "").strip()
            if v:
                rows.append({"name": r.get("name") or p.stem, "carrier": c, "J_eht": e[c], "J_dft": float(v),
                             "weights": e["check"][c]["weights"], "d_min": _dmin(A, B), "dimer": str(p)})
    return rows


def cmd_eht_scale_fit(a):
    from . import ehtscale as ES
    rows, miss = [], []
    if a.folder:
        r_, miss = _collect(a.folder)
        rows += r_
    if a.table:
        rows += _from_table(a.table)
    if a.builtin:
        rows += builtin_rows()
    for d, e in miss:
        print(_t(T_FIT_MISS).format(d=d, e=e))
    if not rows:
        raise SystemExit("eht-scale-fit: no dimers with DFT couplings (give a folder of cif-audit --export-calib "
                         "jobs, --table or --builtin)")
    print(_t(T_FIT_N).format(n=len({r['dimer'] for r in rows}), m=len({r['name'] for r in rows})))
    m = ES.fit(rows, ridge=a.ridge, use_distance=not a.no_distance)
    m["name"] = a.name or "eht-scale-fit"
    for c in ("hole", "electron"):
        p, cv = m["carriers"][c], m["cv"][c]
        els = ", ".join(f"{k} {v:+.2f}" for k, v in p["a"].items()) or "no heteroatom terms"
        print(_t(T_FIT_C).format(c=c, n=cv.get("n", 0), a0=p["a0"], k=math.exp(p["a0"]), b=p["b"], els=els))
        if cv.get("factor_cv_group"):
            print(_t(T_FIT_CV).format(f1=_f(cv["factor_cv_group"]), f0=_f(cv["factor_cv_constant"])))
    out = a.out or "eht_scale_model.json"
    Path(out).write_text(json.dumps(m, indent=1), encoding="utf-8")
    print(_t(T_FIT_OUT).format(p=out))


def builtin_rows():
    """The four-hydrocarbon benchmark (examples/test_run/benchmark) as rows for ehtscale.fit."""
    from .crystal import find_molecules, read_cif
    from .workflow import eht_couplings_for_crystal
    base = Path(__file__).resolve().parent.parent / "examples" / "test_run" / "benchmark"
    rows = []
    for mol in ("naphthalene", "anthracene", "perylene", "phenanthrene"):
        dft = {}
        for car in ("hole", "electron"):
            f = base / "3 transferintegrals" / f"{mol}_mobility_{car}.json"
            if not f.exists():
                return rows
            for p in json.loads(f.read_text())[0]["pathways"]:
                dft.setdefault(int(p["name"].split("-")[0][1:]), {})[car] = p["J_meV"]
        crys = read_cif(base / "1 structure" / f"{mol}.cif")
        _, coup = eht_couplings_for_crystal(crys, find_molecules(crys), 4.0, frontier="auto")
        for gid, c in coup.items():
            for car in ("hole", "electron"):
                if car in dft.get(gid, {}):
                    rows.append({"name": mol, "carrier": car, "J_eht": c[car], "J_dft": dft[gid][car],
                                 "weights": c["weights"][car], "d_min": c["d_min"], "dimer": f"{mol} G{gid}"})
    return rows


def add_parsers(sub):
    p = sub.add_parser("cif-audit", help="Crystal structure check before a mobility calculation: disorder variants "
                       "as a dimer ensemble (⟨J⟩, √⟨J²⟩, static spread), frontier orbitals (lone-pair σ HOMO/LUMO, "
                       "near-degenerate π orbitals, element weights), effective number of coupled neighbours D_eff, "
                       "advice; optional Gaussian jobs of the strongest dimers for eht-scale-fit")
    p.add_argument("cif", help="CIF file or folder of CIF files")
    p.add_argument("--cutoff", type=float, default=4.0, help="neighbour search cutoff (Å)")
    p.add_argument("--eht-scale", default="bench", help="scale of the built-in EHT couplings (default bench)")
    p.add_argument("--min-minor", type=float, default=0.10, help="smallest occupancy of a minor disorder component "
                   "that enters the ensemble")
    p.add_argument("--export-calib", default="", help="folder for Gaussian dimer-projection jobs of the strongest "
                   "dimers (one subfolder per crystal with calib.json) — input of eht-scale-fit")
    p.add_argument("--n-top", type=int, default=4, help="with --export-calib: dimers per crystal")
    p.add_argument("--method", default="B3LYP", help="with --export-calib: DFT functional")
    p.add_argument("--basis", default="6-31G(d)", help="with --export-calib: basis set")
    p.add_argument("--out", default="", help="prefix of the outputs (default <name>_audit or cif_audit)")
    p.set_defaults(func=cmd_cif_audit)

    p = sub.add_parser("eht-scale-fit", help="Fit the adaptive EHT scale ln(J_DFT/J_EHT) = a0 + Σ a_E ρ_E + "
                       "b (d_min − 3.6 Å) to DFT dimer couplings (element weights ρ_E of the frontier π orbital, "
                       "shortest contact d_min), leave-one-crystal-out error against one constant factor")
    p.add_argument("folder", nargs="?", default="", help="folder of cif-audit --export-calib jobs with finished "
                   "Gaussian fchk files")
    p.add_argument("--table", default="", help="CSV: name, xyz (dimer, A first), n_a, J_hole, J_electron (DFT, meV)")
    p.add_argument("--builtin", action="store_true", help="add the four-hydrocarbon benchmark of the program paper")
    p.add_argument("--ridge", type=float, default=1.0, help="ridge pull of the element coefficients towards 0")
    p.add_argument("--no-distance", action="store_true", help="no contact-distance term (b = 0)")
    p.add_argument("--name", default="", help="name stored in the model")
    p.add_argument("--out", default="", help="model JSON (default eht_scale_model.json)")
    p.set_defaults(func=cmd_eht_scale_fit)
