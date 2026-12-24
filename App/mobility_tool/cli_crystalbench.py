# -*- coding: utf-8 -*-
"""crystal-bench (v2.8): molecular-crystal mobility benchmark, CIF folder → calculated vs measured → ml-calib."""
import csv
import json
import math
import os
from pathlib import Path

from .i18n import tr_cli as _t

T_REF_HEAD = "built-in measured mobilities ({n} rows; level A = read in the paper, B = quoted or best device):"
T_REF_ROW = "  {name:<16s} {car:<8s} {mu:>7s} {sd:>6s} {kind:<5s} {lev:<4s} {role:<10s} {src}"
T_CHECK = "download checklist written: {p} (save each structure as <name>.cif in one folder)"
T_NOCIF = "{d}: no CIF files"
T_NOMATCH = "  {f}: not in the reference set (computed and listed as a prediction; add it with --exp)"
T_CRYS = "  {name:<16s} {car:<8s} plane {pl}  σ/J {sig} ({how})  TLT {tlt:>8s}  hop {hop:>8s}  2J/λ {r:>5s}  exp {exp:>7s}"
T_CRYS2 = "      D_eff {d}  family {g}  disorder {dis}  frontier {fr}"
T_WARN = "      [warning] {w}"
T_DFT = "      DFT couplings: {n} group(s) replaced, coverage of ΣJ²r² {c:.0%}; largest change {g}: {a:.1f} → {b:.1f} meV"
T_DFT_NONE = "  note: {p} has no couplings for {n} ({car}): EHT couplings kept"
T_FAIL = "  {f}: failed — {e}"
T_NOLAM = "  note: no reorganization energy for {n}: hopping branch skipped (give --lambda-dir, --lambda-table or --lam)"
T_SUM_HEAD = "\nagreement with experiment, {role} ({n} values; log10 errors):"
T_SUM_ROW = "  {k:<10s} n={n:<3d} error factor {f:6.2f}  bias {b:+.2f}  within ×3 {w:4.0%}"
T_CALIB = "\nml-calib on {n} calibration values (core set, level A averages and ranges{x}):"
T_CALIB_FEW = "\nonly {n} calibration value(s): ml-calib needs at least 2 (add structures or --include-b / --include-max)"
T_WRITTEN = "\noutputs: {a}, {b}"
X_B = ", level B included"
X_MAX = ", best-device values included"
X_CROSS = ", cross-check crystals included"
ROLE_NAMES = {"core": "core set", "crosscheck": "cross-check (earlier papers)"}


def _f(v, fmt="{:.3g}"):
    return "—" if v is None or (isinstance(v, float) and not math.isfinite(v)) else fmt.format(v)


def _planes(s):
    out = {}
    for part in (s or "").replace(";", ",").split(","):
        if "=" in part:
            k, v = part.split("=", 1)
            out[k.strip()] = v.strip().lower()
    return out


def cmd_crystal_bench(a):
    from . import crystalbench as CB
    refs = CB.reference(a.exp or None)
    if a.list or not a.folder:
        print(_t(T_REF_HEAD).format(n=len(refs)))
        for r in refs:
            print(_t(T_REF_ROW).format(name=r["name"], car=r["carrier"], mu=_f(r["mu_exp"]), sd=_f(r["mu_exp_sd"]),
                                       kind=r["kind"], lev=r["level"], role=r.get("role", "core"),
                                       src=r["source"]))
        if a.checklist:
            with open(a.checklist, "w", newline="", encoding="utf-8") as fh:
                w = csv.DictWriter(fh, ["name", "role", "carrier", "file_name", "structure", "source"])
                w.writeheader()
                w.writerows(CB.checklist_rows(refs))
            print(_t(T_CHECK).format(p=a.checklist))
        return
    cifs = CB.match_cifs(a.folder, refs)
    if not cifs:
        raise SystemExit(_t(T_NOCIF).format(d=a.folder))
    planes = _planes(a.planes)
    carriers = ("hole", "electron") if a.carrier == "both" else ((a.carrier,) if a.carrier != "auto" else None)
    rows, detail = [], []
    try:
        dft = CB.read_j_table(a.dft_j) if a.dft_j else {}
    except (OSError, ValueError) as e:
        raise SystemExit(f"--dft-j: {e}")
    for path, rs in cifs.items():
        stem = os.path.splitext(os.path.basename(path))[0]
        if not rs:
            print(_t(T_NOMATCH).format(f=os.path.basename(path)))
            rs = [{"name": stem, "carrier": c, "mu_exp": None, "level": "", "kind": "", "direction": "max",
                   "source": ""} for c in (carriers or ("hole",))]
        elif carriers:
            have = {r["carrier"] for r in rs}
            rs = [r for r in rs if r["carrier"] in carriers] + [
                {"name": rs[0]["name"], "carrier": c, "mu_exp": None, "level": "", "kind": "", "direction": "max",
                 "source": ""} for c in carriers if c not in have]
        lam = CB.read_lambda(stem, a.lambda_dir or None, a.lambda_table or None, a.lam)
        for ref in rs:
            car = ref["carrier"]
            if car not in lam:
                print(_t(T_NOLAM).format(n=f"{stem} ({car})"))
            dj = dft.get(CB.norm(stem)) or dft.get(CB.norm(ref["name"])) or {}
            if dft and not any(car in v for v in dj.values()):
                print(_t(T_DFT_NONE).format(p=os.path.basename(a.dft_j), n=stem, car=car))
                dj = {}
            try:
                c = CB.compute(path, car, lam.get(car), T=a.temp, cutoff=a.cutoff, eht_scale=a.eht_scale,
                               sigma=a.sigma, htau_meV=a.htau, n_real=a.realizations, use_adp=not a.no_adp,
                               plane=planes.get(stem) or planes.get(ref["name"]), frontier=a.frontier,
                               disorder=a.disorder, min_minor=a.min_minor, dft_j=dj or None)
            except Exception as e:                                    # one bad CIF must not stop the benchmark
                print(_t(T_FAIL).format(f=os.path.basename(path), e=e))
                continue
            row = CB.table_row(ref, c)
            print(_t(T_CRYS).format(name=ref["name"], car=car, pl=c["plane"], sig=_f(c.get("sigma_over_J"), "{:.2f}"),
                                    how=c["sigma_source"], tlt=_f(row["mu_tlt"]), hop=_f(row["mu_hop"]),
                                    r=_f(row["j_over_lambda"], "{:.2f}"), exp=_f(ref.get("mu_exp"))))
            print(_t(T_CRYS2).format(d=_f(c.get("D_eff"), "{:.1f}"), g=row["group"], dis=c.get("disorder", "major"),
                                     fr=c.get("frontier", "plain")))
            rp = c.get("dft_couplings")
            if rp and rp["replaced"]:
                m = max(rp["replaced"], key=lambda x: abs(abs(x["J_eht_meV"]) - x["J_dft_meV"]))
                print(_t(T_DFT).format(n=len(rp["replaced"]), c=rp["coverage"], g=f"G{m['group']}",
                                       a=abs(m["J_eht_meV"]), b=m["J_dft_meV"]))
            for w in c["warnings"]:
                print(_t(T_WARN).format(w=_t(w)))
            rows.append((ref, row))
            detail.append({"cif": path, "reference": ref, "calc": c})
    stem = a.out or "crystal_bench"
    full = [r for _, r in rows]
    CB.write_table(full, stem + "_all.csv")
    st = {}
    for role in ("core", "crosscheck"):
        s_ = CB.summary(full, (role,))
        if s_:
            st[role] = s_
            print(_t(T_SUM_HEAD).format(role=_t(ROLE_NAMES[role]), n=max(v["n"] for v in s_.values())))
            for k, v in s_.items():
                print(_t(T_SUM_ROW).format(k=k, n=v["n"], f=v["factor"], b=v["bias_log"], w=v["within3"]))
    calib = []
    for ref, r in rows:
        r = dict(r)
        if CB.usable(ref, a.include_b, a.include_max, a.include_crosscheck):
            r["mu_exp_sd"] = CB.exp_sd_for_calib(r)
        else:
            r["mu_exp"], r["mu_exp_sd"] = None, None
        calib.append(r)
    CB.write_table(calib, stem + "_calib.csv")
    n_cal = sum(1 for r in calib if r.get("mu_exp"))
    rep = {"summary": st, "crystals": detail, "n_calibration": n_cal, "settings": {
        "T": a.temp, "cutoff": a.cutoff, "eht_scale": a.eht_scale, "htau_meV": a.htau, "sigma": a.sigma,
        "include_b": a.include_b, "include_max": a.include_max, "include_crosscheck": a.include_crosscheck,
        "frontier": a.frontier, "disorder": a.disorder, "min_minor": a.min_minor, "dft_j": a.dft_j or None, "cv": a.cv}}
    if n_cal >= 2 and not a.no_calib:
        x = (_t(X_B) if a.include_b else "") + (_t(X_MAX) if a.include_max else "") + \
            (_t(X_CROSS) if a.include_crosscheck else "")
        print(_t(T_CALIB).format(n=n_cal, x=x))
        from .cli_mlcalib import cmd_ml_calib
        import argparse
        cmd_ml_calib(argparse.Namespace(table=stem + "_calib.csv", apply="", features="", models="",
                                        baseline="auto", coverage=a.coverage, out=stem + "_mlcalib",
                                        cv=a.cv, monotone=a.monotone))
        rep["mlcalib"] = stem + "_mlcalib.json"
    elif not a.no_calib:
        print(_t(T_CALIB_FEW).format(n=n_cal))
    Path(stem + ".json").write_text(json.dumps(rep, indent=1, ensure_ascii=False, default=float), encoding="utf-8")
    print(_t(T_WRITTEN).format(a=stem + "_all.csv", b=stem + ".json"))


def add_parsers(sub):
    p = sub.add_parser("crystal-bench", help="Molecular-crystal mobility benchmark: a folder of CIF files → built-in "
                       "EHT couplings, dynamic disorder from the measured displacement parameters, transient-"
                       "localization and hopping mobilities → table against the built-in measured values → ml-calib")
    p.add_argument("folder", nargs="?", default="", help="folder with one <name>.cif per crystal (names as in --list)")
    p.add_argument("--list", action="store_true", help="print the built-in measured values with sources")
    p.add_argument("--checklist", default="", help="with --list: write the structure download checklist (CSV)")
    p.add_argument("--exp", default="", help="own measured values (CSV: name, carrier, mu_exp, mu_exp_sd, kind, "
                   "direction, method, T_K, source, level) replacing or adding to the built-in ones")
    p.add_argument("--carrier", choices=["auto", "hole", "electron", "both"], default="auto",
                   help="auto = the carriers measured in the reference set")
    p.add_argument("--lambda-dir", default="", help="folder of <name>_lambda.json from the reorganization-energy step")
    p.add_argument("--lambda-table", default="", help="CSV name, lambda_hole, lambda_electron (eV)")
    p.add_argument("--lam", type=float, default=None, help="one reorganization energy (eV) for crystals without one")
    p.add_argument("--planes", default="", help="transport plane per crystal, e.g. 'naphthalene=ab,rubrene=bc' "
                   "(default: the plane with the strongest projected couplings)")
    p.add_argument("--temp", type=float, default=300.0, help="temperature (K)")
    p.add_argument("--cutoff", type=float, default=4.0, help="neighbour search cutoff (Å)")
    p.add_argument("--eht-scale", default="bench", help="scale of the built-in EHT couplings (default bench)")
    p.add_argument("--dft-j", default="", help="CSV of DFT couplings (name, xyz or group, J_hole, J_electron in meV; "
                   "the table read by eht-scale-fit) that replace the EHT couplings of these dimers; the others stay "
                   "scaled EHT values")
    p.add_argument("--sigma", type=float, default=None, help="one σ_J/|J| for all crystals instead of the ADP value")
    p.add_argument("--no-adp", action="store_true", help="do not use displacement parameters (σ_J/J = 0.3)")
    p.add_argument("--htau", type=float, default=5.0, help="ħ/τ of the transient-localization model (meV)")
    p.add_argument("--realizations", type=int, default=8, help="disorder realizations per TLT run")
    p.add_argument("--include-b", action="store_true", help="also calibrate on level-B values")
    p.add_argument("--include-max", action="store_true", help="also calibrate on best-device values (×1.8 spread)")
    p.add_argument("--include-crosscheck", action="store_true", help="also calibrate on the cross-check crystals "
                   "of earlier papers")
    p.add_argument("--frontier", choices=["auto", "pi", "plain"], default="auto", help="frontier orbitals: auto = "
                   "check every molecule (a lone-pair σ HOMO/LUMO is replaced by the π orbital, near-degenerate π "
                   "orbitals give an effective coupling), pi = π orbitals only, plain = HOMO/LUMO as before v2.14")
    p.add_argument("--disorder", choices=["auto", "major"], default="auto", help="disordered CIFs: auto = ensemble "
                   "of the disorder variants (hopping ⟨J²⟩, static spread added to the TLT disorder), major = main "
                   "component only (as before v2.14)")
    p.add_argument("--min-minor", type=float, default=0.10, help="smallest occupancy of a minor disorder component "
                   "that enters the ensemble (default 0.10)")
    p.add_argument("--cv", choices=["group", "loo"], default="group", help="cross-validation of the ml-calib step: "
                   "group = leave one family (BQQDI, ADT, BTBT …) out (default), loo = leave one crystal out")
    p.add_argument("--monotone", default="", help="sign constraints of the ml-calib ridge model, e.g. 'D_eff:+'")
    p.add_argument("--coverage", type=float, default=0.8, help="nominal coverage of the prediction intervals")
    p.add_argument("--no-calib", action="store_true", help="only the table, no ml-calib step")
    p.add_argument("--out", default="", help="prefix of the outputs (default crystal_bench)")
    p.set_defaults(func=cmd_crystal_bench)
