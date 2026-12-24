# -*- coding: utf-8 -*-
"""Command-line front ends of 1.71 (descriptors and benchmarks from the literature workflow of amorphous OLED
materials): tg-fit, tg-calib, order, order-model, multipole, film-dipoles, ct-number, fmo-ratio, screen, bench-ref;
1.83: torsion-gen, torsion-fit; 1.85: ff-charges, cg-map, cg-bonded, cg-ibi; 1.87: cg-speedup, cg-backmap, gsp, tsl; 1.89: cg-lj; 1.96: ff-build."""
import json
import os

import numpy as np


def _dump(obj, path):
    def conv(o):
        if isinstance(o, np.ndarray):
            return o.tolist()
        if isinstance(o, (np.floating, np.integer)):
            return o.item()
        if isinstance(o, np.bool_):
            return bool(o)
        raise TypeError(type(o))
    with open(path, "w", encoding="utf-8") as fh:
        json.dump(obj, fh, indent=1, default=conv)
    return path


def _fmt_sd(x):
    return "" if x is None else f" ± {x:.0f}"


# ------------------------------------------------------------------------------------------------ tg-fit
def cmd_tg_fit(a):
    from . import tgfit as TG
    T, r = TG.read_rho_T(a.data, a.bin)
    raw = os.path.join(os.path.dirname(os.path.abspath(a.data)), TG.RAW_XVG)
    if a.data.lower().endswith(".json") and os.path.exists(raw):
        print(f"ρ(T) from {TG.RAW_XVG} next to {os.path.basename(a.data)} (unbinned cooling curve, "
              f"{a.bin or TG.RAW_BIN_K:g} K bins)")
    windows = [float(x) for x in a.window.replace(",", " ").split()]
    res = TG.analyse(T, r, windows, a.bootstrap, a.seed)
    res["file"] = a.data
    res["preferred"] = a.prefer
    print(f"{a.data}: {len(T)} points, T = {T.min():.0f}–{T.max():.0f} K")
    labels = {"two-line": "two-line fit (bulk-run)", "r2": "R²–T hill tops (Lin 2021)",
              "hyperbola": "hyperbola (Patrone 2016)"}
    for k in ("two-line", "r2", "hyperbola"):
        f = res["methods"].get(k)
        if f is None:
            note = res.get("notes", {}).get(k)
            print(f"  {labels[k]:<30s} no fit" + (f": {note}" if note else ""))
            continue
        extra = ""
        if k == "r2":
            if f.get("window_requested_K"):
                print(f"  note: window {f['window_requested_K']:.0f} K leaves too few windows in "
                      f"{T.min():.0f}–{T.max():.0f} K; R²–T uses {f['window_K']:.0f} K")
            extra = (f"  (window {f['window_K']:.0f} K; glass {f['glass_range_K'][0]:.0f}–{f['glass_range_K'][1]:.0f} K, "
                     f"melt {f['melt_range_K'][0]:.0f}–{f['melt_range_K'][1]:.0f} K)")
        elif k == "hyperbola":
            extra = f"  (transition width {f['width_K']:.0f} K)"
        print(f"  {labels[k]:<30s} Tg = {f['Tg_K']:.0f}{_fmt_sd(f.get('Tg_sd_K'))} K"
              f" = {f['Tg_K'] - 273.15:.0f} °C{extra}")
    if len(res["r2_scan"]) > 1:
        print("  R²–T method against the window a:")
        for s in res["r2_scan"]:
            v = s["fit"]["Tg_K"] if s["fit"] else None
            print(f"    a = {s['window_K']:5.0f} K   Tg = " + ("—" if v is None else f"{v:.0f} K"))
    vals = [f["Tg_K"] for f in res["methods"].values() if f]
    if len(vals) > 1:
        print(f"  spread between the methods: {max(vals) - min(vals):.0f} K")
    print("[note] MD cooling (~100 K/ns) is 10⁹–10¹¹ times faster than DSC: computed Tg are too high; calibrate with "
          "tg-calib on compounds with measured Tg")
    out = a.out or os.path.splitext(a.data)[0] + "_tg"
    _dump(res, out + ".json")
    TG.figure(T, r, res, out + ".png")
    print(f"Written: {out}.json, {out}.png")


def cmd_tg_calib(a):
    from . import tgfit as TG
    pairs = TG.read_pairs(a.ref, a.table)
    cal = TG.calibrate(pairs)
    print(f"Tg calibration on {cal['n']} compounds: Tg_exp = {cal['a']:.1f} + {cal['b']:.3f} × Tg_MD (K)")
    print(f"  mean offset MD − exp {cal['mean_offset_K']:+.0f} K; MAE uncalibrated {cal['MAE_raw_K']:.0f} K, "
          f"after fit {cal['MAE_fit_K']:.0f} K, leave-one-out {cal['LOO_MAE_K']:.0f} K")
    if cal["spearman"] is not None:
        print(f"  Spearman ρ = {cal['spearman']:.2f}" + ("" if cal["R2"] is None else f", R² = {cal['R2']:.2f}"))
    for r in cal["rows"]:
        print(f"    {r['name']:<16s} MD {r['Tg_sim_K']:6.0f}  exp {r['Tg_exp_K']:6.0f}  calibrated {r['Tg_cal_K']:6.0f}"
              f"  LOO error {r['LOO_error_K']:+5.0f} K")
    if a.predict:
        for v in a.predict:
            x = float(v[:-1]) + 273.15 if v.upper().endswith("C") else float(v)
            y = cal["a"] + cal["b"] * x
            print(f"  prediction: Tg_MD {x:.0f} K → Tg {y:.0f} ± {cal['LOO_MAE_K']:.0f} K ({y - 273.15:.0f} °C)")
    out = a.out or "tg_calib"
    _dump(cal, out + ".json")
    TG.calib_figure(cal, out + ".png")
    print(f"Written: {out}.json, {out}.png")


# ------------------------------------------------------------------------------------------------ order
ORDER_KEYS = ("S_long", "S_short", "S_normal", "theta_long")


def _seed_inputs(paths):
    """Film files of the positional argument(s): files, globs, film or seeds directories."""
    from . import seedagg as SA
    films, missing = SA.expand(paths)
    for d in missing:
        print(f"[note] {d}: no finished film (backmap/relax.gro, backmap/backmap.gro or final_frames.gro), skipped")
    if not films:
        raise SystemExit("no film structure found in " + ", ".join(paths if isinstance(paths, list) else [paths]))
    return films


def cmd_order(a):
    from . import filmorder as FO
    from . import seedagg as SA
    frames = None
    if a.frames:
        frames = set(int(x) for x in a.frames.replace(",", " ").split())
    films = _seed_inputs(a.film)
    if len(films) > 1:
        per = []
        for lab, f in films:
            r = FO.film_order(f, a.resname, a.atoms, frames, a.trim_bottom, a.trim_top, a.slabs)
            r["film"], r["label"] = os.path.abspath(f), lab
            per.append(r)
            print(f"  {lab}: S_z(normal) {r['S_normal']:+.3f}, S(long) {r['S_long']:+.3f}, "
                  f"{r['n_molecules']} molecules × {r['n_frames']} frames")
        agg = SA.aggregate(per, ORDER_KEYS)
        print(f"{len(per)} films (seeds), mean ± standard deviation:")
        print(f"  S_z(normal)    = {SA.fmt(agg['S_normal'])}   (> 0: lying flat / face-on, < 0: standing / edge-on)")
        print(f"  S(long axis)   = {SA.fmt(agg['S_long'])}")
        res = {k: agg[k]["mean"] for k in ORDER_KEYS}
        res.update({k + "_sd": agg[k]["sd"] for k in ORDER_KEYS})
        res.update({"seeds": per, "aggregate": agg, "n_seeds": len(per), "resname": per[0]["resname"]})
        if a.T is not None:
            res["T"] = a.T
        out = a.out or (os.path.join(a.film[0], "order") if os.path.isdir(a.film[0])
                        else os.path.splitext(a.film[0])[0] + "_order")
        _dump(res, out + ".json")
        print(f"Written: {out}.json")
        return
    a.film = films[0][1]
    res = FO.film_order(a.film, a.resname, a.atoms, frames, a.trim_bottom, a.trim_top, a.slabs)
    print(f"{a.film}: residue {res['resname']}, {res['n_molecules']} molecules × {res['n_frames']} frames, "
          f"{res['n_used']} values used (axes from {res['atoms_used']} atoms)")
    print(f"  S(long axis)   = {res['S_long']:+.3f}   (−0.5: in the film plane, +1: along the normal)")
    print(f"  S(short axis)  = {res['S_short']:+.3f}")
    print(f"  S_z(normal)    = {res['S_normal']:+.3f}   (> 0: lying flat / face-on, < 0: standing / edge-on)")
    print(f"  ⟨sin²⟩ of the long axis = {res['theta_long']:.3f}")
    print(f"  extents L1, L2, L3 = {res['L_A'][0]:.1f}, {res['L_A'][1]:.1f}, {res['L_A'][2]:.1f} Å; L3/L2 = "
          f"{res['L3_over_L2']:.2f}")
    if not res["normal_well_defined"]:
        print("[note] the molecules are not flat (L3/L2 > 0.6): the plane normal is ill-defined, use S(long axis)")
    if res["profile"]:
        print("  depth profile (z of the centroids / Å):")
        for p in res["profile"]:
            print(f"    z = {p['z_A']:7.1f}  n = {p['n']:5d}  S(long) {p['S_long']:+.3f}  S_z(normal) {p['S_normal']:+.3f}")
    if a.T is not None:
        res["T"] = a.T
    out = a.out or os.path.splitext(a.film)[0] + "_order"
    _dump(res, out + ".json")
    print(f"Written: {out}.json")


def cmd_order_model(a):
    from . import filmorder as FO
    tab = FO.read_table(a.table)
    T, S = tab[:, 0], tab[:, 1]
    fit = FO.fit_rate_model(T, S, a.Sf, a.Su)
    print(f"Rate model S(T) = [S_f + η S_u]/(1 + η), η = A exp(−ΔU/kT), {fit['n']} temperatures:")
    print(f"  S_f = {fit['S_f']:+.3f}, S_u = {fit['S_u']:+.3f}, A = {fit['A']:.3g}, ΔU = {fit['dU_eV']:.3f} eV; "
          f"rms {fit['rms']:.3f}" + (f" (fixed: {', '.join(fit['fixed'])})" if fit["fixed"] else ""))
    rates = [float(x) for x in a.rate_factor.replace(",", " ").split()] if a.rate_factor else []
    if a.T_pred:
        Tp = [float(x) for x in a.T_pred.replace(",", " ").split()]
        for t in Tp:
            line = f"  T = {t:.0f} K: S = {float(FO.predict(fit, t)):+.3f}"
            for f in rates:
                line += f"; rate × {f:g}: {float(FO.predict(fit, t, f)):+.3f}"
            print(line)
    print("[note] S_f and S_u are taken as constants; near Tg the orientational distributions broaden (isotropic films), "
          "fit only temperatures well below Tg")
    out = a.out or os.path.splitext(a.table)[0] + "_ratemodel"
    _dump(fit, out + ".json")
    FO.model_figure(T, S, fit, out + ".png", rates)
    print(f"Written: {out}.json, {out}.png")


# ------------------------------------------------------------------------------------------------ multipole
def cmd_multipole(a):
    from . import multipole as MP
    rows = []
    for f in a.logs:
        r = MP.multipole_from_log(f, a.source)
        rows.append(r)
        print(f"{f} ({r['source']}): |μ| = {r['dipole_D']:.2f} D")
        if "theta_frame_DA" in r:
            print(f"  Θ (Buckingham, centre of mass) along long / short / normal axis: {r['theta_long_DA']:+.1f} / "
                  f"{r['theta_short_DA']:+.1f} / {r['theta_normal_DA']:+.1f} D·Å")
            print(f"  Θ_normal (Qπ) = {r['theta_normal_au']:+.1f} e·a0²; principal values "
                  + ", ".join(f"{x:+.1f}" for x in r["theta_principal_DA"])
                  + f" D·Å; largest component {r['angle_main_axis_normal_deg']:.0f}° from the plane normal")
            print(f"  Gaussian convention (traceless, without the factor 3/2): Θ_normal = "
                  f"{r['gaussian_traceless_normal_DA']:+.1f} D·Å")
        else:
            print("  no quadrupole in this output")
    out = a.out or "multipole"
    if len(rows) == 1:
        _dump(rows[0], out + ".json")
    else:
        for r in rows:
            base = os.path.splitext(os.path.basename(r["file"]))[0]
            _dump(r, os.path.join(os.path.dirname(out) or ".", base + "_multipole.json"))
        import csv
        with open(out + ".csv", "w", newline="", encoding="utf-8") as fh:
            w = csv.writer(fh)
            w.writerow(["file", "dipole_D", "theta_long_DA", "theta_short_DA", "theta_normal_DA", "theta_normal_au"])
            for r in rows:
                w.writerow([r["file"], r["dipole_D"], r.get("theta_long_DA", ""), r.get("theta_short_DA", ""),
                            r.get("theta_normal_DA", ""), r.get("theta_normal_au", "")])
    print(f"Written: {out}." + ("json" if len(rows) == 1 else "csv (and one JSON per molecule)"))


def cmd_film_dipoles(a):
    from . import multipole as MP
    frames = set(int(x) for x in a.frames.replace(",", " ").split()) if a.frames else None
    res = MP.film_dipoles(a.film, a.charges, a.resname, frames, a.gas)
    print(f"{a.film}: residue {res['resname']}, {res['n_values']} molecular dipoles ({res['n_frames']} frames); "
          f"sum of the charges {res['charge_sum']:+.3f} e")
    print(f"  |μ| mean {res['mean_D']:.2f} ± {res['sd_D']:.2f} D, median {res['median_D']:.2f} D, 10–90 % "
          f"{res['p10_D']:.2f}–{res['p90_D']:.2f} D" + (f"; gas phase {res['gas_D']:.2f} D" if "gas_D" in res else ""))
    print(f"  mean dipole component along z per molecule {res['net_dipole_per_molecule_z_D']:+.3f} D "
          "(orientation polarization of a deposited film)")
    if abs(res["charge_sum"]) > 0.01:
        print("[note] the charges do not sum to zero: the dipole depends on the origin (molecular centroid used)")
    out = a.out or os.path.splitext(a.film)[0] + "_dipoles"
    _dump(res, out + ".json")
    MP.dipole_figure(res, out + ".png")
    print(f"Written: {out}.json, {out}.png")


# ------------------------------------------------------------------------------------------------ ct-number
def cmd_ct_number(a):
    from . import ctnumber as CT
    from .orbcomp import parse_ranges
    states = None
    if a.states:
        states = set(i + 1 for i in parse_ranges(a.states, 10000))
    res = CT.analyse_states(a.fchk, a.log, a.frag, states)
    names = list(res["fragments"])
    print(f"{a.log}: fragments " + "; ".join(f"{n} ({len(v)} atoms)" for n, v in res["fragments"].items()))
    head = f"{'state':<6s}{'E/eV':>8s}{'f':>8s}{'CT':>7s}{'PR':>6s}  " + "  ".join(
        f"h:{n[:8]:<8s} e:{n[:8]:<8s}" for n in names)
    print(head)
    for r in res["states"]:
        print(f"{r['label']:<6s}{r['E_eV']:8.3f}{r['f']:8.4f}{r['CT']:7.3f}{r['PR']:6.2f}  " + "  ".join(
            f"{r['hole'][n]:10.3f} {r['electron'][n]:10.3f}" for n in names))
    s = CT.summary(res, a.tn_window, a.tn_dct)
    res["summary"] = s
    if "dEST_eV" in s:
        print(f"S1 {s['S1_eV']:.3f} eV (CT {s['CT_S1']:.2f}), T1 {s['T1_eV']:.3f} eV (CT {s['CT_T1']:.2f}), "
              f"ΔE_ST = {s['dEST_eV']:.3f} eV")
        if s["near_triplets"]:
            for t in s["near_triplets"]:
                print(f"  {t['label']}: |E − E(S1)| < {a.tn_window:g} eV, CT {t['CT']:.2f}, ΔCT = {t['dCT']:+.2f}")
        print(f"  near-degenerate triplet of different character (|ΔCT| > {a.tn_dct:g}): "
              + ("found" if s["tn_rule"] else "none"))
    elif "S1_eV" in s:
        print("[note] no triplets in this output: run TD(50-50) or TD(triplets) for ΔE_ST and the Tn rule")
    out = a.out or os.path.splitext(a.log)[0] + "_ct"
    _dump(res, out + ".json")
    print(f"Written: {out}.json")


def cmd_fmo_ratio(a):
    from . import ctnumber as CT
    r = CT.fmo_ratios(CT.frontier(a.donor), CT.frontier(a.acceptor))
    print(f"donor HOMO / LUMO {r['HOMO_D']:.2f} / {r['LUMO_D']:.2f} eV; acceptor HOMO / LUMO {r['HOMO_A']:.2f} / "
          f"{r['LUMO_A']:.2f} eV")
    print(f"  R_A = {r['R_A']:.2f}, R_D = {r['R_D']:.2f}: " +
          ("CT excitations favoured" if r["CT_favoured"] else
           "a local excitation competes (R < 1.2: locally excited T1 likely)"))
    if a.out:
        _dump(r, a.out)
        print(f"Written: {a.out}")


# ------------------------------------------------------------------------------------------------ screen
def cmd_screen(a):
    from . import screen as SC
    rows = {}
    if a.collect:
        for k, v in SC.collect(a.collect, a.name_regex).items():
            rows.setdefault(k, {}).update(v)
    for t in a.table:
        for k, v in SC.read_table(t).items():
            rows.setdefault(k, {}).update(v)
    if not rows:
        raise SystemExit("screen: no molecules (give --table and/or --collect)")
    rules = []
    for p in a.preset:
        if p not in SC.PRESETS:
            raise SystemExit(f"unknown preset {p} (known: {', '.join(SC.PRESETS)})")
        rules += SC.PRESETS[p]
    rules += a.rule
    parsed = [SC.parse_rule(r) for r in rules]
    for r in rows.values():
        SC.derive(r, a.el_shift, a.tn_window, a.tn_dct)
    res = SC.rank(SC.apply_rules(rows, parsed, a.strict), a.sort, a.descending)
    npass = sum(r["pass"] for r in res)
    print(f"{len(res)} molecules, {len(parsed)} rules: " + ", ".join(rules))
    print(f"  pass: {npass}")
    for r in res[:a.top]:
        v = r["values"]
        show = "  ".join(f"{k}={v[k]:.3g}" for k in ("ie", "ea", "s1", "dest", "el_nm", "dipole", "qpi")
                         if isinstance(v.get(k), float))
        flag = "PASS" if r["pass"] else "fail"
        print(f"  {flag}  {r['name']:<20s} {show}" + (f"   ✗ {'; '.join(r['failed'])}" if r["failed"] else "")
              + (f"   ? {', '.join(r['unknown'])}" if r["unknown"] else ""))
    if len(res) > a.top:
        print(f"  … {len(res) - a.top} more in the csv")
    out = a.out or "screen"
    SC.write_csv(res, out + ".csv")
    fig = SC.figure(res, out + ".png")
    print(f"Written: {out}.csv" + (f", {fig}" if fig else ""))


# ------------------------------------------------------------------------------------------------ bench-ref
def cmd_bench_ref(a):
    from . import benchref as BR
    if a.detail:
        rows = BR.detail(a.dataset)
        if not rows:
            raise SystemExit(f"{a.dataset}: this data set has no per-value sources (use --dataset exp4)")
        print(f"{a.dataset}: {BR.DATASETS[a.dataset]['ref']}")
        for r in rows:
            v = "—" if r["value"] is None else f"{r['value']:g}"
            if r["lo"] is not None and r["hi"] is not None and r["lo"] != r["hi"]:
                v += f" ({r['lo']:g}-{r['hi']:g})"
            print(f"  {r['name']:<5s} {r['quantity']:<17s} {v:<22s} {r['source']}")
        if a.write:
            import csv as _csv
            os.makedirs(a.write, exist_ok=True)
            p = os.path.join(a.write, f"ref_{a.dataset}_sources.csv")
            with open(p, "w", newline="", encoding="utf-8") as fh:
                w = _csv.DictWriter(fh, ["name", "quantity", "value", "lo", "hi", "source"])
                w.writeheader()
                w.writerows(rows)
            print(f"Written: {p}")
        if not a.results:
            return
    if a.list or not a.results:
        for k, d in BR.DATASETS.items():
            print(f"{k}: {d['ref']} — {len(d['names'])} compounds: {', '.join(d['names'])}")
            print(f"    quantities for --results: {', '.join(d['pairs'])}")
        if a.write:
            for k in BR.DATASETS:
                p = os.path.join(a.write, f"ref_{k}.csv")
                os.makedirs(a.write, exist_ok=True)
                BR.write_dataset(k, p)
                print(f"Written: {p}")
        return
    res = BR.read_results(a.results)
    cmp = BR.compare(a.dataset, res)
    if not cmp:
        raise SystemExit(f"{a.results}: no compound and quantity in common with {a.dataset} "
                         f"(quantities: {', '.join(BR.DATASETS[a.dataset]['pairs'])})")
    print(f"{a.results} compared with {BR.DATASETS[a.dataset]['ref']}:")
    for q, v in cmp.items():
        line = f"  {q:<12s} n = {len(v['rows'])}"
        for key, lab in (("vs_exp", "vs exp."), ("vs_lit_sim", "vs published sim."), ("lit_sim_vs_exp", "published vs exp.")):
            s = v[key]
            if s.get("n", 0) >= 1:
                line += f" | {lab}: MAE {s['MAE']:.3g}"
                if s.get("spearman") is not None:
                    line += f", Spearman {s['spearman']:.2f}"
        print(line)
        for r in v["rows"]:
            if "in_range" in r:
                lo, hi = r["exp_range"]
                print(f"      {r['name']}: {r['mobilis']:.3g} vs measured range {lo:.3g} to {hi:.3g}"
                      + ("" if r["in_range"] else "  [outside]"))
    out = a.out or "bench_ref"
    _dump(cmp, out + ".json")
    BR.figure(cmp, out + ".png", BR.DATASETS[a.dataset]["ref"])
    print(f"Written: {out}.json, {out}.png")


# ------------------------------------------------------------------------------------------------ parsers

# ------------------------------------------------------------------------------------------------ torsions
def _atoms4(text):
    v = [int(x) for x in text.replace(",", " ").replace("-", " ").split()]
    if len(v) != 4:
        raise SystemExit("--atoms needs four atom numbers i,j,k,l (from 1)")
    return v


def cmd_torsion_gen(a):
    from . import torsion as TO
    from .bench import molecule_from_file
    sym, X = molecule_from_file(a.structure)
    at = _atoms4(a.atoms)
    if max(at) > len(sym):
        raise SystemExit(f"atom numbers out of range 1–{len(sym)}")
    out = a.out or os.path.splitext(os.path.basename(a.structure))[0] + f"_tors_{'_'.join(map(str, at))}.gjf"
    phi0 = TO.write_scan_input(out, sym, X, at, a.step, int(round(360.0 / a.step)) - 1, a.level, a.charge, a.mult,
                               a.nproc, a.mem)
    print(f"Written: {out}")
    print(f"  dihedral {'-'.join(map(str, at))} ({'-'.join(sym[i - 1] for i in at)}) now {phi0:.1f}°, "
          f"{int(round(360.0 / a.step))} points every {a.step:g}° (relaxed scan)")
    print("  after the run: mobilis torsion-fit --qm <log> --atoms " + ",".join(map(str, at)))


def cmd_torsion_fit(a):
    from . import torsion as TO
    at = _atoms4(a.atoms) if a.atoms else None
    if a.qm.lower().endswith((".log", ".out")) and at:
        phi, E = TO.read_gaussian_scan(a.qm, at)
        E = (E - E.min()) * TO.HARTREE_KJ
    else:
        phi, E = TO.read_profile(a.qm, a.unit)
    V, src = E.copy(), "QM profile"
    if a.mm:
        pm, Em = TO.read_profile(a.mm, "kj" if a.unit == "auto" else a.unit)
        Em_i = np.interp(TO.wrap(phi), TO.wrap(pm)[np.argsort(TO.wrap(pm))], Em[np.argsort(TO.wrap(pm))],
                         period=360.0)
        V = E - Em_i
        V -= V.min()
        src = "QM − MM (force field without this torsion)"
    f = TO.fit(phi, V, a.terms, a.asym, a.weight_T)
    print(f"{len(phi)} points, φ {TO.wrap(phi).min():.0f}…{TO.wrap(phi).max():.0f}°, fitted: {src}")
    print(f"  Fourier fit with {a.terms} terms" + (" (cos + sin)" if a.asym else " (cos only)")
          + f": rms {f['rms']:.2f} kJ/mol, max error {f['max_err']:.2f} kJ/mol")
    rb = None
    if not a.asym and a.terms <= 5:
        rb = TO.to_rb(f)
        print("  RB C0…C5 / kJ mol⁻¹: " + "  ".join(f"{c:.4f}" for c in rb))
    proper = TO.to_proper(f) if not a.asym else None
    full = TO.fit(phi, E, a.terms, a.asym, a.weight_T) if a.mm else f
    conf = TO.conformers(full, a.temp)
    print(f"Conformers of the QM profile at {a.temp:g} K: barrier {conf['barrier_kJ']:.1f} kJ/mol "
          f"({conf['barrier_kJ'] / 96.485:.3f} eV) at {conf['phi_max']:.0f}°")
    for m in conf["minima"]:
        print(f"  minimum φ = {m['phi']:7.1f}°  E = {m['E_kJ']:5.1f} kJ/mol  population {100 * m['population']:5.1f} %")
    if conf["barrier_kJ"] < 2 * TO.KB_KJ * a.temp * 3:
        print("  low barrier: the torsion is floppy at this temperature (conformational disorder in the film)")
    lines = TO.itp_lines(at or (1, 2, 3, 4), rb, proper if rb is None else None)
    print("\n".join(lines))
    if a.out:
        _dump({"phi_deg": TO.wrap(phi).tolist(), "E_qm_kJ": E.tolist(), "V_fit_target_kJ": V.tolist(), "fit": f,
               "rb_kJ": rb, "proper": proper, "conformers": conf, "itp": lines}, a.out + ".json")
        with open(a.out + ".itp", "w", encoding="utf-8") as fh:
            fh.write("\n".join(lines) + "\n")
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
        fig, ax = plt.subplots(figsize=(5.5, 4))
        o = np.argsort(TO.wrap(phi))
        ax.plot(TO.wrap(phi)[o], V[o], "o", label="target")
        g = np.linspace(-180, 180, 361)
        ax.plot(g, TO.evaluate(f, g), "-", label="fit")
        if a.mm:
            ax.plot(TO.wrap(phi)[o], E[o], "s", mfc="none", label="QM")
        ax.set_xlabel("φ / °"); ax.set_ylabel("E / kJ mol⁻¹"); ax.set_xlim(-180, 180); ax.legend(fontsize=8)
        fig.tight_layout(); fig.savefig(a.out + ".png", dpi=200); plt.close(fig)
        print("Written: " + a.out + ".json, " + a.out + ".itp, " + a.out + ".png")


# ------------------------------------------------------------------------------------------------ ff-charges
def cmd_ff_charges(a):
    from . import ffcharges as FC
    from .mdsetup import read_itp
    itp = read_itp(a.itp)
    sym, X, q, lab, dip = FC.read_charge_source(a.charges, a.kind)
    qi, info = FC.assign(itp, sym, X, q, not a.no_sym, a.scale, a.total)
    print(f"{os.path.basename(a.charges)}: {lab} charges of {len(q)} atoms matched to {itp['name']} "
          f"({os.path.basename(a.itp)}) by the bond graph")
    if a.scale != 1.0:
        print(f"  scaled ×{a.scale:g}")
    if not a.no_sym:
        print(f"  {info['classes']} groups of equivalent atoms averaged (largest spread before {info['max_spread']:.3f} e)")
    print(f"  uniform shift {info['shift']:+.4f} e per atom → total charge {info['total']:+.3f} e")
    old = np.array([x["charge"] for x in itp["atoms"]])
    print(f"  change against the old itp charges: rms {np.sqrt(np.mean((qi - old) ** 2)):.3f} e, "
          f"max {np.abs(qi - old).max():.3f} e")
    d_new = FC.dipole_D(qi, info["X_itp"])
    line = f"  dipole of the new charges at the QM geometry {np.linalg.norm(d_new):.2f} D"
    if dip is not None:
        line += f" (QM {np.linalg.norm(dip):.2f} D)"
    print(line)
    out = a.out or os.path.splitext(a.itp)[0] + "_q.itp"
    FC.write_itp(a.itp, out, qi)
    print("Written: " + out)


def cmd_ff_build(a):
    from . import ffbuild as FB
    info = FB.build(a.structure, a.name or None, a.charges or None, a.kind, a.scale, a.total, a.out, not a.no_sym)
    print(f"{os.path.basename(a.structure)}: {info['atoms']} atoms, {info['aromatic_atoms']} aromatic; "
          f"{info['bonds']} bonds, {info['angles']} angles, {info['dihedrals']} torsions, {info['impropers']} impropers")
    print("  atom types: " + ", ".join(f"{t} ×{n}" for t, n in sorted(info["types"].items())))
    print(f"  charges: {info['charges']}; total {info['total_charge']:+.3f} e, dipole {info['dipole_D']:.2f} D")
    if info["torsions_to_fit"]:
        print(f"  {len(info['torsions_to_fit'])} soft torsions set by generic barriers (refine with torsion-gen / "
              "torsion-fit): " + ", ".join(f"{t['bond'][0]}-{t['bond'][1]} ({t['types'][0]}–{t['types'][1]})"
                                            for t in info["torsions_to_fit"][:8]))
    print("Written: " + ", ".join([info["itp"], info["gro"], os.path.join(a.out, info["name"] + "_ffbuild.json")]))
    print(f"  next: bulk-setup --itp {info['itp']} --geom {info['gro']} --n 400")


# ------------------------------------------------------------------------------------------------ CG models
def cmd_cg_map(a):
    from . import cgmap as CG
    from .bench import molecule_from_file
    from .morphology import read_gro, write_gro
    sym, X = molecule_from_file(a.structure)
    if a.mapping:
        beads, names = CG.read_mapping_file(a.mapping, len(sym))
    else:
        beads, names = CG.auto_mapping(sym, X, a.ring_beads, a.size), None
    mp = CG.describe(sym, X, beads, names)
    print(f"{os.path.basename(a.structure)}: {len(sym)} atoms → {len(beads)} beads, {len(mp['types'])} bead types, "
          f"{len(mp['bonds'])} bead bonds")
    for k, b in enumerate(mp["beads"]):
        heavy = [i + 1 for i in b["atoms"] if sym[i] != "H"]
        print(f"  {b['name']:<5s} {b['type']:<4s} mass {b['mass']:7.2f}  heavy atoms {heavy}")
    pre = a.out or os.path.splitext(os.path.basename(a.structure))[0] + "_cg"
    CG.save_mapping(pre + "_mapping.json", mp)
    files = [pre + "_mapping.json"]
    if a.gro:
        cg = CG.map_frames(read_gro(a.gro), mp, a.resname or None)
        write_gro(pre + ".gro", cg)
        files.append(pre + ".gro")
        print(f"  mapped {len(cg)} frame(s) of {a.gro}: {len(cg[0]['X']) // len(beads)} molecules")
    print("Written: " + ", ".join(files))
    print("  next: mobilis cg-bonded --mapping " + pre + "_mapping.json --gro " + (pre + ".gro" if a.gro else "<CG frames>"))


def cmd_cg_bonded(a):
    from . import cgmap as CG
    from .morphology import read_gro
    mp = CG.load_mapping(a.mapping)
    R, A = CG.bonded_distributions(read_gro(a.gro), mp)
    bonds, angles = CG.boltzmann_inversion(R, A, a.temp)
    nmol = max((b["n"] for b in bonds), default=0)
    print(f"Boltzmann inversion at {a.temp:g} K from {a.gro}: {nmol} samples per bond")
    for b in bonds:
        print(f"  bond {b['i'] + 1}-{b['j'] + 1}: r0 = {b['r0_nm']:.4f} nm, k = {b['k_kJ_nm2']:.0f} kJ mol⁻¹ nm⁻² "
              f"(sd {10 * b['sd_nm']:.2f} Å)" + ("  bimodal: use the table" if b["bimodal"] else ""))
    for t in angles:
        print(f"  angle {t['i'] + 1}-{t['j'] + 1}-{t['k'] + 1}: θ0 = {t['theta0_deg']:.1f}°, k = {t['k_kJ_rad2']:.1f} "
              f"kJ mol⁻¹ rad⁻² (sd {t['sd_deg']:.1f}°)" + ("  bimodal: use the table" if t["bimodal"] else ""))
    if nmol < 200:
        print("  few samples: use more frames / molecules for reliable force constants")
    pre = a.out or os.path.splitext(a.mapping)[0].replace("_mapping", "")
    CG.write_cg_itp(pre + ".itp", mp, bonds, angles, a.name, a.eps, a.k_max)
    _dump({"T": a.temp, "bonds": bonds, "angles": angles}, pre + "_bonded.json")
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    fig, axs = plt.subplots(1, 2, figsize=(10, 3.8))
    for (i, j), r in R.items():
        axs[0].hist(r, bins=40, histtype="step", density=True, label=f"{i + 1}-{j + 1}")
    for (i, j, k), x in A.items():
        axs[1].hist(x, bins=36, histtype="step", density=True, label=f"{i + 1}-{j + 1}-{k + 1}")
    axs[0].set_xlabel("bead distance / Å"); axs[1].set_xlabel("bead angle / °")
    for ax in axs:
        ax.legend(fontsize=6, ncol=2)
    fig.tight_layout(); fig.savefig(pre + "_bonded.png", dpi=200); plt.close(fig)
    print("Written: " + pre + ".itp, " + pre + "_bonded.json, " + pre + "_bonded.png")


def cmd_cg_ibi(a):
    from . import cgmap as CG
    from .morphology import read_gro
    if not a.state:
        if not (a.mapping and a.target):
            raise SystemExit("first iteration: give --mapping and --target (mapped all-atom frames)")
        mp = CG.load_mapping(a.mapping)
        r, g, rho = CG.bead_rdf(read_gro(a.target), mp, a.r_max, a.dr)
        U = {k: CG.pmf(v, a.temp).tolist() for k, v in g.items()}
        st = {"mapping": os.path.abspath(a.mapping), "T": a.temp, "r_A": r.tolist(),
              "target": {k: v.tolist() for k, v in g.items()}, "U": U, "iteration": 0, "history": []}
        outdir = a.out or "cg_ibi"
        print(f"Target RDFs of {len(g)} bead-type pairs from {a.target}; start potentials = −kT ln g (iteration 0)")
    else:
        st = json.load(open(a.state, encoding="utf-8"))
        if not a.current:
            raise SystemExit("--current (CG MD frames run with the last tables) is needed with --state")
        mp = CG.load_mapping(st["mapping"])
        r = np.array(st["r_A"])
        rc, gc, _ = CG.bead_rdf(read_gro(a.current), mp, float(r[-1] + 0.5 * (r[1] - r[0])), float(r[1] - r[0]))
        outdir = a.out or os.path.dirname(os.path.abspath(a.state))
        st["iteration"] += 1
        errs = {}
        ramp = 0.0
        if a.pressure is not None:
            ramp = CG.pressure_ramp(r, a.pressure, a.p_target, st["T"], a.p_scale)
        for k in st["U"]:
            gt = np.array(st["target"][k])
            errs[k] = CG.rdf_error(r, gc[k], gt)
            st["U"][k] = (CG.ibi_update(np.array(st["U"][k]), gc[k], gt, st["T"], a.alpha) + ramp).tolist()
        st["history"].append({"iteration": st["iteration"], "rdf_error": errs, "pressure": a.pressure})
        print(f"IBI iteration {st['iteration']} (α = {a.alpha:g}" + (f", pressure {a.pressure:g} bar → target "
              f"{a.p_target:g}" if a.pressure is not None else "") + "):")
        for k, e in errs.items():
            print(f"  {k}: RDF deviation {e:.3f}")
    os.makedirs(outdir, exist_ok=True)
    for k, U in st["U"].items():
        ta, tb = k.split("-")
        CG.write_table(os.path.join(outdir, f"table_{ta}_{tb}.xvg"), st["r_A"], U, a.table_ext)
    sp = os.path.join(outdir, "ibi_state.json")
    _dump(st, sp)
    types = sorted({t for k in st["U"] for t in k.split("-")})
    print("Written: " + sp + ", " + ", ".join(f"table_{k.replace('-', '_')}.xvg" for k in st["U"]))
    print("  tables: mdp energygrps = " + " ".join(types) + "; energygrp-table = "
          + " ".join(k.replace("-", " ") for k in st["U"]) + "; [ nonbond_params ] C6 = 0, C12 = 1 (potential in h); "
          "energy-group tables need the group cut-off scheme (GROMACS ≤ 2019); with current GROMACS use cg-lj")
    lines = ["[ nonbond_params ]", "; i  j  funct  sigma(nm)  epsilon(kJ/mol)   (12-6 fit of the current potentials)"]
    print("  12-6 LJ fit of the current potentials (for the Verlet scheme, combination rule 2):")
    for k, U in st["U"].items():
        try:
            sg, ep, rms = CG.fit_lj(st["r_A"], U, st["T"])
        except ValueError as e:
            print(f"    {k}: {e}")
            continue
        ta, tb = k.split("-")
        lines.append(f"{ta:>5s} {tb:>5s}  1  {sg:.4f}  {ep:.4f}")
        print(f"    {k}: σ = {sg:.4f} nm, ε = {ep:.3f} kJ/mol (rms {rms:.2f} kJ/mol)")
    with open(os.path.join(outdir, "nonbond_params.itp"), "w", encoding="utf-8") as fh:
        fh.write("\n".join(lines) + "\n")
    print("  next: run the CG MD with these tables, then mobilis cg-ibi --state " + sp + " --current <cg_md.gro>")


def cmd_cg_speedup(a):
    from . import cgfilm as CF
    from .cgmap import load_mapping
    from .morphology import read_gro
    mp = load_mapping(a.mapping)
    nb = len(mp["beads"])
    res = CF.speedup(read_gro(a.aa), read_gro(a.cg), nb, a.resname or None, a.dt_aa, a.dt_cg)
    print(f"centre-of-mass diffusion: all-atom D = {res['D_aa_A2_ps'] * 1e-4:.3e} cm² s⁻¹ ({res['n_aa']} molecules), "
          f"CG D = {res['D_cg_A2_ps'] * 1e-4:.3e} cm² s⁻¹ ({res['n_cg']} molecules)")
    print(f"time-scale factor s = D_CG / D_AA = {res['speedup']:.3g}: 1 ps of CG dynamics ≈ {res['speedup']:.3g} ps "
          "of all-atom dynamics")
    if res["msd_exponent_aa"] < 0.7 or res["msd_end_aa_A2"] < 10:
        print(f"[note] the all-atom molecules do not diffuse freely (MSD ∝ t^{res['msd_exponent_aa']:.2f}, "
              f"{res['msd_end_aa_A2']:.1f} Å² at the end): the all-atom run is a glass, and the factor compares cage "
              "rattling with flow. Compare both models above their Tg (or at the same T/Tg) for a usable time scale")
    if res["msd_exponent_cg"] < 0.7:
        print(f"[note] the CG molecules do not diffuse freely either (MSD ∝ t^{res['msd_exponent_cg']:.2f})")
    if res["speedup"] < 1:
        print("[note] the CG model is slower than the all-atom one: check the CG time step, the thermostat and that "
              "both runs are at the same temperature and density")
    if res["msd_exponent_aa"] >= 0.7 and res["msd_end_aa_A2"] >= 10:
        print("  use: film-setup --cg --speedup " + f"{res['speedup']:.3g}")
    out = a.out or os.path.splitext(a.cg)[0] + "_speedup"
    _dump(res, out + ".json")
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    fig, ax = plt.subplots(figsize=(5, 3.8))
    ax.plot(res["t_aa"], res["msd_aa"], label="all-atom (mapped)")
    ax.plot(res["t_cg"], res["msd_cg"], label="CG")
    ax.set_xlabel("t / ps")
    ax.set_ylabel("MSD / Å²")
    ax.legend()
    fig.tight_layout(); fig.savefig(out + ".png", dpi=200); plt.close(fig)
    print("Written: " + out + ".json, " + out + ".png")


def _parse_backmap_species(items, library, max_conf=2000):
    from . import cgfilm as CF
    lib = {}
    for x in library:
        if "=" in x:
            k, v = x.split("=", 1)
            lib.setdefault(k.strip(), []).append(v.strip())
        else:
            lib.setdefault("*", []).append(x)
    sp = {}
    for it in items:
        if "=" not in it:
            raise SystemExit("--species needs NAME=mapping.json,aa.itp[,aa_geometry]")
        rn, rest = it.split("=", 1)
        parts = [x.strip() for x in rest.split(",") if x.strip()]
        if len(parts) < 2:
            raise SystemExit("--species needs NAME=mapping.json,aa.itp[,aa_geometry]")
        libs = lib.get(rn.strip(), lib.get("*", []))
        if len(parts) < 3 and not libs:
            raise SystemExit(f"--species {rn}: give the all-atom geometry or --library frames")
        sp[rn.strip()] = CF.species_entry(rn.strip(), parts[0], parts[1], parts[2] if len(parts) > 2 else None,
                                          libs, max_conf)
    return sp


def cmd_cg_backmap(a):
    from . import cgfilm as CF
    from .morphology import read_gro
    frames = read_gro(a.film)
    f = frames[a.frame]
    sp = _parse_backmap_species(a.species, a.library, a.max_conf)
    for rn, d in sp.items():
        print(f"{rn}: {len(d['lib'])} all-atom conformer(s), {len(d['mapping']['beads'])} beads, "
              f"{d['mapping']['n_atoms']} atoms")
    if a.expand != 1.0:
        f = CF.expand_frame(f, a.expand)
        print(f"CG film expanded by {a.expand:g} (box and heights above the substrate) before back-mapping")
    aa, rep = CF.backmap(f, sp, a.contact, a.k_best)
    print(f"{rep['molecules']} molecules back-mapped (frame {a.frame if a.frame >= 0 else len(frames) + a.frame} of "
          f"{len(frames)}); bead fit RMSD mean {rep['rmsd_mean_A']:.2f} Å, max {rep['rmsd_max_A']:.2f} Å")
    for rn, d in rep["per_species"].items():
        print(f"  {rn}: {d['n']} molecules, {d['conformers']} different conformers used")
    if rep["clashing_molecules"]:
        print(f"  {rep['clashing_molecules']} molecules (before choosing other conformers: "
              f"{rep['clashing_molecules_first']}) with atoms closer than {a.contact:g} Å to another molecule: "
              "the energy minimisation removes them")
    if rep["rmsd_max_A"] > 1.5:
        if a.library:
            print("[note] some molecules fit their beads poorly: give more all-atom frames or a larger --max-conf")
        else:
            print("[note] some molecules fit their beads poorly: give --library frames of the all-atom MD (more "
                  "conformers) instead of one geometry")
    steps = CF.write_backmap_dir(a.out, aa, {rn: d["itp"] for rn, d in sp.items()}, a.temp, a.rc, a.relax_ps,
                                 a.ff_top or None)
    rep["film"], rep["frame"] = os.path.abspath(a.film), a.frame
    CF.report_json(os.path.join(a.out, "backmap.json"), rep)
    print(f"Written: {a.out}/backmap.gro, topol.top, index.ndx, em.mdp, relax.mdp, run_backmap.sh / .bat, backmap.json")
    if a.run:
        CF.run_steps(a.out, steps, a.gmx, a.nt)
        print(f"GROMACS finished: {a.out}/relax.gro, relax.xtc")
        print(f"  next: theta --film {a.out}/relax.gro, refractive --film, film-sites")
    else:
        print(f"  next: run {a.out}/run_backmap.sh (or --run), then theta / refractive / film-sites on relax.gro")


def cmd_gsp(a):
    from . import surfpot as SP
    from .morphology import read_trajectory
    charges = {}
    if a.film_dir:
        from .seedagg import seed_dirs
        sd = seed_dirs(a.film_dir)
        charges.update(SP.film_charges(sd[0] if sd else a.film_dir))
    from .multipole import read_charge_list
    for it in a.charges:
        if "=" not in it:
            raise SystemExit("--charges needs NAME=file")
        k, v = it.split("=", 1)
        if v.strip().lower().endswith(".itp"):
            from .mdsetup import read_itp
            charges[k.strip()] = np.array([x["charge"] for x in read_itp(v.strip())["atoms"]])
        else:
            charges[k.strip()] = read_charge_list(v.strip())
    if not charges:
        raise SystemExit("give --film-dir (film-setup directory) or --charges NAME=file")
    films = a.film or ([a.film_dir] if a.film_dir else [])
    if not films:
        raise SystemExit("give the film frames (.gro)")
    films = _seed_inputs(films)
    if len(films) > 1:
        _gsp_seeds(a, films, charges)
        return
    film = films[0][1]
    frames = read_trajectory(film, None, None)
    res = SP.analyse(frames, charges, a.dz, a.trim, a.eps)
    print(f"{film}: {res['frames']} frames, {res['molecules_per_frame']:.0f} molecules, film {res['thickness_nm']:.1f} nm "
          f"thick ({res['interior_molecules_per_frame']:.0f} molecules in the interior, {a.trim:g} Å left out at each "
          "surface)")
    if abs(res["net_charge_e"]) > 1e-3:
        print(f"[note] the film carries a net charge of {res['net_charge_e']:+.3f} e: check the charges")
    print(f"  molecular dipoles: mean |μ| {res['mean_abs_dipole_D']:.2f} D, order ⟨μ_z⟩/⟨|μ|⟩ = "
          f"{res['dipole_order']:+.3f} (0 = random)")
    print(f"  spontaneous orientation polarization P_z = {res['P_z_mC_m2']:+.2f} mC m⁻²")
    print(f"  surface potential slope {res['slope_mV_nm']:+.1f} mV/nm (ε_r = {a.eps:g}; unscreened "
          f"{res['slope_bare_mV_nm']:+.0f} mV/nm)")
    print(f"  surface potential of this film: {res['V_profile_V'] * 1e3:+.0f} mV from the charge profile, "
          f"{res['V_dipole_V'] * 1e3:+.0f} mV from the interior dipoles")
    print("  sign: positive when the dipoles point away from the substrate; Kelvin-probe sign conventions differ")
    if a.thickness:
        print(f"  extrapolated to {a.thickness:g} nm: {res['slope_mV_nm'] * a.thickness / 1000:+.2f} V")
    out = a.out or os.path.splitext(film)[0] + "_gsp"
    res["film"] = os.path.abspath(film)
    _dump(res, out + ".json")
    SP.figure(res, out + ".png")
    print("Written: " + out + ".json, " + out + ".png")


GSP_KEYS = ("slope_mV_nm", "P_z_mC_m2", "dipole_order", "mean_abs_dipole_D", "thickness_nm")


def _gsp_seeds(a, films, charges):
    from . import surfpot as SP
    from . import seedagg as SA
    from .morphology import read_trajectory
    per = []
    for lab, f in films:
        r = SP.analyse(read_trajectory(f, None, None), charges, a.dz, a.trim, a.eps)
        r["film"], r["label"] = os.path.abspath(f), lab
        per.append(r)
        print(f"  {lab}: surface potential slope {r['slope_mV_nm']:+.1f} mV/nm, P_z {r['P_z_mC_m2']:+.2f} mC m⁻², "
              f"film {r['thickness_nm']:.1f} nm")
    agg = SA.aggregate(per, GSP_KEYS)
    print(f"{len(per)} films (seeds), mean ± standard deviation:")
    print(f"  surface potential slope {SA.fmt(agg['slope_mV_nm'], 1)} mV/nm (ε_r = {a.eps:g})")
    print(f"  dipole order ⟨μ_z⟩/⟨|μ|⟩ = {SA.fmt(agg['dipole_order'])}")
    res = {k: agg[k]["mean"] for k in GSP_KEYS}
    res.update({k + "_sd": agg[k]["sd"] for k in GSP_KEYS})
    res.update({"seeds": [{k: v for k, v in r.items() if not isinstance(v, (list, np.ndarray))} for r in per],
                "aggregate": agg, "n_seeds": len(per), "eps": a.eps})
    src = a.film[0] if a.film else a.film_dir
    out = a.out or (os.path.join(src, "gsp") if os.path.isdir(src) else os.path.splitext(src)[0] + "_gsp")
    _dump(res, out + ".json")
    print("Written: " + out + ".json")


def cmd_tsl(a):
    import numpy as np
    from . import tsl as TS
    n0 = a.n0
    if a.density and a.mw:
        n0 = a.density * 6.02214076e23 / a.mw
    kw = dict(nu0=a.nu0, alpha_A=a.alpha, beta=a.beta, T0=a.t0, Tmax=a.tmax, dT=a.dT, t_dwell=a.dwell,
              p_rec=a.p_rec)
    if a.energies:
        e = TS.read_energies(a.energies, a.column or None)
        if a.flip:
            e = -e
        sd = float(np.std(e))
        grid = np.linspace(-7 * sd, 4 * sd, 1401)
        g, sd, bw = TS.sample_dos(e, n0, grid, a.bw)
        src = f"{len(e)} site energies of {a.energies} (σ = {sd * 1000:.0f} meV, kernel {bw * 1000:.0f} meV)"
    elif a.sigma:
        sd = a.sigma
        grid = np.linspace(-7 * sd, 3 * sd, 1201)
        g = TS.gaussian_dos(sd, n0, grid)
        src = f"Gaussian DOS σ = {sd * 1000:.0f} meV"
    else:
        raise SystemExit("give --sigma or --energies")
    res = TS.glow(grid, g, **kw)
    print(f"TSL glow curve from {src}; N0 = {n0:.2e} cm⁻³, α = {a.alpha:g} Å, ν0 = {a.nu0:.0e} s⁻¹, "
          f"heating {a.beta:g} K/s from {a.t0:g} K")
    print(f"  carriers after the dwell below E_d = {res['E_d_eV'] / sd:.2f} σ")
    print(f"  peak at {res['T_peak_K']:.0f} K, full width at half maximum {res['fwhm_K']:.0f} K"
          + (f", apparent initial-rise activation {res['E_initial_rise_eV'] * 1000:.0f} meV"
             if res["E_initial_rise_eV"] else ""))
    out = {"source": src, "sigma_eV": sd, "N0_cm-3": n0, **res}
    if a.exp:
        Te, Ie = TS.read_exp(a.exp)
        tp = float(Te[int(np.argmax(Ie))])
        out["exp"] = {"file": a.exp, "T_peak_K": tp}
        print(f"  measured peak at {tp:.0f} K ({a.exp}); computed − measured = {res['T_peak_K'] - tp:+.0f} K")
        try:
            s_fit = TS.sigma_from_peak(tp, n0, **kw)
            out["exp"]["sigma_gauss_eV"] = s_fit
            print(f"  a Gaussian DOS with the same parameters peaks there for σ = {s_fit * 1000:.0f} meV "
                  f"(computed σ {sd * 1000:.0f} meV)")
        except ValueError as err:
            print(f"[note] {err}")
    pre = a.out or "tsl"
    _dump(out, pre + ".json")
    with open(pre + ".csv", "w", encoding="utf-8") as fh:
        fh.write("T_K,I_norm,E_tr_eV,E_released_eV\n")
        for row in zip(res["T_K"], res["I"], res["E_tr_eV"], res["E_released_eV"]):
            fh.write(",".join(f"{x:.6g}" for x in row) + "\n")
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    fig, axs = plt.subplots(1, 2, figsize=(9, 3.6))
    axs[0].plot(res["T_K"], res["I"], color="#3C5DA8", label="computed")
    if a.exp:
        axs[0].plot(Te, Ie, "o", ms=3, color="#C8423B", label="measured")
    axs[0].set_xlabel("T / K")
    axs[0].set_ylabel("TSL intensity (norm.)")
    axs[0].legend(frameon=False)
    axs[1].plot(grid * 1000, g / g.max(), color="0.3")
    axs[1].axvline(res["E_d_eV"] * 1000, color="#C8423B", ls="--", lw=0.8)
    axs[1].set_xlabel("E / meV (deep states left)")
    axs[1].set_ylabel("DOS (norm.)")
    for ax in axs:
        for sp in ("top", "right"):
            ax.spines[sp].set_visible(False)
    fig.tight_layout(); fig.savefig(pre + ".png", dpi=200); plt.close(fig)
    print("Written: " + pre + ".json, " + pre + ".csv, " + pre + ".png")


def cmd_cg_lj(a):
    from . import cgfit as CF
    from .morphology import read_gro
    tf = read_gro(a.target)
    if a.every > 1:
        tf = tf[::a.every]
    state2 = None
    if a.state2:
        try:
            t2, r2 = (float(x) for x in a.state2.split(":"))
        except ValueError:
            raise SystemExit("--state2 needs T:density, e.g. 450:0.95")
        state2 = (t2, r2)
    res = CF.fit(a.mapping, a.itp, tf, a.start or a.target, a.temp, a.out, a.gmx, a.nt, a.iter, a.ns, a.density,
                 state2=state2)
    CF.figure(res, os.path.join(a.out, "cg_lj.png"))
    b = res["best"]
    print(f"best iteration {b['iteration']}: density {b['density_g_cm3']:.3f} g/cm³ (target "
          f"{res['target_density_g_cm3']:.3f}), RDF deviation {np.mean(list(b['rdf_error'].values())):.3f}")
    for k, (sg, ep) in sorted(b["params"].items()):
        print(f"  {k}: σ = {sg:.4f} nm, ε = {ep:.3f} kJ/mol")
    base = os.path.splitext(os.path.basename(a.itp))[0]
    print(f"Written: {a.out}/nonbond_params.itp, {base}_lj.itp, cg_lj.json, cg_lj.png")
    if not state2:
        print("[note] only the density at one temperature was fitted: the cohesion (thermal expansion, boiling) is not "
              "constrained. Check with a cooling run (tg-fit) or give --state2 T:ρ from an all-atom run at another T")
    print(f"  next: film-setup --cg --guest-itp {a.out}/{base}_lj.itp --guest-geom {a.mapping} --nonbond "
          f"{a.out}/nonbond_params.itp")

def add_parsers(sub):
    p = sub.add_parser("tg-fit", help="Glass transition temperature from ρ(T) on cooling: two-line fit, R²–T hill-top "
                       "method (Lin 2021) and hyperbola (Patrone 2016), with bootstrap errors")
    p.add_argument("data", help="bulk.json of bulk-run, a gmx energy xvg with Temperature and Density, or a table T, ρ")
    p.add_argument("--window", default="200", help="window(s) a / K of the R²–T method, e.g. 150,200,250")
    p.add_argument("--bin", type=float, default=0.0, help="average the points in temperature bins of this width / K")
    p.add_argument("--bootstrap", type=int, default=200, help="bootstrap samples for the errors (0: none)")
    p.add_argument("--seed", type=int, default=1, help="random seed of the bootstrap")
    p.add_argument("--prefer", choices=("r2", "two-line", "hyperbola"), default="r2",
                   help="method whose Tg tg-calib takes from the JSON")
    p.add_argument("--out", default="", help="prefix of the JSON and figure")
    p.set_defaults(func=cmd_tg_fit)

    p = sub.add_parser("tg-calib", help="Calibrate computed Tg on measured ones (linear fit, leave-one-out error)")
    p.add_argument("--ref", nargs="*", default=[], help="reference compounds: name=Tg_MD:Tg_exp, Tg_MD=Tg_exp or "
                   "tg-fit.json=Tg_exp (K; suffix C for °C)")
    p.add_argument("--table", default="", help="csv with name, Tg_sim, Tg_exp (K) or Tg_sim_C, Tg_exp_C (°C)")
    p.add_argument("--predict", nargs="*", default=[], help="computed Tg of new compounds (K, or suffix C)")
    p.add_argument("--out", default="", help="prefix of the JSON and figure")
    p.set_defaults(func=cmd_tg_calib)

    p = sub.add_parser("order", help="Order parameters of the molecular axes in a film (long axis, plane normal S_z, "
                       "depth profile), as in Scherer 2024")
    p.add_argument("film", nargs="+", help="film structure (.gro / .pdb, several frames allowed); several films or a "
                   "seeds directory of film-setup --seeds: mean ± standard deviation over the seeds")
    p.add_argument("--resname", default=None, help="residue name (default: the most common one)")
    p.add_argument("--atoms", default="", help="atom numbers within the residue for the axes, e.g. the conjugated "
                   "core 1-24 (default: heavy atoms)")
    p.add_argument("--frames", default="", help="frame numbers (0-based), e.g. 0,5,10 (default: all)")
    p.add_argument("--trim-bottom", type=float, default=0.0, help="leave out this many nm above the lowest centroid")
    p.add_argument("--trim-top", type=float, default=0.0, help="leave out this many nm below the highest centroid")
    p.add_argument("--slabs", type=int, default=5, help="slabs of the depth profile")
    p.add_argument("--T", type=float, default=None, help="deposition temperature / K (stored for order-model)")
    p.add_argument("--out", default="", help="prefix of the JSON")
    p.set_defaults(func=cmd_order)

    p = sub.add_parser("order-model", help="Fit the rate model of molecular orientation during deposition, S(T) = "
                       "[S_f + η S_u]/(1 + η), and predict S for other temperatures and deposition rates")
    p.add_argument("table", help="table T / K, S (two columns)")
    p.add_argument("--Sf", type=float, default=None, help="fix the order parameter of flat-lying molecules")
    p.add_argument("--Su", type=float, default=None, help="fix the order parameter of standing molecules")
    p.add_argument("--T-pred", default="", help="temperatures / K for predictions, e.g. 300,320")
    p.add_argument("--rate-factor", default="", help="deposition rate changed by these factors, e.g. 1e-3,1e-6")
    p.add_argument("--out", default="", help="prefix of the JSON and figure")
    p.set_defaults(func=cmd_order_model)

    p = sub.add_parser("multipole", help="Dipole and quadrupole moments in the molecular frame (Θ along the long axis "
                       "and the π-plane normal, Qπ) from Gaussian outputs")
    p.add_argument("logs", nargs="+", help="Gaussian outputs (single point or optimization)")
    p.add_argument("--source", choices=("density", "charges"), default="density",
                   help="moments printed by Gaussian (electron density) or from the atomic charges of the output")
    p.add_argument("--out", default="", help="JSON (one file) or csv prefix (several files)")
    p.set_defaults(func=cmd_multipole)

    p = sub.add_parser("film-dipoles", help="Distribution of molecular dipoles in an MD film (conformational spread), "
                       "from the MD coordinates and the charges of the molecule")
    p.add_argument("film", help="film or bulk structure (.gro / .pdb)")
    p.add_argument("--charges", required=True, help="Gaussian output with ESP charges, or a list of charges in the "
                   "atom order of the residue")
    p.add_argument("--resname", default=None, help="residue name (default: the most common one)")
    p.add_argument("--frames", default="", help="frame numbers (0-based) (default: all)")
    p.add_argument("--gas", default="", help="Gaussian output of the isolated molecule for the gas-phase dipole")
    p.add_argument("--out", default="", help="prefix of the JSON and figure")
    p.set_defaults(func=cmd_film_dipoles)

    p = sub.add_parser("ct-number", help="Charge-transfer number of excited states between fragments (Löwdin Ω "
                       "analysis of the transition density), ΔE_ST and the near-triplet rule of Lin 2021")
    p.add_argument("fchk", help="fchk of the ground state of the TD calculation")
    p.add_argument("log", help="Gaussian TD output (singlets, triplets or 50-50)")
    p.add_argument("--frag", nargs="+", required=True, help="fragments NAME=atoms, e.g. core=1-24 arms=25-80 "
                   "(atoms not listed form the fragment 'rest')")
    p.add_argument("--states", default="", help="state numbers, e.g. 1-6 (default: all)")
    p.add_argument("--tn-window", type=float, default=0.1, help="|E(S1) − E(Tn)| window / eV")
    p.add_argument("--tn-dct", type=float, default=0.5, help="minimum |CT(S1) − CT(Tn)| of the rule")
    p.add_argument("--out", default="", help="prefix of the JSON")
    p.set_defaults(func=cmd_ct_number)

    p = sub.add_parser("fmo-ratio", help="Frontier-orbital ratios R_A, R_D of donor and acceptor fragments (CT versus "
                       "local excitation)")
    p.add_argument("--donor", required=True, help="fchk / Gaussian output of the donor fragment, or HOMO,LUMO in eV "
                   "(negative numbers: --donor=-5.5,-1.0)")
    p.add_argument("--acceptor", required=True, help="fchk / Gaussian output of the acceptor fragment, or HOMO,LUMO")
    p.add_argument("--out", default="", help="JSON file")
    p.set_defaults(func=cmd_fmo_ratio)

    p = sub.add_parser("screen", help="Rule-based screening and ranking of molecules (IE/EA window, ΔE_ST, "
                       "near-triplet rule, dipole, Qπ, EL estimate)")
    p.add_argument("--table", nargs="*", default=[], help="csv with name and the quantities (IE, EA, S1, T1, CT_S1 …)")
    p.add_argument("--collect", nargs="*", default=[], help="folders (or files) with ct-number, multipole and "
                   "omega-read JSON outputs")
    p.add_argument("--name-regex", default=None, help="regular expression for the molecule name in file names")
    p.add_argument("--preset", nargs="*", default=[], help="rule sets: tadf-single-layer, trap-free-film")
    p.add_argument("--rule", nargs="*", default=[], help="rules, e.g. 'IE<=6.2' 'dEST<0.1' 'dipole<2'")
    p.add_argument("--el-shift", type=float, default=None, help="EL maximum = S1 − shift (eV; 0.266 in Lin 2021)")
    p.add_argument("--tn-window", type=float, default=0.1, help="near-triplet window / eV")
    p.add_argument("--tn-dct", type=float, default=0.5, help="near-triplet minimum |ΔCT|")
    p.add_argument("--strict", action="store_true", help="a quantity that is not known fails the rule")
    p.add_argument("--sort", default=None, help="rank the molecules by this quantity, e.g. dest")
    p.add_argument("--descending", action="store_true", help="largest value first")
    p.add_argument("--top", type=int, default=30, help="rows printed")
    p.add_argument("--out", default="", help="prefix of the csv and figure")
    p.set_defaults(func=cmd_screen)

    p = sub.add_parser("bench-ref", help="Literature reference data of amorphous OLED materials (Mondal 2021, Scherer "
                       "2024, Lin 2021) and the comparison of your results with them")
    p.add_argument("--dataset", choices=("mondal2021", "scherer2024", "lin2021tadf", "exp4"), default="mondal2021",
                   help="reference data set")
    p.add_argument("--results", default="", help="csv with name and quantities (see --list)")
    p.add_argument("--list", action="store_true", help="list the data sets and their quantities")
    p.add_argument("--write", default="", help="with --list: write the data sets as csv into this folder")
    p.add_argument("--detail", action="store_true",
                   help="print every reference value with method, conditions and source (exp4: measured values of "
                        "TAPC, NPB, CBP, mCP)")
    p.add_argument("--out", default="", help="prefix of the JSON and figure")
    p.set_defaults(func=cmd_bench_ref)


    p = sub.add_parser("torsion-gen", help="Gaussian relaxed scan input of a dihedral (for torsion-fit)")
    p.add_argument("structure", help="optimized structure (xyz / gjf / log / fchk / pdb)")
    p.add_argument("--atoms", required=True, help="dihedral i,j,k,l (atom numbers from 1)")
    p.add_argument("--step", type=float, default=10.0, help="scan step / degree (default 10 → 36 points)")
    p.add_argument("--level", default="B3LYP/6-31G(d) EmpiricalDispersion=GD3BJ", help="method / basis")
    p.add_argument("--charge", type=int, default=0)
    p.add_argument("--mult", type=int, default=1)
    p.add_argument("--nproc", type=int, default=8)
    p.add_argument("--mem", default="8GB")
    p.add_argument("--out", default="", help="input file name")
    p.set_defaults(func=cmd_torsion_gen)

    p = sub.add_parser("torsion-fit", help="Fit a torsion profile (relaxed scan, optionally minus the force field "
                       "without this torsion) to Fourier / RB terms: itp lines, barrier, conformer populations")
    p.add_argument("--qm", required=True, help="Gaussian relaxed-scan log (with --atoms) or a table φ, E")
    p.add_argument("--atoms", default="", help="dihedral i,j,k,l (from 1); needed for a Gaussian log")
    p.add_argument("--mm", default="", help="table φ, E_MM of the force field with this torsion switched off (kJ/mol)")
    p.add_argument("--unit", choices=["auto", "hartree", "kj", "kcal"], default="auto", help="energy unit of tables")
    p.add_argument("--terms", type=int, default=4, help="Fourier terms (≤ 5 also gives the RB form)")
    p.add_argument("--asym", action="store_true", help="also sin terms (asymmetric profile; no RB form)")
    p.add_argument("--weight-T", type=float, default=None, help="Boltzmann weights at this temperature / K")
    p.add_argument("--temp", type=float, default=300.0, help="temperature of the conformer populations / K")
    p.add_argument("--out", default="", help="prefix of the JSON, itp and figure")
    p.set_defaults(func=cmd_torsion_fit)


    p = sub.add_parser("ff-charges", help="Force-field charges from a QM calculation written into an itp: graph "
                       "matching, symmetry averaging, scaling, integer total, dipole check")
    p.add_argument("--itp", required=True, help="molecule itp to update ([ atoms ] and [ bonds ])")
    p.add_argument("--charges", required=True, help="Gaussian output (ESP / CM5 / Mulliken) or a file with lines "
                   "'element x y z q' (atomic charges from a partitioning program)")
    p.add_argument("--kind", choices=["auto", "esp", "cm5", "mulliken"], default="auto",
                   help="charges to take from a Gaussian output (auto: ESP, then CM5, then Mulliken)")
    p.add_argument("--scale", type=float, default=1.0, help="multiply all charges (e.g. 1.2 for CM5 in condensed phase)")
    p.add_argument("--total", type=float, default=None, help="total charge (default: nearest integer)")
    p.add_argument("--no-sym", action="store_true", help="do not average symmetry-equivalent atoms")
    p.add_argument("--out", default="", help="new itp (default <itp>_q.itp)")
    p.set_defaults(func=cmd_ff_charges)


    p = sub.add_parser("ff-build", help="Force field of one molecule from its optimized structure, no external topology "
                       "program: bonds and angles from the geometry, amber-type atom types, torsions by bond class, "
                       "fast charges or ESP charges; writes itp + gro for bulk-setup / film-setup / md-setup")
    p.add_argument("structure", help="optimized structure (xyz / gjf / log / fchk / pdb)")
    p.add_argument("--name", default="", help="molecule and residue name (≤ 5 characters used as residue name)")
    p.add_argument("--charges", default="", help="Gaussian output (ESP / CM5 / Mulliken) or a file with lines "
                   "'element x y z q'; default: fast Gasteiger–Marsili charges")
    p.add_argument("--kind", choices=["auto", "esp", "cm5", "mulliken"], default="auto",
                   help="charges to take from a Gaussian output (auto: ESP, then CM5, then Mulliken)")
    p.add_argument("--scale", type=float, default=1.0, help="multiply all charges (e.g. 1.2 for CM5 in condensed phase)")
    p.add_argument("--total", type=float, default=0.0, help="total charge of the molecule")
    p.add_argument("--no-sym", action="store_true", help="do not average symmetry-equivalent atoms")
    p.add_argument("--out", default="ff", help="output folder")
    p.set_defaults(func=cmd_ff_build)


    p = sub.add_parser("cg-map", help="Coarse-grained mapping of a molecule (rings and groups of heavy atoms → beads) "
                       "and of all-atom MD frames onto CG frames")
    p.add_argument("structure", help="reference molecule (xyz / gjf / log / fchk / pdb), atom order of the MD")
    p.add_argument("--mapping", default="", help="mapping file: one bead per line 'NAME: 1-6,13,14' (default automatic)")
    p.add_argument("--ring-beads", type=int, default=1, help="beads per ring in the automatic mapping (1–3)")
    p.add_argument("--size", type=int, default=4, help="largest number of heavy atoms of a non-ring bead")
    p.add_argument("--gro", default="", help="all-atom MD frames (.gro) to map")
    p.add_argument("--resname", default="", help="residue name of the molecule in --gro")
    p.add_argument("--out", default="", help="prefix of the output files")
    p.set_defaults(func=cmd_cg_map)

    p = sub.add_parser("cg-bonded", help="Bonded CG parameters by Boltzmann inversion of the mapped all-atom "
                       "distributions: CG itp, tables, figure")
    p.add_argument("--mapping", required=True, help="_mapping.json of cg-map")
    p.add_argument("--gro", required=True, help="CG frames of cg-map (mapped all-atom MD)")
    p.add_argument("--temp", type=float, default=300.0, help="temperature of the all-atom MD / K")
    p.add_argument("--name", default="CGMOL", help="molecule name in the itp")
    p.add_argument("--eps", type=float, default=2.0, help="initial LJ ε of the beads / kJ mol⁻¹")
    p.add_argument("--k-max", type=float, default=None, help="cap of the bond force constants / kJ mol⁻¹ nm⁻² "
                   "(stiff bonds limit the time step)")
    p.add_argument("--out", default="", help="prefix of the output files")
    p.set_defaults(func=cmd_cg_bonded)


    p = sub.add_parser("cg-ibi", help="Non-bonded CG potentials by iterative Boltzmann inversion of the bead RDFs "
                       "(with an optional pressure correction): GROMACS tables per bead-type pair")
    p.add_argument("--mapping", default="", help="_mapping.json of cg-map (first iteration)")
    p.add_argument("--target", default="", help="mapped all-atom frames (.gro of cg-map): target RDFs (first iteration)")
    p.add_argument("--state", default="", help="ibi_state.json of the previous iteration")
    p.add_argument("--current", default="", help="frames of the CG MD run with the last tables")
    p.add_argument("--temp", type=float, default=300.0, help="temperature / K (first iteration)")
    p.add_argument("--alpha", type=float, default=0.2, help="IBI damping factor")
    p.add_argument("--pressure", type=float, default=None, help="pressure of the CG run / bar (adds a linear correction)")
    p.add_argument("--p-target", type=float, default=1.0, help="target pressure / bar")
    p.add_argument("--p-scale", type=float, default=0.1, help="size of the pressure correction / kT")
    p.add_argument("--r-max", type=float, default=15.0, help="cut-off of the potentials / Å")
    p.add_argument("--dr", type=float, default=0.2, help="RDF bin / Å")
    p.add_argument("--table-ext", type=float, default=1.0, help="tables extend to this distance / nm")
    p.add_argument("--out", default="", help="output folder (default: cg_ibi or the folder of --state)")
    p.set_defaults(func=cmd_cg_ibi)

    p = sub.add_parser("cg-speedup", help="Time-scale factor of a CG model: centre-of-mass diffusion of the CG run "
                       "against the mapped all-atom run at the same temperature")
    p.add_argument("--aa", required=True, help="mapped all-atom frames (.gro of cg-map --gro)")
    p.add_argument("--cg", required=True, help="frames of the CG MD (.gro, same molecules and temperature)")
    p.add_argument("--mapping", required=True, help="_mapping.json of cg-map")
    p.add_argument("--resname", default="", help="residue name (default: all molecules with the bead count)")
    p.add_argument("--dt-aa", type=float, default=None, help="time between all-atom frames / ps (default: t= in "
                   "the gro titles)")
    p.add_argument("--dt-cg", type=float, default=None, help="time between CG frames / ps (default: t= in the gro "
                   "titles)")
    p.add_argument("--out", default="", help="prefix of the JSON and figure")
    p.set_defaults(func=cmd_cg_speedup)

    p = sub.add_parser("cg-backmap", help="CG film → all-atom film: best-fitting all-atom conformer per molecule "
                       "superposed on the beads; topology, energy minimisation and relaxation inputs")
    p.add_argument("film", help="CG film frames (.gro, e.g. final_frames.gro of film-run with --cg)")
    p.add_argument("--species", nargs="+", required=True, help="NAME=mapping.json,aa.itp[,aa_geometry] per residue "
                   "name of the CG film")
    p.add_argument("--library", nargs="*", default=[], help="all-atom MD frames (.gro) as conformer library, "
                   "NAME=file for one species")
    p.add_argument("--frame", type=int, default=-1, help="frame of the CG film (default: the last)")
    p.add_argument("--contact", type=float, default=1.0, help="atom–atom distance between molecules counted as a clash / Å")
    p.add_argument("--ff-top", default="", help="all-atom topol.top whose [ defaults ] / [ atomtypes ] are used when "
                   "the itp files carry no atom types")
    p.add_argument("--expand", type=float, default=1.0, help="scale the CG film by this factor first, e.g. "
                   "(ρ_CG/ρ_all-atom)^(1/3) when the CG film is denser")
    p.add_argument("--max-conf", type=int, default=2000, help="largest number of library conformers (random subset)")
    p.add_argument("--k-best", type=int, default=8, help="conformers tried per clashing molecule (lowest bead RMSD "
                   "first)")
    p.add_argument("--temp", type=float, default=300.0, help="temperature of the relaxation / K")
    p.add_argument("--rc", type=float, default=1.2, help="cut-off / nm")
    p.add_argument("--relax-ps", type=float, default=50.0, help="length of the relaxation / ps")
    p.add_argument("--out", default="backmap", help="output folder")
    p.add_argument("--run", action="store_true", help="run the minimisation and relaxation with GROMACS")
    p.add_argument("--gmx", default="gmx", help="GROMACS command")
    p.add_argument("--nt", type=int, default=8, help="threads of mdrun")
    p.set_defaults(func=cmd_cg_backmap)

    p = sub.add_parser("gsp", help="Spontaneous orientation polarization and surface potential (mV/nm) of a deposited "
                       "film from the MD charges")
    p.add_argument("film", nargs="*", default=[], help="film frames (.gro; default final_frames.gro of --film-dir); "
                   "several films or a seeds directory of film-setup --seeds: mean ± standard deviation")
    p.add_argument("--film-dir", default="", help="film-setup directory: charges from its itp files")
    p.add_argument("--charges", nargs="*", default=[], help="NAME=file with the charges of residue NAME (itp, "
                   "Gaussian output or one value per line)")
    p.add_argument("--eps", type=float, default=3.0, help="electronic permittivity that screens the potential "
                   "(≈ n², e.g. from refractive)")
    p.add_argument("--trim", type=float, default=10.0, help="Å left out at the bottom and top of the film for the "
                   "interior polarization")
    p.add_argument("--dz", type=float, default=0.5, help="bin of the charge profile / Å")
    p.add_argument("--thickness", type=float, default=None, help="also give the surface potential of a film of this "
                   "thickness / nm")
    p.add_argument("--out", default="", help="prefix of the JSON and figure")
    p.set_defaults(func=cmd_gsp)

    p = sub.add_parser("tsl", help="Thermally stimulated luminescence glow curve from a computed DOS (site energies "
                       "or σ), compared with a measured curve")
    p.add_argument("--sigma", type=float, default=None, help="width of a Gaussian DOS / eV")
    p.add_argument("--energies", default="", help="site energies / eV (CSV or text; e.g. film-sites or "
                   "site-disorder output)")
    p.add_argument("--column", default="", help="column of --energies (default: first numeric column)")
    p.add_argument("--flip", action="store_true", help="reverse the sign of the energies (deep states must be low)")
    p.add_argument("--bw", type=float, default=None, help="smoothing of the site-energy histogram / eV")
    p.add_argument("--n0", type=float, default=1e21, help="site density / cm⁻³")
    p.add_argument("--density", type=float, default=None, help="film density / g cm⁻³ (with --mw instead of --n0)")
    p.add_argument("--mw", type=float, default=None, help="molar mass / g mol⁻¹")
    p.add_argument("--alpha", type=float, default=2.0, help="localization length / Å")
    p.add_argument("--nu0", type=float, default=1e12, help="attempt-to-hop frequency / s⁻¹")
    p.add_argument("--beta", type=float, default=0.1, help="heating rate / K s⁻¹")
    p.add_argument("--t0", type=float, default=5.0, help="start temperature / K")
    p.add_argument("--tmax", type=float, default=300.0, help="end temperature / K")
    p.add_argument("--dT", type=float, default=0.25, help="temperature step / K")
    p.add_argument("--dwell", type=float, default=600.0, help="time between excitation and heating / s")
    p.add_argument("--p-rec", type=float, default=0.01, help="probability that a released carrier recombines")
    p.add_argument("--exp", default="", help="measured glow curve: T / K, intensity")
    p.add_argument("--out", default="", help="prefix of the output files (default tsl)")
    p.set_defaults(func=cmd_tsl)

    p = sub.add_parser("cg-lj", help="12-6 pair parameters of a CG model fitted to the all-atom bead RDFs and density by "
                       "short NPT runs (GROMACS); the analytic alternative to the IBI tables for current GROMACS")
    p.add_argument("--mapping", required=True, help="_mapping.json of cg-map")
    p.add_argument("--itp", required=True, help="CG itp of cg-bonded")
    p.add_argument("--target", required=True, help="mapped all-atom frames (.gro of cg-map --gro)")
    p.add_argument("--start", default="", help="CG start structure (default: first frame of --target)")
    p.add_argument("--temp", type=float, default=300.0, help="temperature of the all-atom MD / K")
    p.add_argument("--density", type=float, default=None, help="target density / g cm⁻³ (default: from --target)")
    p.add_argument("--state2", default="", help="second all-atom state point T:density (K:g cm⁻³) to fix the cohesion")
    p.add_argument("--iter", type=int, default=12, help="maximum iterations")
    p.add_argument("--ns", type=float, default=1.0, help="length of each NPT run / ns")
    p.add_argument("--every", type=int, default=4, help="use every n-th target frame")
    p.add_argument("--gmx", default="gmx", help="GROMACS command")
    p.add_argument("--nt", type=int, default=4, help="threads of mdrun")
    p.add_argument("--out", default="cg_lj", help="output folder")
    p.set_defaults(func=cmd_cg_lj)
