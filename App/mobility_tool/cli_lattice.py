# -*- coding: utf-8 -*-
"""Command-line front ends of 1.94 (lattice dynamics, band anisotropy and experiment checks from the literature on
high-mobility molecular semiconductors): adp-disorder, tlt-map, fet-check, mu-t."""
import json
import math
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
        if isinstance(o, tuple):
            return list(o)
        raise TypeError(type(o))
    with open(path, "w", encoding="utf-8") as fh:
        json.dump(obj, fh, indent=1, default=conv)
    return path


def _prefix(a, default):
    return a.out or default


# ------------------------------------------------------------------------------------------------ adp-disorder
def cmd_adp_disorder(a):
    from . import adpdisorder as AD
    r = AD.analyse(a.cif, T=a.temp, cutoff=a.cutoff, n_samples=a.samples, seed=a.seed, t_meas=a.t_meas,
                   scale=a.scale, use_h=a.with_h, pi=a.pi, min_J=a.min_j)
    print(AD.format_report(r))
    if a.tlt:
        _adp_tlt(a, r)
    pre = _prefix(a, os.path.splitext(a.cif)[0] + "_adp")
    _dump(r, pre + ".json")
    _adp_figure(r, pre + ".png")
    print(f"written: {pre}.json, {pre}.png")


def _adp_tlt(a, r):
    from .crystal import find_molecules, read_cif
    from .kmc import graph_from_crystal
    from .transport import _bonds, bond_index, tlt_mobility
    from .workflow import eht_couplings_for_crystal
    crys = read_cif(a.cif)
    mols = find_molecules(crys)
    _, coup = eht_couplings_for_crystal(crys, mols, a.cutoff, pi=a.pi, all_refs=True)
    from .cli import _eht_scale
    _eht_scale(a, coup)
    keep = tuple("abc".index(x) for x in a.plane)
    for car in ("hole", "electron"):
        g = graph_from_crystal(crys, mols, coup, a.cutoff, carrier=car, signed=True)
        keys = list(coup)                                # integer codes (group ids may be strings, v2.14.2)
        code = {gid: dict({car: float(i + 1)}, **({"fingerprint": coup[gid]["fingerprint"]}
                                                  if coup[gid].get("fingerprint") is not None else {}))
                for i, gid in enumerate(keys)}
        gc = graph_from_crystal(crys, mols, code, a.cutoff, carrier=car, signed=True)
        idx = bond_index(gc, keep)
        gid_of = [keys[int(round(gc["edges"][n][3] * 1000)) - 1] for n in idx]
        bonds = _bonds(g, keep)
        rel = {}
        for grp in r["groups"]:
            j = abs(grp[car]["J0_meV"])
            rel[grp["id"]] = (grp[car]["sigma_meV"] / j, grp[car]["sigma_lib_meV"] / j) if j > 1e-6 else (0.0, 0.0)
        L = a.size or max(8, int(round(np.sqrt(600 / g["n_sites"]))))
        sizes = tuple(L if i in keep else 1 for i in range(3))
        mus = []
        for b in (0, 1):
            sig = {k: rel.get(gid_of[k], (0.0, 0.0))[b] * abs(bonds[k][4]) for k in range(len(bonds))}
            t = tlt_mobility(g, a.temp, car, sig, a.htau / 1000, sizes, keep, a.realizations)
            mus.append(float(np.sort(np.linalg.eigvalsh(t["mu_tensor_cm2_Vs"]))[-1]))
        r.setdefault("tlt", {})[car] = {"mu_upper_sigma": mus[0], "mu_lower_sigma": mus[1], "hbar_tau_meV": a.htau,
                                        "plane": a.plane}
        print(f"TLT {car} ({a.plane}, ħ/τ = {a.htau:g} meV): μ_max = {mus[0]:.3g} (independent molecules) … "
              f"{mus[1]:.3g} cm²/Vs (librations only)")


def _adp_figure(r, path):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from .adpdisorder import KEYS
    fig, axs = plt.subplots(1, 2, figsize=(10, 4))
    for k, car in enumerate(("hole", "electron")):
        ax = axs[k]
        gs = [g for g in r["groups"] if abs(g[car]["J0_meV"]) >= r["min_J_meV"]]
        if not gs:
            continue
        bottom = np.zeros(len(gs))
        x = np.arange(len(gs))
        for j, key in enumerate(KEYS):
            v = np.array([max(g[car].get("shares", {}).get(key, 0.0), 0.0) * g[car]["sigma_meV"] ** 2 for g in gs])
            ax.bar(x, v, bottom=bottom, label=key, color=f"C{j}")
            bottom += v
        ax.set_xticks(x)
        ax.set_xticklabels([f"{g['id']}\n{g['r_centroid_A']:.1f} Å" for g in gs], fontsize=8)
        ax.set_ylabel("σ_J² (meV²)")
        ax.set_title(f"{car}: σ/J̄ {r['summary'][car]['sigma_over_J_lib']:.2f}–{r['summary'][car]['sigma_over_J']:.2f}"
                     if r["summary"].get(car) else car)
        ax.legend(fontsize=7)
    fig.tight_layout()
    fig.savefig(path, dpi=150)
    plt.close(fig)


# ------------------------------------------------------------------------------------------------ tlt-map
def cmd_tlt_map(a):
    from . import tltmap as TM
    from .crystal import find_molecules, read_cif
    crys = read_cif(a.cif)
    mols = find_molecules(crys)
    neigh, a_atoms = TM.layer_neighbours(crys, mols, a.plane, a.cutoff, pi=a.pi)
    from . import ehtscale as ES
    k = ES.parse(a.eht_scale)
    if not ES.is_unit(k):
        print(f"  couplings: {ES.label(k)}")
    sig = a.sigma
    if a.adp_json:
        d = json.load(open(a.adp_json, encoding="utf-8"))
    out = {"cif": a.cif, "plane": a.plane, "carriers": {}}
    print(f"{a.cif}: transport plane {a.plane}, {len(neigh)} in-plane neighbours of molecule 1")
    for car in a.carrier:
        an = TM.anisotropy(neigh, a_atoms, car, a.min_frac, a.pi)
        sc = k[car]
        for key in ("J_a", "J_b", "J_c", "J_bar"):
            an[key] *= sc
        s = sig
        if a.adp_json and d.get("summary", {}).get(car):
            s = d["summary"][car]["sigma_over_J_mid"]
        print(f"{car}: J_a {an['J_a']:.1f}, J_b {an['J_b']:.1f}, J_c {an['J_c']:.1f} meV; J̄ = {an['J_bar']:.1f} meV")
        print(f"  Θ = {an['theta']:.3f} (ideal {TM.THETA0:.3f}), φ = {an['phi']:.3f} (ideal 0.785; φ and π/2 − φ "
              "are equivalent)")
        if not an["loop"]:
            print("  no closed triangle of strong couplings: (quasi) one-dimensional transport layer")
        else:
            print("  loop sign: " + ("FRUSTRATED (one bond antibonding at the band edge; Θ > π/2)" if an["frustrated"]
                                     else "unfrustrated (all bonds bonding at the band edge)"))
        g = None
        if not a.no_tlt:
            g = TM.ideal_gain(an, a.temp, s, a.htau, a.size, a.realizations)
            if g:
                print(f"  TLT on the model lattice (σ/J = {s:.2f}, ħ/τ = {a.htau:g} meV): μ̄ = "
                      f"{g['actual']['mu_mean']:.3g} cm²/Vs; unfrustrated ×{g['gain_unfrustrated']:.2f}; "
                      f"isotropic ideal ×{g['gain_ideal']:.2f}")
                hint = ("packing anisotropy" if g["gain_ideal"] > 2 else "dynamic disorder (σ/J)")
                print(f"  → the larger lever for this crystal: {hint}")
        out["carriers"][car] = {"map": an, "tlt": g, "sigma_over_J": s}
    refs = TM.ref_rows(a.ref or os.path.basename(a.cif))
    if a.ref or refs != TM.REF_FRATINI2020:
        print("reference values (Fratini et al., Nat. Mater. 19, 491 (2020), Table 1; holes):")
        print(f"  {'material':<16}{'J̄/meV':>8}{'σ/J':>7}{'Θ':>7}{'φ':>7}{'ħω₀/meV':>9}")
        for r in refs:
            print(f"  {r[0]:<16}{r[1]:8.1f}{r[2]:7.2f}{r[3]:7.3f}{r[4]:7.3f}"
                  + (f"{r[5]:9.2f}" if r[5] is not None else f"{'':9}") + f"  {r[6]}")
        out["reference"] = refs
    pre = _prefix(a, os.path.splitext(a.cif)[0] + "_tltmap")
    _dump(out, pre + ".json")
    _map_figure(out, refs, pre + ".png")
    print(f"written: {pre}.json, {pre}.png")


def _map_figure(out, refs, path):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from .tltmap import REF_FRATINI2020, THETA0
    fig, ax = plt.subplots(figsize=(5.5, 4.5))
    for r in REF_FRATINI2020:
        ax.plot(min(r[4], math.pi / 2 - r[4]), r[3], "o", color="0.75", ms=5)
    for r in refs if refs != REF_FRATINI2020 else []:
        ax.plot(min(r[4], math.pi / 2 - r[4]), r[3], "o", color="C1", ms=6)
        ax.annotate(r[0], (min(r[4], math.pi / 2 - r[4]), r[3]), fontsize=7)
    for k, (car, c) in enumerate(out["carriers"].items()):
        m = c["map"]
        ax.plot(m["phi"], m["theta"], "*", ms=14, color=f"C{2 * k}", label=car)
    ax.plot(math.pi / 4, THETA0, "P", color="k", ms=10, label="isotropic ideal")
    ax.axhline(math.pi / 2, color="0.5", ls="--", lw=0.8)
    ax.text(0.02, math.pi / 2 + 0.05, "frustrated ↑", fontsize=8)
    ax.set_xlabel("φ (folded to 0 … π/4)")
    ax.set_ylabel("Θ")
    ax.set_xlim(-0.03, math.pi / 4 + 0.05)
    ax.set_ylim(0, math.pi)
    ax.legend(fontsize=8)
    fig.tight_layout()
    fig.savefig(path, dpi=150)
    plt.close(fig)


# ------------------------------------------------------------------------------------------------ fet-check
def cmd_fet_check(a):
    from . import fetcheck as FC
    ci = FC.capacitance(a.ci, a.eps, a.thickness)
    VG, ID = FC.read_table(a.transfer)
    r = FC.analyse(VG, ID, a.length, a.width, ci, a.mode, a.vd, a.window)
    print(f"{a.transfer}: {len(VG)} points, {a.mode} regime, L/W = {a.length:g}/{a.width:g} μm, "
          f"C_i = {ci:.3g} nF/cm²")
    print(f"  peak μ = {r['mu_claimed']:.3g} cm²/Vs at V_G = {r['VG_claimed']:.1f} V; V_th = {r['Vth']:.1f} V")
    print(f"  μ at the highest 20 % of |V_G| = {r['mu_high_VG']:.3g} cm²/Vs")
    print(f"  reliability factor r = {r['r']:.2f} → effective mobility μ_eff = {r['mu_eff']:.3g} cm²/Vs "
          "(the value to compare with calculations)")
    for w in r["warnings"]:
        print(f"  [warning] {w}")
    tl = None
    if a.tlm:
        tl = FC.tlm(a.tlm, a.width, ci, a.vg_tlm, a.vth if a.vth is not None else r["Vth"])
        print(f"TLM ({len(tl['L_um'])} lengths, V_G = {tl['VG']:g} V, R² = {tl['R2']:.3f}): R_c W = "
              f"{tl['Rc_W_ohm_cm']:.3g} Ω cm, intrinsic μ = {tl['mu_intrinsic']:.3g} cm²/Vs; contacts take half "
              f"of the resistance at L = {tl['L_half_um']:.3g} μm")
        r["tlm"] = tl
    pre = _prefix(a, os.path.splitext(a.transfer)[0] + "_fet")
    _dump(r, pre + ".json")
    FC.figure(r, pre + ".png", tl)
    print(f"written: {pre}.json, {pre}.png")


# ------------------------------------------------------------------------------------------------ mu-t
def cmd_mu_t(a):
    from . import mut as MT
    series = []
    for kind, items in (("calc", a.calc), ("exp", a.exp)):
        for it in items:
            name, path = it.split("=", 1) if "=" in it and not os.path.exists(it) else (os.path.basename(it), it)
            T, mu = MT.read_series(path)
            f = MT.fit(T, mu, a.tmin, a.tmax)
            series.append({"name": name, "kind": kind, "file": path, "T": T.tolist(), "mu": mu.tolist(), "fit": f})
    if not series:
        raise SystemExit("give at least one series with --calc or --exp")
    print(f"{'series':<20}{'kind':>6}{'T range/K':>14}{'n':>8}{'R²':>7}{'E_a/meV':>9}{'R²':>7}  signature")
    for s in series:
        f = s["fit"]
        print(f"{s['name']:<20}{s['kind']:>6}{f['T_range'][0]:>7.0f}–{f['T_range'][1]:<6.0f}{f['n']:8.2f}"
              f"{f['R2_power']:7.3f}{1000 * f['Ea_eV']:9.1f}{f['R2_arrhenius']:7.3f}  {f['signature']}")
    calc = [s for s in series if s["kind"] == "calc"]
    exp = [s for s in series if s["kind"] == "exp"]
    comps = []
    for c in calc:
        for e in exp:
            cp = MT.compare(c["fit"], e["fit"])
            cp.update({"calc": c["name"], "exp": e["name"]})
            comps.append(cp)
            line = (f"{c['name']} vs {e['name']}: Δn = {cp['delta_n']:+.2f}, ΔE_a = {cp['delta_Ea_meV']:+.0f} meV, "
                    + ("same signature" if cp["same_signature"] else "DIFFERENT signature"))
            if "ratio_300" in cp:
                line += f", μ_calc/μ_exp(300 K) = {cp['ratio_300']:.2g}"
            print(line)
            if not cp["same_signature"] and c["fit"]["signature"] == "band-like":
                print("  the calculation is band-like but the measurement is not: traps, grain boundaries or "
                      "contact effects in the device are not in the model (check the device with fet-check)")
    pre = a.out or "mu_t"
    _dump({"series": series, "comparisons": comps}, pre + ".json")
    MT.figure(series, pre + ".png")
    print(f"written: {pre}.json, {pre}.png")


# ------------------------------------------------------------------------------------------------ parsers
def add_parsers(sub):
    p = sub.add_parser("adp-disorder", help="Dynamic disorder of the transfer integrals from the measured atomic "
                       "displacement parameters of the CIF: rigid-body TLS fit, sampling at the target temperature, "
                       "EHT couplings; bounds of σ_J and its shares by motion")
    p.add_argument("cif", help="single-crystal CIF with anisotropic displacement parameters (U_ij)")
    p.add_argument("--temp", type=float, default=300.0, help="target temperature / K")
    p.add_argument("--t-meas", type=float, default=None,
                   help="measurement temperature / K (default: from the CIF, else 293 K)")
    p.add_argument("--scale", type=float, default=None,
                   help="amplitude scale factor instead of T/T_meas (e.g. 1 to keep the measured amplitudes)")
    p.add_argument("--samples", type=int, default=100, help="samples per dimer and bound")
    p.add_argument("--cutoff", type=float, default=4.0, help="neighbour search: shortest atom distance / Å")
    p.add_argument("--min-j", type=float, default=2.0, help="leave out pairs with |J| below this / meV")
    p.add_argument("--with-h", action="store_true", help="include hydrogen atoms (isotropic U) in the TLS fit")
    p.add_argument("--pi", action="store_true", help="use the highest occupied / lowest unoccupied π orbitals")
    p.add_argument("--seed", type=int, default=7, help="random seed")
    p.add_argument("--tlt", action="store_true", help="also run transient localization with the σ of every bond "
                   "(both bounds)")
    p.add_argument("--plane", default="ab", help="--tlt: transport plane")
    p.add_argument("--htau", type=float, default=5.0, help="--tlt: ħ/τ / meV")
    p.add_argument("--size", type=int, default=0, help="--tlt: supercell size (0: automatic)")
    p.add_argument("--realizations", type=int, default=10, help="--tlt: disorder realizations")
    p.add_argument("--eht-scale", default="1", help="--tlt: scale of the EHT couplings (as in tlt)")
    p.add_argument("--out", default="", help="prefix of the JSON and figure")
    p.set_defaults(func=cmd_adp_disorder)

    p = sub.add_parser("tlt-map", help="Band anisotropy map of the transport layer: J̄, Θ, φ, loop sign (frustrated "
                       "or not), transient-localization gain of the isotropic ideal and literature values")
    p.add_argument("cif", help="crystal structure")
    p.add_argument("--plane", default="ab", help="transport plane (ab, bc, ac)")
    p.add_argument("--carrier", nargs="+", choices=("hole", "electron"), default=["hole", "electron"],
                   help="carriers")
    p.add_argument("--cutoff", type=float, default=4.0, help="neighbour search: shortest atom distance / Å")
    p.add_argument("--min-frac", type=float, default=0.1, help="couplings below this fraction of the largest are "
                   "not used for the triangle")
    p.add_argument("--sigma", type=float, default=0.3, help="σ_J/J for the model TLT")
    p.add_argument("--adp-json", default="", help="take σ_J/J from adp-disorder (geometric mean of the bounds)")
    p.add_argument("--htau", type=float, default=5.0, help="ħ/τ / meV for the model TLT")
    p.add_argument("--temp", type=float, default=300.0, help="temperature / K")
    p.add_argument("--size", type=int, default=24, help="model lattice size")
    p.add_argument("--realizations", type=int, default=8, help="disorder realizations")
    p.add_argument("--no-tlt", action="store_true", help="only the map, no model TLT")
    p.add_argument("--eht-scale", default="bench", help="scale of the EHT couplings for J̄ and the model TLT (default "
                   "bench: scaled to DFT dimer projection, comparable with the literature values; 1: unscaled)")
    p.add_argument("--ref", default="", help="show literature values of this material (e.g. rubrene, pentacene, "
                   "C8-BTBT; 'all' for the whole table)")
    p.add_argument("--pi", action="store_true", help="use the highest occupied / lowest unoccupied π orbitals")
    p.add_argument("--out", default="", help="prefix of the JSON and figure")
    p.set_defaults(func=cmd_tlt_map)

    p = sub.add_parser("fet-check", help="Reliability of a measured transistor mobility before comparing it with "
                       "calculations: μ(V_G), reliability factor r and μ_eff, threshold, kink warning; contact "
                       "resistance and intrinsic mobility from several channel lengths")
    p.add_argument("transfer", help="transfer curve: table V_G (V), I_D (A)")
    p.add_argument("--mode", choices=("sat", "lin"), default="sat", help="saturation or linear regime")
    p.add_argument("--vd", type=float, default=None, help="drain voltage / V (linear regime)")
    p.add_argument("--length", type=float, required=True, help="channel length L / μm")
    p.add_argument("--width", type=float, required=True, help="channel width W / μm")
    p.add_argument("--ci", type=float, default=None, help="gate capacitance / nF cm⁻²")
    p.add_argument("--eps", type=float, default=None, help="dielectric constant of the gate insulator")
    p.add_argument("--thickness", type=float, default=None, help="gate insulator thickness / nm")
    p.add_argument("--window", type=int, default=2, help="points on each side for the smoothed derivative")
    p.add_argument("--tlm", default="", help="table L_um, R_on_ohm of devices with different channel lengths")
    p.add_argument("--vg-tlm", type=float, default=-40.0, help="--tlm: gate voltage of the resistances / V")
    p.add_argument("--vth", type=float, default=None, help="--tlm: threshold voltage / V (default: from the "
                   "transfer curve)")
    p.add_argument("--out", default="", help="prefix of the JSON and figure")
    p.set_defaults(func=cmd_fet_check)

    p = sub.add_parser("mu-t", help="Temperature dependence of calculated and measured mobilities: power-law "
                       "exponent n (μ ∝ T^−n), activation energy, band-like or activated, comparison")
    p.add_argument("--calc", nargs="*", default=[], help="calculated series: [name=]file (table T, μ or JSON rows)")
    p.add_argument("--exp", nargs="*", default=[], help="measured series: [name=]file (table T, μ)")
    p.add_argument("--tmin", type=float, default=0.0, help="lowest temperature of the fits / K")
    p.add_argument("--tmax", type=float, default=1e9, help="highest temperature of the fits / K")
    p.add_argument("--out", default="", help="prefix of the JSON and figure")
    p.set_defaults(func=cmd_mu_t)
