# -*- coding: utf-8 -*-
"""solvato and pl-aniso (v2.5): solvent / host polarity and fluorescence anisotropy."""
import csv
import json
import math
import os

import numpy as np

from .i18n import tr_cli as _t

T_DIP = "{k}: |μ| = {m:.2f} D ({f})"
T_ALIGN = "  excited-state dipole rotated into the ground-state frame (heavy-atom RMSD {r:.2f} Å)"
T_NOALIGN = "  [note] geometries not superposable (different atoms): dipoles taken as given in their own frames"
T_RAD = "cavity radius a = {a:.2f} Å ({src})"
T_DMU = "|Δμ| = {d:.2f} D; Lippert–Mataga slope 2|Δμ|²/a³ = {s:.0f} cm⁻¹ per unit Δf"
T_HEAD = "\n{m:<18s} {e:>6s} {n:>6s} {f:>7s} {a:>9s} {p:>9s} {s:>9s}{t}"
T_ROW = "{m:<18s} {e:6.2f} {n:6.3f} {f:7.3f} {a:>9s} {p:>9s} {s:>9s}{t}"
T_EXPFIT = ("\nmeasured series ({n} media): Stokes shift = {m:.0f}·Δf + {c:.0f} cm⁻¹ (R² {r2:.3f}) → |Δμ| = {d:.2f}{se} D "
            "for a = {a:.2f} Å")
T_CMP = "  {k}: calc − exp offset {o:+.0f} meV (functional error, constant), trend RMS after the offset {r:.0f} meV ({n} media)"
T_DMUCMP = "  |Δμ| calculated {c:.2f} D, from the measured slope {x:.2f} D (ratio {q:.2f})"
A_DMU_LO = ("  → the calculated |Δμ| is smaller than measured: the excited state is less charge-transfer than in "
            "solution (functional with too much exact exchange, or the S1 geometry is not relaxed in a polar medium)")
A_DMU_HI = ("  → the calculated |Δμ| is larger than measured: excess charge-transfer character (too little exact "
            "exchange) or a cavity radius that is too small")
A_DMU_OK = "  → calculated and measured |Δμ| agree within 20 %"
T_DEST = "  ΔE_ST from {lo} to {hi}: {a:+.0f} → {b:+.0f} meV (T1 dipole {mt:.2f} D)"
T_R0 = "β (absorbing vs emitting transition dipole) = {b:.1f}°, r₀ = {r:.3f}"
T_PERRIN = "  {m:<16s} η = {e:7.2f} cP  θ_rot = {t:8.3g} ns  τ = {tau:.3g} ns  r = {r:.3f}"
T_FILM = "  {w:6.2f} wt%  {c:8.4f} nm⁻³  P(self) = {p:.3f}  r = {r:.3f}"
T_EXPR = "  measured {s}: r = {r:.3f}{x}"
T_EXPR0 = "  measured r₀ (rigid, dilute) {r:.3f} → β = {b}; calculated β {c:.1f}°"
T_R0FIT = "  homo-transfer Förster radius fitted to the measured film series: R₀ = {r:.2f} nm (given {g})"
A_S2 = "  → β > 54.7° gives r₀ < 0: the absorbing state is not the emitting one (S2 or higher band excited)"


def _vec(s):
    p = [float(v) for v in s.replace(";", ",").split(",") if v.strip()]
    if len(p) == 1:
        return np.array([0.0, 0.0, p[0]])
    if len(p) == 3:
        return np.array(p)
    raise ValueError(f"dipole '{s}': give |μ| (D) or x,y,z (D)")


def _media(a):
    from . import photosolv as P
    names = []
    if a.solvents:
        names += [s for s in a.solvents.split(",") if s.strip()]
    if getattr(a, "host", ""):
        names += [s for s in a.host.split(",") if s.strip()]
    if not names:
        names = list(P.DEFAULT_SERIES)
    return [P.medium(s) for s in names]


def cmd_solvato(a):
    from . import photosolv as P
    out = a.out or "solvato"
    geo_g = geo_e = None
    mu_g = mu_e = mu_t = None
    rep = {"inputs": {k: v for k, v in vars(a).items() if k != "func" and isinstance(v, (str, int, float, bool))}}
    if a.mu_g:
        mu_g = _vec(a.mu_g)
    elif a.s0:
        mu_g, geo_g, src = P.read_dipole(a.s0)
        print(_t(T_DIP).format(k="μ_g", m=np.linalg.norm(mu_g), f=os.path.basename(a.s0)))
    if a.mu_e:
        mu_e = _vec(a.mu_e)                         # a scalar is placed along z, parallel to a scalar μ_g
    elif a.s1:
        mu_e, geo_e, src = P.read_dipole(a.s1)
        print(_t(T_DIP).format(k="μ_e", m=np.linalg.norm(mu_e), f=os.path.basename(a.s1)))
        if geo_g is not None:
            v, rmsd = P.to_frame(mu_e, geo_e, geo_g)
            if rmsd is None:
                print(_t(T_NOALIGN))
            else:
                mu_e = v
                print(_t(T_ALIGN).format(r=rmsd))
    if mu_g is None or mu_e is None:
        raise ValueError("ground- and excited-state dipoles are needed: --s0/--s1 outputs or --mu-g/--mu-e")
    if a.mu_t:
        mu_t = _vec(a.mu_t)
    elif a.t1_mode == "ct":
        mu_t = mu_e.copy()
    elif a.t1_mode == "le":
        mu_t = mu_g.copy()
    e_abs = a.e_abs
    if e_abs is None and a.td_s0:
        e_abs = P.read_s1_energy(a.td_s0)[0]
    e_em = a.e_em
    if e_em is None and a.td_s1:
        e_em = P.read_s1_energy(a.td_s1)[0]
    e_t1 = a.e_t1
    if e_t1 is None and a.td_s1:
        e_t1 = P.read_t1_energy(a.td_s1)
    if a.radius:
        rad, rsrc = a.radius, "given"
    else:
        geo = geo_g or geo_e
        mass = a.mass or (P.mol_mass(geo[0]) if geo else None)
        if mass is None:
            raise ValueError("cavity radius: give --radius (Å) or --mass (g/mol), or outputs with a geometry")
        rad = P.onsager_radius(mass, a.density)
        rsrc = f"M = {mass:.1f} g/mol, ρ = {a.density:g} g/cm³"
    print(_t(T_RAD).format(a=rad, src=_t(rsrc)))
    media = _media(a)
    pred = P.solvato_predict(e_abs, e_em, mu_g, mu_e, rad, media, mu_t=mu_t, e_t0=e_t1, relax=a.relax, electronic=a.electronic)
    print(_t(T_DMU).format(d=pred["dmu_D"], s=pred["lm_slope_cm"]))
    has_t = any("dEST_meV" in r for r in pred["rows"])
    unit = "nm" if (e_abs is not None or e_em is not None) else "meV"
    print(_t(T_HEAD).format(m=_t("medium"), e="ε", n="n", f="Δf", a=f"abs/{unit}", p=f"PL/{unit}",
                            s="Stokes/cm⁻¹", t="   ΔE_ST/meV" if has_t else ""))
    for r in pred["rows"]:
        fa = f"{r['E_abs_nm']:.1f}" if r.get("E_abs_nm") else f"{r['shift_abs_meV']:+.0f}"
        fp = f"{r['E_em_nm']:.1f}" if r.get("E_em_nm") else f"{r['shift_em_meV']:+.0f}"
        fs = f"{r['stokes_cm']:.0f}" if "stokes_cm" in r else f"{r['stokes_shift_change_meV'] * 8.0655:+.0f}"
        print(_t(T_ROW).format(m=r["medium"], e=r["eps"], n=r["n"], f=r["delta_f"], a=fa, p=fp, s=fs,
                               t=f"   {r['dEST_meV']:+9.0f}" if "dEST_meV" in r else ""))
    if has_t:
        rr = [r for r in pred["rows"] if "dEST_meV" in r]
        lo, hi = min(rr, key=lambda r: r["eps"]), max(rr, key=lambda r: r["eps"])
        print(_t(T_DEST).format(lo=lo["medium"], hi=hi["medium"], a=lo["dEST_meV"], b=hi["dEST_meV"],
                                mt=float(np.linalg.norm(mu_t))))
    rep.update({"radius_A": rad, "mu_g_D": mu_g.tolist(), "mu_e_D": mu_e.tolist(),
                "mu_t_D": None if mu_t is None else mu_t.tolist(), "E_abs0_eV": e_abs, "E_em0_eV": e_em,
                "E_T10_eV": e_t1, "relax": a.relax, **pred})
    exp = None
    if a.exp:
        exp = P.read_exp_series(a.exp)
        fit = P.fit_exp_series(exp, rad)
        rep["exp"] = {"rows": exp, "fit": fit}
        if "stokes" in fit:
            s = fit["stokes"]
            se = f" ± {fit['dmu_se_D']:.2f}" if "dmu_se_D" in fit else ""
            print(_t(T_EXPFIT).format(n=s["n"], m=s["slope_cm"], c=s["intercept_cm"], r2=s["r2"], d=fit["dmu_D"],
                                      se=se, a=rad))
            q = pred["dmu_D"] / fit["dmu_D"] if fit["dmu_D"] > 0 else float("nan")
            rep["exp"]["dmu_ratio"] = q
            print(_t(T_DMUCMP).format(c=pred["dmu_D"], x=fit["dmu_D"], q=q))
            print(_t(A_DMU_OK if 0.8 <= q <= 1.2 else (A_DMU_LO if q < 0.8 else A_DMU_HI)))
        # predictions in the measured media for the comparison
        mm = [(e["medium"], e["eps"], e["n"], None) for e in exp]
        pe = P.solvato_predict(e_abs, e_em, mu_g, mu_e, rad, mm, mu_t=mu_t, e_t0=e_t1, relax=a.relax, electronic=a.electronic)
        cmp_ = P.compare_series(pe["rows"], exp)
        rep["exp"]["compare"] = cmp_
        rep["exp"]["pred_rows"] = pe["rows"]
        for k, v in cmp_.items():
            print(_t(T_CMP).format(k=_t({"E_abs": "absorption peak", "E_em": "emission peak"}[k]), o=v["offset_meV"],
                                   r=v["rms_trend_meV"], n=v["n"]))
    with open(out + ".json", "w", encoding="utf-8") as fh:
        json.dump(rep, fh, indent=1, default=float)
    with open(out + ".csv", "w", newline="", encoding="utf-8") as fh:
        w = csv.writer(fh)
        keys = ["medium", "eps", "n", "delta_f", "E_abs_eV", "E_abs_nm", "E_em_eV", "E_em_nm", "stokes_cm",
                "shift_abs_meV", "shift_em_meV", "E_T1_eV", "dEST_meV"]
        w.writerow(keys)
        for r in pred["rows"]:
            w.writerow(["" if r.get(k) is None else (f"{r[k]:.6g}" if isinstance(r[k], float) else r[k]) for k in keys])
    figs = _plot_solvato(out, pred, exp, rad)
    print(_t("Wrote {f}").format(f=", ".join([out + ".json", out + ".csv"] + figs)))


def _plot_solvato(out, pred, exp, rad):
    try:
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
    except Exception:  # noqa: BLE001
        return []
    from . import photosolv as P
    fig, ax = plt.subplots(figsize=(5.2, 4))
    x = np.array([r["delta_f"] for r in pred["rows"]])
    if all("stokes_cm" in r for r in pred["rows"]):
        y = np.array([r["stokes_cm"] for r in pred["rows"]])
        lab = "calculated"
    else:
        y = np.array([r["stokes_shift_change_meV"] * 8.0655 for r in pred["rows"]])
        lab = "calculated (change)"
    o = np.argsort(x)
    ax.plot(x[o], y[o], "-o", color="#2F6DB5", label=lab, ms=4)
    if exp:
        pts = [e for e in exp if e["E_abs_eV"] is not None]
        if pts:
            xe = [e["delta_f"] for e in pts]
            ye = [(e["E_abs_eV"] - e["E_em_eV"]) * P.CM_PER_EV for e in pts]
            ax.plot(xe, ye, "s", color="#B0417A", label="measured")
            for e, xx, yy in zip(pts, xe, ye):
                ax.annotate(e["medium"], (xx, yy), fontsize=7, xytext=(3, 3), textcoords="offset points")
    ax.set_xlabel("Δf = (ε−1)/(2ε+1) − (n²−1)/(2n²+1)")
    ax.set_ylabel("Stokes shift / cm⁻¹")
    ax.set_title("Lippert–Mataga plot" + f" (a = {rad:.1f} Å)", fontsize=10)
    ax.legend(fontsize=8)
    fig.tight_layout()
    f = out + "_lippert.png"
    fig.savefig(f, dpi=150)
    plt.close(fig)
    return [f]


# ---------------------------------------------------------------------------------------------- pl-aniso
def cmd_pl_aniso(a):
    from . import photosolv as P
    from .orientation import read_tdm_log
    out = a.out or "pl_aniso"
    rep = {"inputs": {k: v for k, v in vars(a).items() if k != "func" and isinstance(v, (str, int, float, bool))}}
    sym = None
    if a.beta is not None:
        beta = a.beta
    else:
        if not (a.abs_log and a.em_log):
            raise ValueError("give --abs-log and --em-log (TD outputs at the S0 and S1 geometries) or --beta")
        s_a, X_a, mu_a, f_a = read_tdm_log(a.abs_log, a.abs_state)
        s_e, X_e, mu_e, f_e = read_tdm_log(a.em_log, 1)
        sym = s_a
        v, rmsd = P.to_frame(mu_e, (s_e, X_e), (s_a, X_a))
        if rmsd is None:
            raise ValueError("the two outputs do not hold the same atoms in the same order: cannot superpose them")
        c = abs(float(v @ mu_a) / (np.linalg.norm(v) * np.linalg.norm(mu_a)))
        beta = math.degrees(math.acos(min(c, 1.0)))
        rep.update({"mu_abs_au": mu_a.tolist(), "mu_em_au": v.tolist(), "f_abs": f_a, "f_em": f_e,
                    "rmsd_A": rmsd, "abs_state": a.abs_state})
        print(_t(T_ALIGN).format(r=rmsd))
    r0 = P.r0_from_beta(beta)
    rep.update({"beta_deg": beta, "r0": r0})
    print(_t(T_R0).format(b=beta, r=r0))
    if r0 < 0:
        print(_t(A_S2))
    mass = a.mass or (P.mol_mass(sym) if sym else None)
    vol = a.volume or (mass / (a.mol_density * P.NA) * 1e24 if mass else None)
    # solution: Perrin
    sol = []
    if a.tau and a.solvents:
        if vol is None:
            raise ValueError("solution anisotropy needs the molecular volume: --volume (Å³) or --mass")
        print(_t("\nsolution (Perrin, sphere V = {v:.0f} Å³, T = {t:g} K):").format(v=vol, t=a.temp))
        for s in a.solvents.split(","):
            name, eps, n, eta = P.medium(s)
            if eta is None:
                continue
            th = P.rot_time_ns(eta, vol, a.temp)
            r = P.perrin(r0, a.tau, th)
            sol.append({"medium": name, "eta_cP": eta, "theta_ns": th, "tau_ns": a.tau, "r": r})
            print(_t(T_PERRIN).format(m=name, e=eta, t=th, tau=a.tau, r=r))
    rep["solution"] = sol
    film = []
    if a.wt:
        if not a.r0_homo:
            raise ValueError("film series: give --r0-homo (Förster radius between identical molecules / nm; fret)")
        if mass is None:
            raise ValueError("film series needs --mass (g/mol) or a TD output with the geometry")
        print(_t("\nrigid film (energy migration, R₀ = {r:g} nm, ρ = {d:g} g/cm³{th}):").format(
            r=a.r0_homo, d=a.film_density, th=f", Θ = {a.theta:g}" if a.theta is not None else ""))
        for w in [float(x) for x in a.wt.split(",") if x.strip()]:
            c = P.number_density_nm3(w / 100, mass, a.film_density)
            ps, p2 = P.migration_walk(c, a.r0_homo, n_walk=a.walks, theta_fr=a.theta, seed=a.seed)
            film.append({"wt_percent": w, "conc_nm3": c, "P_self": ps, "P2": p2, "r": r0 * p2})
            print(_t(T_FILM).format(w=w, c=c, p=ps, r=r0 * p2))
    rep["film"] = film
    if a.exp_r:
        ex = P.read_exp_aniso(a.exp_r)
        rep["exp"] = {"rows": ex}
        print()
        for e in ex:
            x = f" ({e['wt_percent']:g} wt%)" if e["wt_percent"] is not None else ""
            print(_t(T_EXPR).format(s=e["sample"], r=e["r"], x=x))
        rig = [e for e in ex if e["wt_percent"] is not None and e["wt_percent"] <= 0.5] or \
              [e for e in ex if "rigid" in str(e["sample"]).lower() or "r0" in str(e["sample"]).lower()]
        if rig:
            r0x = max(e["r"] for e in rig)
            bx = P.beta_from_r0(r0x)
            rep["exp"]["r0"] = r0x
            rep["exp"]["beta_deg"] = bx
            print(_t(T_EXPR0).format(r=r0x, b="—" if bx is None else f"{bx:.1f}°", c=beta))
        fs = [e for e in ex if e["wt_percent"] is not None and e["wt_percent"] > 0.5]
        if len(fs) >= 2 and mass:
            master = P.p2_master(a.theta, a.seed)
            ref0 = rep["exp"].get("r0", r0)
            best = None
            for r0h in np.arange(0.5, 8.001, 0.05):
                err = sum((ref0 * P.p2_interp(master, P.number_density_nm3(e["wt_percent"] / 100, mass,
                                                                            a.film_density) * r0h ** 3) - e["r"]) ** 2
                          for e in fs)
                if best is None or err < best[1]:
                    best = (float(r0h), err)
            rep["exp"]["r0_homo_fit_nm"] = best[0]
            rep["exp"]["fit_rms_r"] = math.sqrt(best[1] / len(fs))
            print(_t(T_R0FIT).format(r=best[0], g="—" if not a.r0_homo else f"{a.r0_homo:g} nm"))
    with open(out + ".json", "w", encoding="utf-8") as fh:
        json.dump(rep, fh, indent=1, default=float)
    figs = _plot_aniso(out, rep)
    print(_t("Wrote {f}").format(f=", ".join([out + ".json"] + figs)))



def _plot_aniso(out, rep):
    if not rep.get("film"):
        return []
    try:
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
    except Exception:  # noqa: BLE001
        return []
    fig, ax = plt.subplots(figsize=(5, 3.8))
    w = [f["wt_percent"] for f in rep["film"]]
    ax.semilogx(w, [f["r"] for f in rep["film"]], "-o", color="#2F6DB5", label="calculated", ms=4)
    ex = [e for e in (rep.get("exp") or {}).get("rows", []) if e["wt_percent"]]
    if ex:
        ax.semilogx([e["wt_percent"] for e in ex], [e["r"] for e in ex], "s", color="#B0417A", label="measured")
    ax.axhline(rep["r0"], color="0.6", ls="--", lw=0.8)
    ax.set_xlabel("wt%")
    ax.set_ylabel("r")
    ax.set_title("Fluorescence anisotropy vs concentration", fontsize=10)
    ax.legend(fontsize=8)
    fig.tight_layout()
    f = out + "_film.png"
    fig.savefig(f, dpi=150)
    plt.close(fig)
    return [f]


def add_parsers(sub):
    p = sub.add_parser("solvato", help="Solvatochromism and host polarity: absorption and emission peaks, Stokes "
                       "shift and ΔE_ST in solvents or rigid hosts from the ground- and excited-state dipoles "
                       "(reaction field in a spherical cavity); fit of a measured solvent series (Lippert–Mataga)")
    g = p.add_argument_group("dipoles and energies")
    g.add_argument("--s0", default="", help="ground-state output (Gaussian / ORCA): dipole and geometry")
    g.add_argument("--s1", default="", help="excited-state output with the relaxed S1 density (TD optimization): "
                   "dipole and geometry")
    g.add_argument("--mu-g", default="", help="ground-state dipole / D (|μ| or x,y,z) instead of --s0")
    g.add_argument("--mu-e", default="", help="excited-state dipole / D (|μ| or x,y,z) instead of --s1")
    g.add_argument("--td-s0", default="", help="TD output at the S0 geometry: vertical absorption energy of S1")
    g.add_argument("--td-s1", default="", help="TD output at the S1 geometry: vertical emission energy (and T1)")
    g.add_argument("--e-abs", type=float, default=None, help="gas-phase vertical absorption energy / eV")
    g.add_argument("--e-em", type=float, default=None, help="gas-phase vertical emission energy / eV")
    g.add_argument("--e-t1", type=float, default=None, help="gas-phase T1 energy / eV (for ΔE_ST)")
    g.add_argument("--t1-mode", choices=["none", "le", "ct"], default="none",
                   help="dipole of T1: le = like the ground state (locally excited), ct = like S1 (charge transfer)")
    g.add_argument("--mu-t", default="", help="T1 dipole / D (|μ| or x,y,z), overrides --t1-mode")
    m = p.add_argument_group("media")
    m.add_argument("--solvents", default="", help="comma list of solvents or name:eps:n (default: eight solvents "
                   "from cyclohexane to acetonitrile)")
    m.add_argument("--host", default="", help="rigid film hosts: zeonex, ps, pmma or name:eps:n")
    m.add_argument("--relax", type=float, default=1.0, help="fraction of the orientational relaxation around the "
                   "excited state (1 solution; < 1 for rigid films)")
    m.add_argument("--electronic", action="store_true", help="include the electronic polarization term "
                   "½(μ_e² − μ_g²)R(n²) (by default part of the constant gas → solution offset)")
    m.add_argument("--radius", type=float, default=None, help="cavity radius / Å (default from the molar volume)")
    m.add_argument("--mass", type=float, default=None, help="molar mass / g/mol (default from the geometry)")
    m.add_argument("--density", type=float, default=1.0, help="density for the cavity volume / g/cm³")
    m.add_argument("--exp", default="", help="measured series: CSV with solvent, abs, pl (nm or eV) [, eps, n]")
    m.add_argument("--out", default="", help="prefix of the outputs (default solvato)")
    p.set_defaults(func=cmd_solvato)

    p = sub.add_parser("pl-aniso", help="Fluorescence anisotropy: r₀ from the angle between the absorbing and "
                       "emitting transition dipoles, Perrin depolarization in solvents and energy-migration "
                       "depolarization in doped films against the concentration; comparison with measured r")
    g = p.add_argument_group("transition dipoles")
    g.add_argument("--abs-log", default="", help="TD output at the S0 geometry (absorbing state)")
    g.add_argument("--em-log", default="", help="TD output at the S1 geometry (emitting state S1)")
    g.add_argument("--abs-state", type=int, default=1, help="excited state of the absorption (1 = S1, 2 = S2 …)")
    g.add_argument("--beta", type=float, default=None, help="angle between the two dipoles / degree instead of "
                   "the outputs")
    s = p.add_argument_group("solution and film")
    s.add_argument("--tau", type=float, default=None, help="fluorescence lifetime / ns (prompt component)")
    s.add_argument("--solvents", default="", help="comma list of solvents (viscosity from the built-in table) or "
                   "name:eps:n:eta")
    s.add_argument("--temp", type=float, default=298.15, help="temperature / K")
    s.add_argument("--volume", type=float, default=None, help="molecular volume / Å³ (default M/ρ)")
    s.add_argument("--mass", type=float, default=None, help="molar mass / g/mol (default from the geometry)")
    s.add_argument("--mol-density", type=float, default=1.1, help="density for the molecular volume / g/cm³")
    s.add_argument("--wt", default="", help="weight fractions of the film series / wt%%, comma list")
    s.add_argument("--r0-homo", type=float, default=None, help="Förster radius between identical molecules / nm "
                   "(from fret)")
    s.add_argument("--film-density", type=float, default=1.18, help="film density / g/cm³ (PMMA 1.18)")
    s.add_argument("--theta", type=float, default=None, help="horizontal dipole ratio Θ of the film (default "
                   "isotropic)")
    s.add_argument("--walks", type=int, default=2000, help="random walks per concentration")
    s.add_argument("--seed", type=int, default=1, help="random seed")
    s.add_argument("--exp-r", default="", help="measured anisotropies: CSV with sample, r [, wt_percent, "
                   "viscosity_cP, tau_ns]")
    s.add_argument("--out", default="", help="prefix of the outputs (default pl_aniso)")
    p.set_defaults(func=cmd_pl_aniso)
