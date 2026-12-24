# -*- coding: utf-8 -*-
"""Command-line front ends of the photophysics additions of 1.67: fret, hyperfluor, chiral, rraman, tpa."""
import json
import math
import os

import numpy as np

HC = 1239.841984


def _floats(text):
    return [float(x) for x in str(text).replace(";", ",").split(",") if x.strip()]


def _int_list(text):
    out = []
    for part in str(text).replace(";", ",").split(","):
        part = part.strip()
        if not part:
            continue
        if "-" in part:
            a, b = part.split("-", 1)
            out.extend(range(int(a), int(b) + 1))
        else:
            out.append(int(part))
    return out


def _plt():
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    return plt


# ------------------------------------------------------------------------------------------------ fret / hyperfluor
def _overlap_from_args(a):
    """J (M⁻¹cm⁻¹nm⁴) and the curves from --donor-em and the acceptor options."""
    from . import fret as F
    Ed, Id = F.to_energy(*F.read_columns(a.donor_em), per="density")
    if a.acceptor_td:
        from .photophys import parse_excitations
        st = parse_excitations(open(a.acceptor_td, encoding="utf-8", errors="ignore").read())
        st = [(s["E_eV"], s["f"]) for s in st if not str(s["mult"]).lower().startswith("trip")]
        if not st:
            raise SystemExit(f"{a.acceptor_td}: no singlet excitations")
        Ea = np.linspace(max(min(e for e, _ in st) - 1.0, 0.5), max(e for e, _ in st) + 1.0, 3000)
        eps = F.eps_from_states(st, Ea, a.acceptor_fwhm, a.acceptor_states or None)
        src = f"{a.acceptor_td} ({len(st[:a.acceptor_states or None])} singlets, Gaussian bands FWHM {a.acceptor_fwhm:g} eV)"
    elif a.acceptor_abs:
        Ea, A = F.to_energy(*F.read_columns(a.acceptor_abs), per="unit")
        if a.acceptor_f is not None:
            eps = F.eps_from_shape(Ea, A, a.acceptor_f)
            src = f"{a.acceptor_abs}, band shape scaled to f = {a.acceptor_f:g}"
        elif a.acceptor_eps_max is not None:
            eps = A / max(A.max(), 1e-300) * a.acceptor_eps_max
            src = f"{a.acceptor_abs}, maximum scaled to ε = {a.acceptor_eps_max:g} M⁻¹cm⁻¹"
        else:
            eps = A
            src = f"{a.acceptor_abs}, values taken as ε / M⁻¹cm⁻¹"
    else:
        raise SystemExit("give the acceptor absorption: --acceptor-abs or --acceptor-td")
    J, curves = F.overlap(Ed, Id, Ea, eps)
    if J <= 0:
        raise SystemExit("the donor emission and the acceptor absorption do not overlap")
    return J, curves, src


def _print_r0(J, a):
    from . import fret as F
    print(f"Spectral overlap J = {J:.4g} M⁻¹cm⁻¹nm⁴ (n = {a.n:g})")
    r_given = F.r0_nm(J, a.kappa2_r0, a.plqy, a.n)
    print(f"  Förster radius R0 = {r_given:.2f} nm (κ² = {a.kappa2_r0:.3f}, Φ_D = {a.plqy:g})")
    if a.plqy != 1.0:
        print(f"  with Φ_D = 1 (intrinsic, the form used with k_r of the donor): R0 = {F.r0_nm(J, a.kappa2_r0, 1.0, a.n):.2f} nm")
    return r_given


def cmd_fret(a):
    """Spectral overlap and Förster radius from donor emission and acceptor absorption."""
    J, (lam, Fd, ea, integ), src = _overlap_from_args(a)
    print(f"Donor emission: {a.donor_em}")
    print(f"Acceptor absorption: {src}; ε max in the overlap window {ea.max():.4g} M⁻¹cm⁻¹")
    r0 = _print_r0(J, a)
    k = int(np.argmax(integ))
    print(f"  overlap integrand peaks at {lam[k]:.1f} nm")
    if a.k_r_donor:
        A6 = 8.79e-5 * a.n ** -4 * J
        for r in (1.0, 2.0, 3.0, 5.0):
            kf = a.k_r_donor * a.kappa2_r0 * A6 / (10 * r) ** 6
            print(f"  k_FRET at r = {r:.0f} nm: {kf:.3g} s⁻¹ (k_r of the donor {a.k_r_donor:.3g} s⁻¹)")
    prefix = a.out or "fret"
    with open(prefix + "_overlap.csv", "w", encoding="utf-8") as fh:
        fh.write("lambda_nm,donor_emission_area1,acceptor_eps,integrand\n")
        for row in zip(lam, Fd, ea, integ):
            fh.write(",".join(f"{v:.6g}" for v in row) + "\n")
    json.dump({"J_M-1cm-1nm4": J, "R0_nm": r0, "kappa2": a.kappa2_r0, "PLQY_donor": a.plqy, "n": a.n,
               "acceptor": src}, open(prefix + ".json", "w", encoding="utf-8"), indent=1)
    plt = _plt()
    fig, ax = plt.subplots(figsize=(4.6, 3.2))
    ax.plot(lam, Fd / Fd.max(), color="#d1495b", lw=1.2, label="donor emission")
    ax.plot(lam, ea / max(ea.max(), 1e-300), color="#3b6fb6", lw=1.2, label="acceptor ε")
    ax.fill_between(lam, 0, integ / integ.max(), color="#2a9d8f", alpha=0.3, label="overlap")
    ax.set_xlabel("wavelength / nm")
    ax.legend(fontsize=7, frameon=False)
    fig.tight_layout()
    fig.savefig(prefix + "_overlap.png", dpi=300)
    plt.close(fig)
    print(f"Wrote {prefix}_overlap.csv, {prefix}_overlap.png, {prefix}.json")


def cmd_hyperfluor(a):
    """Hyperfluorescence film: FRET and Dexter transfer from a sensitizer to the terminal emitter, yields and
    transient vs emitter concentration."""
    from . import fret as F
    sens = F.parse_rates(a.sens, a.sens_json or None, "sensitizer")
    emit = F.parse_rates(a.emit, a.emit_json or None, "emitter")
    if a.J:
        J, src = a.J, "given"
    else:
        J, _, src = _overlap_from_args(a)
    A6 = F.R0_CONST * a.n ** -4 * J                         # Å⁶ (Φ = 1, κ² = 1)
    r0 = (2 / 3 * A6) ** (1 / 6) / 10
    print(f"J = {J:.4g} M⁻¹cm⁻¹nm⁴ ({src}); R0 (κ² = 2/3, Φ = 1) = {r0:.2f} nm")
    print("Sensitizer: " + ", ".join(f"{k} {v:.3g}" for k, v in sens.items()) + " s⁻¹")
    print("Emitter:    " + ", ".join(f"{k} {v:.3g}" for k, v in emit.items()) + " s⁻¹")
    for nm, r in (("sensitizer", sens), ("emitter", emit)):
        if r["k_risc"] + r["k_nrT"] == 0 and (r["k_isc"] > 0):
            print(f"[note] {nm}: the triplet has no decay channel (k_risc = k_nrT = 0); triplets are stored forever")
    if a.dexter_k0 <= 0:
        print("[note] Dexter transfer is off (--dexter-k0 0); the triplet loss to the emitter is not counted. "
              "Its rate is not known from the spectra: scan --dexter-k0 (e.g. 1e7–1e10 s⁻¹ to a nearest neighbour)")
    M = {"host": a.M_host, "sens": a.M_sens, "emit": a.M_emit}
    kappa = "static" if str(a.kappa2).lower() == "static" else float(a.kappa2)
    b = [1.0, 0.0] if a.excitation == "optical" else [0.25, 0.75]
    q = a.direct_emitter
    p0 = [(1 - q) * b[0], (1 - q) * b[1], q * b[0], q * b[1]]
    ref = F.kinetics(sens, emit, np.zeros(1), np.zeros(1), np.zeros(1), [b[0], b[1], 0.0, 0.0], transient=False)
    ref["transient"] = F.kinetics(sens, emit, np.zeros(1), np.zeros(1), np.zeros(1), [1.0, 0, 0, 0])["transient"]
    print(f"Sensitizer alone ({a.excitation} excitation): PLQY {ref['PLQY']:.3f}, τ_p {ref['transient']['tau_p_s'] * 1e9:.3g} ns, "
          f"τ_d {ref['transient']['tau_d_s'] * 1e6:.3g} μs")
    rows = []
    print(f"{'wt%':>6} {'x_A':>8} {'a/nm':>6} {'<k_F>':>9} {'η_FRET':>7} {'η_DexT':>7} {'Φ_A':>6} {'Φ_D':>6} {'PLQY':>6} "
          f"{'share_A':>7} {'τ_p/ns':>8} {'τ_d/μs':>8} {'no em. <R0':>10}")
    for w in _floats(a.wt_emit):
        x, Mbar = F.mole_fractions({"sens": a.wt_sens, "emit": w}, M)
        sp = F.lattice_spacing(Mbar, a.density)
        rc = a.cutoff * 10 if a.cutoff else max(3 * r0 * 10, 40.0)
        smp = F.sample_transfer(x["emit"], sp, A6, sens["k_r"], rc, a.nconf, kappa, a.theta_d, a.theta_a,
                                a.dexter_k0, a.dexter_beta, a.dexter_singlet, a.seed)
        res = F.kinetics(sens, emit, smp["k_F"], smp["k_DexT"], smp["k_DexS"], p0, transient=False)
        # transient PL as measured: optical excitation of the sensitizer singlets
        tr = F.kinetics(sens, emit, smp["k_F"], smp["k_DexT"], smp["k_DexS"], [1.0 - q, 0.0, q, 0.0]).get("transient", {})
        row = {"wt_emit": w, "x_emit": x["emit"], "x_sens": x["sens"], "spacing_nm": sp / 10,
               "k_F_mean": float(np.mean(smp["k_F"])), "k_F_median": float(np.median(smp["k_F"])),
               "eta_FRET": res["eta_FRET"], "eta_DexT": res["eta_DexT"], "eta_DexS": res["eta_DexS"],
               "Phi_A": res["Phi_A"], "Phi_D": res["Phi_D"], "PLQY": res["PLQY"], "emitter_share": res["emitter_share"],
               "loss_nr_D": res["loss_nr_D"], "loss_nr_A": res["loss_nr_A"],
               "tau_p_s": tr.get("tau_p_s"), "tau_d_s": tr.get("tau_d_s"),
               "frac_no_emitter_within_R0": float(np.mean(smp["n_within_R0"] == 0)),
               "kappa2_mean": smp["kappa2_mean"]}
        rows.append(row)
        tp = row["tau_p_s"] * 1e9 if row["tau_p_s"] else float("nan")
        td = row["tau_d_s"] * 1e6 if row["tau_d_s"] and math.isfinite(row["tau_d_s"]) else float("nan")
        print(f"{w:6.2f} {x['emit']:8.4f} {sp / 10:6.3f} {row['k_F_mean']:9.3g} {row['eta_FRET']:7.3f} "
              f"{row['eta_DexT']:7.3f} {row['Phi_A']:6.3f} {row['Phi_D']:6.3f} {row['PLQY']:6.3f} "
              f"{row['emitter_share']:7.3f} {tp:8.3g} {td:8.3g} {row['frac_no_emitter_within_R0']:10.3f}")
    print("η_FRET, η_DexT: fraction of the excitons transferred (singlets by FRET, triplets by Dexter); Φ_A, Φ_D: "
          "photons from emitter and sensitizer per exciton; share_A = Φ_A / PLQY (colour purity)")
    print("τ_p, τ_d: transient PL after optical excitation of the sensitizer (prompt / delayed windows as in experiments)")
    print("Not included: exciton migration among sensitizers, back transfer, annihilation (rolloff)")
    prefix = a.out or "hyperfluor"
    keys = list(rows[0])
    with open(prefix + ".csv", "w", encoding="utf-8") as fh:
        fh.write(",".join(keys) + "\n")
        for r in rows:
            fh.write(",".join(f"{r[k]:.6g}" if isinstance(r[k], float) else str(r[k]) for k in keys) + "\n")
    json.dump({"J_M-1cm-1nm4": J, "R0_nm_kappa2_2/3": r0, "sensitizer": sens, "emitter": emit,
               "excitation": a.excitation, "sensitizer_alone": {k: v for k, v in ref.items()
                                                                if not k.startswith(("_", "per_site"))},
               "rows": rows}, open(prefix + ".json", "w", encoding="utf-8"), indent=1, default=float)
    F.figure(rows, prefix + ".png", os.path.basename(prefix))
    print(f"Wrote {prefix}.csv, {prefix}.json, {prefix}.png")


# ------------------------------------------------------------------------------------------------ chiral
def _pair_kw(a):
    return dict(floor_cm=a.floor_cm, curvilinear=a.curvilinear, duschinsky=a.duschinsky)


def cmd_chiral(a):
    """ECD and CPL spectra, rotatory strengths and dissymmetry factors (electronic and vibronic)."""
    from . import chiroptic as CH
    from .tvcf import Pair, _mode_table, ht_from_au
    prefix = a.out or "chiral"
    summary, panels = {}, []
    abs_states = None
    if a.td:
        abs_states, cal = CH.read_td_chiral(a.td)
        if cal["factor"] is None:
            raise SystemExit(f"{a.td}: no R(length) block to fix the sign of the magnetic moments")
        print(f"{a.td}: {len(abs_states)} states; R(length) = {cal['factor']:.4g} × μ·m (a.u.) from "
              f"{cal['n_calibrated']} states (largest deviation {100 * (cal['factor_spread'] or 0):.1g}%)")
        print(f"  {'state':>5} {'E/eV':>7} {'λ/nm':>7} {'f':>7} {'R_len':>9} {'R_vel':>9} {'g_abs(len)':>11}")
        for s in abs_states[:a.nstates or None]:
            rv = f"{s['R_vel']:9.3f}" if s["R_vel"] is not None else f"{'—':>9}"
            print(f"  {s['n']:5d} {s['E_eV']:7.3f} {HC / s['E_eV']:7.1f} {s['f']:7.4f} {s['R_len']:9.3f} {rv} "
                  f"{s['g_len']:11.3e}")
        E = np.linspace(max(min(s["E_eV"] for s in abs_states) - 1.0, 0.5),
                        max(s["E_eV"] for s in abs_states) + 0.8, 3000)
        eps, deps = CH.electronic(abs_states[:a.nstates or None], E, a.fwhm, a.gauge)
        summary["electronic"] = {"factor": cal["factor"], "states": [
            {k: (v.tolist() if isinstance(v, np.ndarray) else v) for k, v in s.items()} for s in abs_states]}
        with open(prefix + "_ecd_electronic.csv", "w", encoding="utf-8") as fh:
            fh.write("E_eV,lambda_nm,eps_M-1cm-1,delta_eps_M-1cm-1\n")
            for e, x, y in zip(E, eps, deps):
                fh.write(f"{e:.5f},{HC / e:.3f},{x:.6g},{y:.6g}\n")
        panels.append((f"ECD ({a.gauge}, FWHM {a.fwhm:g} eV)", E, eps, deps, "absorption"))
    if a.s0 and a.s1 and (a.td or a.cpl_td):
        em = Pair.from_fchk(a.s1, a.s0, label_i="S1", label_f="S0", **_pair_kw(a))
        e1 = a.e_s1 if a.e_s1 is not None else em.dE_fchk
        if e1 is None:
            raise SystemExit("no total energies in the fchk files: give --e-s1")
        if a.td:
            st = next((s for s in abs_states if s["n"] == a.state), None)
            if st is None:
                raise SystemExit(f"{a.td}: no state {a.state}")
            ab = em.swapped()
            hmu = ht_from_au(ab, _mode_table(a.ht_abs_dipole, ab.n, 3)) if a.ht_abs_dipole else None
            hm = ht_from_au(ab, _mode_table(a.ht_abs_magnetic, ab.n, 3)) if a.ht_abs_magnetic else None
            r = CH.vibronic(ab, a.temp, -e1, st["mu"], st["m"], cal["factor"], hmu, hm, "absorption", a.damping_fs,
                            fwhm_mev=a.broaden)
            pk = CH.peak_g(r)
            print(f"Vibronic ECD of state {a.state} (S0 → S1, E00 {e1:.3f} eV): maximum {pk['peak_nm']:.1f} nm, "
                  f"ε {r['I'].max():.4g} M⁻¹cm⁻¹, g_abs at the maximum {pk['g_peak']:.3e}, whole band {r['g_band']:.3e} "
                  f"(vertical value {r['g_FC']:.3e}; range over the band {pk['g_min']:.3e} … {pk['g_max']:.3e})")
            summary["ecd_vibronic"] = {**pk, "g_band": r["g_band"], "g_vertical": r["g_FC"]}
            panels.append((f"ECD state {a.state}, vibronic", r["E_eV"], r["I"], r["dI"], "absorption"))
            _write_band(prefix + "_ecd_vibronic.csv", r, "eps_M-1cm-1", "delta_eps_M-1cm-1")
        if a.cpl_td:
            es, cal2 = CH.read_td_chiral(a.cpl_td)
            if cal2["factor"] is None:
                raise SystemExit(f"{a.cpl_td}: no R(length) block to fix the sign of the magnetic moments")
            st = next((s for s in es if s["n"] == a.cpl_state), None)
            if st is None:
                raise SystemExit(f"{a.cpl_td}: no state {a.cpl_state}")
            hmu = ht_from_au(em, _mode_table(a.ht_dipole, em.n, 3)) if a.ht_dipole else None
            hm = ht_from_au(em, _mode_table(a.ht_magnetic, em.n, 3)) if a.ht_magnetic else None
            if hm is not None and hmu is None:
                print("[note] --ht-magnetic without --ht-dipole: the electric moment is taken as constant")
            r = CH.vibronic(em, a.temp, e1, st["mu"], st["m"], cal2["factor"], hmu, hm, "emission", a.damping_fs,
                            fwhm_mev=a.broaden)
            pk = CH.peak_g(r)
            print(f"CPL (S1 → S0 at the S1 minimum, {a.temp:g} K): R {st['R_len']:.3f} × 10⁻⁴⁰ cgs, |μ| "
                  f"{np.linalg.norm(st['mu']):.3f} a.u., |m| {np.linalg.norm(st['m']):.3f} a.u., angle μ–m "
                  f"{math.degrees(math.acos(max(-1, min(1, float(st['mu'] @ st['m']) / max(np.linalg.norm(st['mu']) * np.linalg.norm(st['m']), 1e-30))))):.0f}°")
            print(f"  emission maximum {pk['peak_nm']:.1f} nm; g_lum at the maximum {pk['g_peak']:.3e}, whole band "
                  f"{r['g_band']:.3e} (vertical value {r['g_FC']:.3e}; range over the band {pk['g_min']:.3e} … {pk['g_max']:.3e})")
            summary["cpl"] = {**pk, "g_band": r["g_band"], "g_vertical": r["g_FC"], "R_cgs": st["R_len"],
                              "mu_au": st["mu"].tolist(), "m_au": st["m"].tolist()}
            panels.append(("CPL", r["E_eV"], r["I"], r["dI"], "emission"))
            _write_band(prefix + "_cpl.csv", r, "I_norm", "I_L_minus_I_R")
    elif a.cpl_td:
        es, cal2 = CH.read_td_chiral(a.cpl_td)
        st = next((s for s in es if s["n"] == a.cpl_state), None)
        if st is None:
            raise SystemExit(f"{a.cpl_td}: no state {a.cpl_state}")
        print(f"CPL, vertical (no fchk files): state {a.cpl_state} at {st['E_eV']:.3f} eV, R {st['R_len']:.3f}, "
              f"g_lum = 4R/D = {st['g_len']:.3e}")
        summary["cpl_vertical"] = {"g_lum": st["g_len"], "R_cgs": st["R_len"], "E_eV": st["E_eV"]}
    if not summary:
        raise SystemExit("nothing to do: give --td (ECD) and / or --cpl-td (CPL), with --s0 --s1 for vibronic bands")
    json.dump(summary, open(prefix + "_summary.json", "w", encoding="utf-8"), indent=1, default=float)
    if panels:
        CH.figure(panels, prefix + ".png", os.path.basename(prefix))
    print(f"Wrote {prefix}_summary.json" + (f", {prefix}.png" if panels else "") + " (+ CSV tables)")


def _write_band(path, r, c1, c2):
    with open(path, "w", encoding="utf-8") as fh:
        fh.write(f"E_eV,lambda_nm,{c1},{c2},g\n")
        for e, i, d, g in zip(r["E_eV"], r["I"], r["dI"], r["g"]):
            fh.write(f"{e:.5f},{HC / e:.3f},{i:.6g},{d:.6g},{g:.6g}\n")


# ------------------------------------------------------------------------------------------------ resonance Raman
def cmd_rraman(a):
    """Resonance Raman spectra and excitation profiles (IMDHO, time-dependent)."""
    from . import raman as RA
    if a.modes:
        w, S = RA.read_modes(a.modes)
        if a.e00 is None:
            raise SystemExit("--modes needs --e00")
        e00 = a.e00
        src = a.modes
    elif a.s0 and a.s1:
        from .tvcf import Pair
        pr = Pair.from_fchk(a.s1, a.s0, floor_cm=a.floor_cm, curvilinear=a.curvilinear, duschinsky="none")
        w, S = RA.modes_from_pair(pr)
        e00 = a.e00 if a.e00 is not None else pr.dE_fchk
        if e00 is None:
            raise SystemExit("no total energies in the fchk files: give --e00")
        src = f"{a.s0} / {a.s1}"
    else:
        raise SystemExit("give --s0 and --s1 (freq fchk files) or --modes (table freq, S) with --e00")
    m = RA.Model(w, S, e00, a.gamma_cm, a.sigma_inh_cm)
    print(f"{src}: {len(m.w)} displaced modes, λ = {1000 * m.lam:.0f} meV, E00 = {e00:.3f} eV, Γ = {a.gamma_cm:g} cm⁻¹ "
          f"(HWHM), σ_inh = {a.sigma_inh_cm:g} cm⁻¹; T = 0, no Duschinsky mixing (IMDHO)")
    E = np.linspace(e00 - 0.3, e00 + 6 * m.lam + 0.6, 1500)
    A = m.absorption(E)
    emax = float(E[int(np.argmax(A))])
    exc = [HC / x for x in _floats(a.exc)] if a.exc else [emax]
    print(f"Absorption maximum {HC / emax:.1f} nm ({emax:.3f} eV)")
    I1, I2 = m.intensities(exc, overtones=True)
    st = m.short_time()
    order = np.argsort(-I1.max(0))
    spectra, rows = {}, []
    for i, el in enumerate(exc):
        top = max(I1[i].max(), I2[i].max(), 1e-300)
        print(f"Excitation wavelength {HC / el:.1f} nm ({el:.3f} eV): strongest lines (relative intensity; short-time limit)")
        for k in np.argsort(-I1[i])[:a.top]:
            print(f"  {m.w[k] / RA.CM_EV:7.1f} cm⁻¹  S {m.S[k]:6.3f}  I {I1[i, k] / top:6.3f}   ({st[k]:.3f})")
        k2 = int(np.argmax(I2[i]))
        print(f"  strongest overtone 2×{m.w[k2] / RA.CM_EV:.0f} cm⁻¹: I {I2[i, k2] / top:.3f}")
        x, y = RA.stick_spectrum(m.w, I1[i], I2[i], a.raman_fwhm)
        spectra[f"{HC / el:.0f} nm"] = (x, y)
        for k in range(len(m.w)):
            rows.append((HC / el, m.w[k] / RA.CM_EV, "fundamental", m.S[k], I1[i, k] / top))
            rows.append((HC / el, 2 * m.w[k] / RA.CM_EV, "overtone", m.S[k], I2[i, k] / top))
    prof_E = np.linspace(e00 - 0.2, e00 + 4 * m.lam + 0.4, 300)
    P1, _ = m.intensities(prof_E, overtones=False)
    pmax = max(P1.max(), 1e-300)
    profiles = {f"{m.w[k] / RA.CM_EV:.0f} cm⁻¹": (prof_E, P1[:, k] / pmax) for k in order[:a.top_profiles]}
    prefix = a.out or "rraman"
    with open(prefix + "_lines.csv", "w", encoding="utf-8") as fh:
        fh.write("excitation_nm,shift_cm-1,kind,S,rel_intensity\n")
        for r in rows:
            fh.write(f"{r[0]:.2f},{r[1]:.2f},{r[2]},{r[3]:.5g},{r[4]:.5g}\n")
    with open(prefix + "_profiles.csv", "w", encoding="utf-8") as fh:
        fh.write("E_L_eV,lambda_nm,absorption," + ",".join(f"mode_{m.w[k] / RA.CM_EV:.0f}" for k in order[:a.top_profiles])
                 + "\n")
        Ap = m.absorption(prof_E)
        Ap = Ap / max(Ap.max(), 1e-300)
        for j, e in enumerate(prof_E):
            fh.write(f"{e:.5f},{HC / e:.3f},{Ap[j]:.6g}," + ",".join(f"{P1[j, k] / pmax:.6g}" for k in order[:a.top_profiles])
                     + "\n")
    with open(prefix + "_spectra.csv", "w", encoding="utf-8") as fh:
        labs = list(spectra)
        fh.write("shift_cm-1," + ",".join(labs) + "\n")
        x0 = spectra[labs[0]][0]
        for j, xv in enumerate(x0):
            fh.write(f"{xv:.2f}," + ",".join(f"{spectra[l][1][j]:.6g}" for l in labs) + "\n")
    RA.figure(E, A, profiles, spectra, prefix + ".png", os.path.basename(prefix))
    print(f"Wrote {prefix}_lines.csv, {prefix}_profiles.csv, {prefix}_spectra.csv, {prefix}.png")


# ------------------------------------------------------------------------------------------------ TPA
def cmd_tpa(a):
    """Two-photon absorption cross sections by sum over states."""
    from . import tpa as TP
    mu, en = TP.read_dipoles(a.dipoles)
    if a.td:
        from .photophys import parse_excitations
        st = parse_excitations(open(a.td, encoding="utf-8", errors="ignore").read())
        en = {s["n"]: s["E_eV"] for s in st}
    if not en:
        raise SystemExit("no excitation energies: give --td or a dipole table with energies in the 0 → n rows")
    finals = _int_list(a.finals) if a.finals else None
    S, missing = TP.tensors(mu, en, a.nstates or None, finals, a.damping)
    if missing:
        print(f"[note] {len(missing)} dipole(s) missing from the table (taken as zero; Δμ = 0 where a state dipole is "
              f"missing): " + ", ".join(str(x) for x in missing[:8]))
    nst = len([n for n in en if n > 0][:a.nstates or None])
    print(f"Sum-over-states with {nst} excited states; Lorentzian HWHM Γ = {a.gamma:g} eV; σ with N = 4 (single beam)")
    print(f"  {'state':>5} {'E/eV':>7} {'laser/nm':>9} {'δ/a.u.':>11} {'σ/GM':>9} {'δ_2SM/a.u.':>11}")
    rows, deltas = [], {}
    mu00 = mu.get((0, 0))
    for f, T in S.items():
        d = TP.delta(T)
        deltas[f] = d
        sg = TP.sigma_gm(d, en[f], a.gamma)
        m0f, mff = mu.get((0, f)), mu.get((f, f))
        d2 = TP.two_state(m0f, mff - mu00, en[f] / TP.EH_EV) if m0f is not None and mff is not None and mu00 is not None \
            else float("nan")
        rows.append({"state": f, "E_eV": en[f], "laser_nm": 2 * HC / en[f], "delta_au": d, "sigma_GM": sg,
                     "delta_2SM_au": d2})
        print(f"  {f:5d} {en[f]:7.3f} {2 * HC / en[f]:9.1f} {d:11.4g} {sg:9.3g} {d2:11.4g}")
    pe = np.linspace(min(en[f] for f in S) / 2 - 0.4, max(en[f] for f in S) / 2 + 0.3, 1500)
    pe = pe[pe > 0.2]
    sig = TP.spectrum(deltas, en, pe, a.gamma)
    prefix = a.out or "tpa"
    with open(prefix + ".csv", "w", encoding="utf-8") as fh:
        fh.write("photon_eV,laser_nm,sigma_GM\n")
        for p, s in zip(pe, sig):
            fh.write(f"{p:.5f},{HC / p:.3f},{s:.6g}\n")
    json.dump({"gamma_eV": a.gamma, "states": rows, "S_tensors_au": {str(k): np.real(v).tolist() for k, v in S.items()}},
              open(prefix + ".json", "w", encoding="utf-8"), indent=1, default=float)
    TP.figure(pe, sig, rows, prefix + ".png", os.path.basename(prefix))
    print(f"Wrote {prefix}.csv, {prefix}.json, {prefix}.png")


# ------------------------------------------------------------------------------------------------ parsers
def _acceptor_args(p):
    p.add_argument("--donor-em", required=True, help="donor (sensitizer) emission: file with x (nm or eV) and "
                   "intensity; 'file.csv:column' picks a column, e.g. the fluorescence column of spectrum")
    p.add_argument("--acceptor-abs", default="", help="acceptor absorption: file with x (nm or eV) and ε (or a band "
                   "shape with --acceptor-f / --acceptor-eps-max)")
    p.add_argument("--acceptor-f", type=float, default=None, help="oscillator strength: scale the --acceptor-abs band "
                   "shape to ε")
    p.add_argument("--acceptor-eps-max", type=float, default=None, help="measured ε at the band maximum / M⁻¹cm⁻¹")
    p.add_argument("--acceptor-td", default="", help="instead: Gaussian TD output of the acceptor (vertical singlets "
                   "with Gaussian bands)")
    p.add_argument("--acceptor-fwhm", type=float, default=0.25, help="--acceptor-td: band FWHM / eV")
    p.add_argument("--acceptor-states", type=int, default=0, help="--acceptor-td: use only the first N singlets")
    p.add_argument("--n", type=float, default=1.8, help="refractive index of the film (1.7–1.8 for organic films)")


def add_parsers(sub):
    p = sub.add_parser("fret", help="Förster transfer: spectral overlap J and Förster radius R0 from the donor "
                       "emission and the acceptor absorption (measured, or computed with spectrum / TD)")
    _acceptor_args(p)
    p.add_argument("--plqy", type=float, default=1.0, help="donor quantum yield Φ_D in R0")
    p.add_argument("--kappa2-r0", type=float, default=2 / 3, help="κ² in R0 (2/3: isotropic dynamic average)")
    p.add_argument("--k-r-donor", type=float, default=0.0, help="radiative rate of the donor / s⁻¹: print k_FRET at "
                   "1–5 nm")
    p.add_argument("--out", default="", help="prefix of the output files")
    p.set_defaults(func=cmd_fret)

    p = sub.add_parser("hyperfluor", help="Hyperfluorescence film host : sensitizer : terminal emitter: FRET and "
                       "Dexter transfer, PLQY, colour purity and transient vs emitter concentration")
    _acceptor_args(p)
    p.set_defaults(func=cmd_hyperfluor)
    for act in p._actions:
        if act.dest == "donor_em":
            act.required = False
            act.default = ""
    p.add_argument("--J", type=float, default=0.0, help="spectral overlap / M⁻¹cm⁻¹nm⁴ (instead of the spectra)")
    p.add_argument("--sens", default="", help="sensitizer rates / s⁻¹: 'k_r=…,k_isc=…,k_risc=…,k_nr=…,k_nrT=…'")
    p.add_argument("--sens-json", default="", help="tadf JSON of the sensitizer (rates of the first temperature; "
                   "--sens overrides single rates)")
    p.add_argument("--emit", default="", help="terminal emitter rates / s⁻¹, same keys as --sens")
    p.add_argument("--emit-json", default="", help="tadf JSON of the terminal emitter")
    p.add_argument("--wt-sens", type=float, default=20.0, help="sensitizer / wt%%")
    p.add_argument("--wt-emit", default="0.5,1,2,3,5", help="emitter concentrations / wt%%")
    p.add_argument("--M-host", type=float, default=500.0, help="molar mass of the host / g mol⁻¹")
    p.add_argument("--M-sens", type=float, default=600.0, help="molar mass of the sensitizer / g mol⁻¹")
    p.add_argument("--M-emit", type=float, default=700.0, help="molar mass of the emitter / g mol⁻¹")
    p.add_argument("--density", type=float, default=1.1, help="film density / g cm⁻³")
    p.add_argument("--kappa2", default="static", help="orientation factor: static (sampled dipole orientations of a "
                   "rigid film) or a number (2/3: dynamic average)")
    p.add_argument("--theta-d", type=float, default=None, help="horizontal dipole ratio Θ of the sensitizer (theta); "
                   "default isotropic")
    p.add_argument("--theta-a", type=float, default=None, help="horizontal dipole ratio Θ of the emitter")
    p.add_argument("--dexter-k0", type=float, default=0.0, help="Dexter rate to an emitter at nearest-neighbour "
                   "distance / s⁻¹ (0: off; not known from spectra, scan it)")
    p.add_argument("--dexter-beta", type=float, default=1.0, help="Dexter attenuation β / Å⁻¹, k = k0 exp[−β(r − a)]")
    p.add_argument("--dexter-singlet", action="store_true", help="Dexter transfer of singlets as well (same rate)")
    p.add_argument("--excitation", choices=["optical", "electrical"], default="optical",
                   help="optical: singlets on the sensitizer; electrical: 25%% singlets, 75%% triplets")
    p.add_argument("--direct-emitter", type=float, default=0.0, help="fraction of the excitons formed directly on the "
                   "emitter (charge trapping)")
    p.add_argument("--nconf", type=int, default=4000, help="sampled sensitizer environments per concentration")
    p.add_argument("--cutoff", type=float, default=0.0, help="radius of the explicit emitters / nm (default 3 R0, "
                   "at least 4 nm; continuum beyond)")
    p.add_argument("--seed", type=int, default=1, help="random seed of the sampled sensitizer environments")
    p.add_argument("--out", default="", help="prefix of the output files")

    p = sub.add_parser("chiral", help="ECD and CPL: rotatory strengths, dissymmetry factors g_abs / g_lum, "
                       "electronic and vibronic (TVCF, Duschinsky, Herzberg–Teller) spectra from Gaussian TD outputs")
    p.add_argument("--td", default="", help="Gaussian TD output at the S0 geometry → ECD / UV spectra and g_abs")
    p.add_argument("--cpl-td", default="", help="Gaussian TD output at the S1 minimum (opt td or TD single point) → "
                   "CPL and g_lum")
    p.add_argument("--s0", default="", help="freq fchk of S0 (vibronic bands)")
    p.add_argument("--s1", default="", help="freq fchk of S1 (vibronic bands)")
    p.add_argument("--state", type=int, default=1, help="--td: excited state of the vibronic ECD band")
    p.add_argument("--cpl-state", type=int, default=1, help="--cpl-td: emitting state")
    p.add_argument("--e-s1", type=float, default=None, help="adiabatic S1 energy / eV (default: from the fchk files)")
    p.add_argument("--nstates", type=int, default=0, help="--td: use only the first N states in the electronic spectra")
    p.add_argument("--fwhm", type=float, default=0.25, help="electronic spectra: Gaussian FWHM / eV")
    p.add_argument("--gauge", choices=["length", "velocity"], default="length", help="rotatory strengths of the "
                   "electronic spectra")
    p.add_argument("--ht-dipole", default="", help="CPL: dμ/dQ along the S1 modes (ht_dipole.csv of ht-read)")
    p.add_argument("--ht-magnetic", default="", help="CPL: dm/dQ along the S1 modes (ht_magnetic.csv of ht-read)")
    p.add_argument("--ht-abs-dipole", default="", help="ECD: dμ/dQ along the S0 modes")
    p.add_argument("--ht-abs-magnetic", default="", help="ECD: dm/dQ along the S0 modes")
    p.add_argument("--temp", type=float, default=300.0)
    p.add_argument("--broaden", type=float, default=0.0, help="additional Gaussian broadening of the vibronic bands, "
                   "FWHM / meV")
    p.add_argument("--damping-fs", type=float, default=500.0, help="Gaussian damping time / fs (homogeneous width)")
    p.add_argument("--floor-cm", type=float, default=0.0, help="raise frequencies below this value / cm⁻¹ to it")
    p.add_argument("--curvilinear", action="store_true", help="displacement between the minima in internal coordinates")
    p.add_argument("--duschinsky", choices=["full", "none"], default="full", help="full: rectilinear Duschinsky "
                   "rotation; none: modes paired by maximum overlap")
    p.add_argument("--out", default="", help="prefix of the output files")
    p.set_defaults(func=cmd_chiral)

    p = sub.add_parser("rraman", help="Resonance Raman spectra and excitation profiles (time-dependent, displaced "
                       "oscillators of the S0 modes, T = 0)")
    p.add_argument("--s0", default="", help="freq fchk of S0")
    p.add_argument("--s1", default="", help="freq fchk of the resonant state (S1 minimum)")
    p.add_argument("--modes", default="", help="instead: mode table (freq / cm⁻¹, Huang–Rhys factor S) of the ground "
                   "state, e.g. from reorg-decomp or fcht-read")
    p.add_argument("--e00", type=float, default=None, help="0–0 energy / eV (default: from the fchk files)")
    p.add_argument("--gamma-cm", type=float, default=300.0, help="homogeneous half width Γ / cm⁻¹ (Lorentzian)")
    p.add_argument("--sigma-inh-cm", type=float, default=0.0, help="inhomogeneous width σ / cm⁻¹ (Gaussian, E00)")
    p.add_argument("--exc", default="", help="excitation wavelengths / nm (default: absorption maximum)")
    p.add_argument("--top", type=int, default=8, help="lines listed per excitation")
    p.add_argument("--top-profiles", type=int, default=6, help="excitation profiles written and plotted")
    p.add_argument("--raman-fwhm", type=float, default=10.0, help="Raman line width / cm⁻¹")
    p.add_argument("--floor-cm", type=float, default=0.0, help="raise frequencies below this value / cm⁻¹ to it")
    p.add_argument("--curvilinear", action="store_true", help="displacement between the minima in internal coordinates")
    p.add_argument("--out", default="", help="prefix of the output files")
    p.set_defaults(func=cmd_rraman)

    p = sub.add_parser("tpa", help="Two-photon absorption: δ and σ (GM) by sum over states from transition dipoles "
                       "between all states, two-state model, spectrum")
    p.add_argument("--dipoles", required=True, help="table 'i j μx μy μz [ΔE/eV]' of transition dipoles between all "
                   "states (0 = ground; i = j: state dipoles), e.g. exported by Multiwfn")
    p.add_argument("--td", default="", help="Gaussian TD output: excitation energies (else from the table)")
    p.add_argument("--nstates", type=int, default=0, help="states in the sum (default all; check convergence)")
    p.add_argument("--finals", default="", help="final states, e.g. 1-5 (default all)")
    p.add_argument("--gamma", type=float, default=0.1, help="Lorentzian half width of the TPA bands / eV")
    p.add_argument("--damping", type=float, default=0.0, help="damping of the intermediate states / eV (0: none)")
    p.add_argument("--out", default="", help="prefix of the output files")
    p.set_defaults(func=cmd_tpa)
