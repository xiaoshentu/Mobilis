# -*- coding: utf-8 -*-
"""exp-compare (v2.4): measured optical data of a film or solution against the predictions of Mobilis."""
import csv
import json
import math
import os

import numpy as np

from .i18n import tr_cli as _t

T_READ = "{k}: {f}, column {c}, x in {u}, {n} points"
T_TD = "calculated absorption from {n} vertical excitations of {f} (Gaussian FWHM {w:g} eV)"
T_BANDS = "\nBands (calculated and measured):"
T_DEC = "\nDecay {f} ({n} points, time in {u}; {m}{p}):"
M_TAIL = "tail fit from the maximum"
M_RECONV = "reconvolution with the instrument response"
M_POIS = "; Poisson weights"
T_NORATES = "[note] {f}: no calculated rates (k_r_S1) found"
T_RATES = "  calculated ({f}, T = {t} K) against measured:"
T_NKHEAD = "\nn, k ({x} against {c}), {lo:.0f}–{hi:.0f} nm:"
PREF = "  ← preferred (BIC)"
MIRR = " (half width mirrored)"
KIND = {"absorption": "absorption band", "ple": "PLE band", "emission": "emission band",
        "phosphorescence": "phosphorescence band"}
T_PEAK = "  {k:<28s} peak {pe:.3f} eV ({pn:.1f} nm), FWHM {w:.0f} meV ({wn:.1f} nm){m}{o}"
T_DIFF = "    calc − exp: peak {dp:+.0f} meV ({dn:+.1f} nm), FWHM {dw:+.0f} meV; overlap {ov:.3f} (peaks aligned {ovs:.3f}), RMS error {rm:.3f} (aligned {rms:.3f})"
T_ONSET = "    measured 10 % onset: {e:.3f} eV ({n:.0f} nm)"
T_STOKES = "  Stokes shift ({src}): measured {x:.0f} meV, calculated {c}"
T_E00 = "  0-0 energy from the crossing of absorption and emission: measured {x:.3f} eV, calculated {c}"
A_SHIFT = ("  → the calculated {k} is {d:.0f} meV {hl}: a typical excitation-energy error of the functional; "
           "spectrum --e-s1 / refractive --td-shift {s:+.2f} moves it onto the measurement (the shape is compared "
           "separately: aligned overlap {ov:.2f})")
A_BROAD = ("  → the measured band is wider by {d:.0f} meV: inhomogeneous broadening of the film (or solvent); try "
           "spectrum --broaden {b:.0f}")
A_NARROW = ("  → the calculated band is wider by {d:.0f} meV: check soft low-frequency modes (spectrum --duschinsky "
            "none --curvilinear, --env-cage)")
A_SHAPE = "  → with the peaks aligned the band shapes agree (overlap {ov:.2f} ≥ 0.95)"
T_FIT = "  {n}-exponential: τ = {taus} ns, intensity fractions {fr}; ⟨τ⟩_int {ti:.3g} ns; χ²_red {c:.2f}{p}"
T_KIN1 = "  with PLQY {q:.2f}: k_r = {kr:.2e} s⁻¹, k_nr = {knr:.2e} s⁻¹"
T_KIN2 = ("  with PLQY {q:.2f} (prompt {pp:.2f}, delayed {pd:.2f}): k_r = {kr:.2e}, k_ISC ≤ {ki:.2e}, k_RISC = {kri:.2e} s⁻¹ "
          "(S1 internal conversion neglected)")
T_RATE = "    {k:<14s} calc {c:.3g}  exp {x:.3g}  log10(calc/exp) {r:+.2f}"
T_NK = "  n_{c}: mean Δn (calc − exp) {m:+.3f}, RMS {r:.3f}{t}"
T_NKT = "; transparent part {m:+.3f} (RMS {r:.3f})"
T_NKP = "    λ = {L} nm: n calc {c:.3f}, exp {x:.3f}"
T_KMAX = "    k maximum: calc {kc:.3f} at {lc:.0f} nm, exp {kx:.3f} at {lx:.0f} nm (Δλ {d:+.0f} nm)"
T_BIR = "  birefringence n_e − n_o at {L:.0f} nm: calc {c:+.3f}, exp {x:+.3f}"
N_ISO = ("  [note] the measured n, k have one component: compared with the in-plane n_o of the calculation (what "
         "near-normal ellipsometry of an anisotropic film mostly sees)")


def _rows_add(rows, group, q, c, x, unit):
    d = (c - x) if (c is not None and x is not None and all(map(math.isfinite, (c, x)))) else None
    rows.append({"group": group, "quantity": q, "calc": c, "exp": x, "calc_minus_exp": d, "unit": unit})


def cmd_exp_compare(a):
    from . import expspec as X
    out = a.out or "exp_compare"
    rep = {"inputs": {k: v for k, v in vars(a).items() if k != "func" and isinstance(v, (str, int, float, bool))}}
    rows = []
    # ---------------- spectra
    meas = {}
    for kind, arg, k2 in (("absorption", a.abs, "absorption"), ("ple", a.ple, "absorption"),
                          ("emission", a.pl, "emission"), ("phosphorescence", a.phos, "emission")):
        if arg:
            meas[kind] = X.load_spectrum(arg, k2, a.baseline)
            m = meas[kind]
            print(_t(T_READ).format(k=_t(KIND[kind]), f=os.path.basename(m["path"]), c=m["column"], u=m["unit"],
                                    n=len(m["E"])))
            for n_ in m["notes"]:
                print(_t("  [note] " + n_))
    calc = {}
    if a.calc_spectrum:
        calc.update(X.load_calc_spectra(a.calc_spectrum))
    if a.calc_td:
        E0, f = X.read_td_sticks(a.calc_td)
        calc.setdefault("absorption", X.sticks_to_spectrum(E0, f, a.td_fwhm, a.td_shift))
        print(_t(T_TD).format(n=len(E0), f=os.path.basename(a.calc_td), w=a.td_fwhm))
    for kind, arg in (("absorption", a.calc_abs), ("emission", a.calc_pl), ("phosphorescence", a.calc_phos)):
        if arg:
            d = X.load_calc_spectra(arg)
            if d:
                calc[kind] = d.get(kind) or next(iter(d.values()))
    cmps, plot_pairs = {}, []
    if meas:
        print(_t(T_BANDS))
    for kind in ("absorption", "ple", "emission", "phosphorescence"):
        x = meas.get(kind)
        ckey = "absorption" if kind == "ple" else kind
        c = calc.get(ckey)
        if (x is None and c is None) or (kind == "ple" and x is None):
            continue
        k2 = "absorption" if kind in ("absorption", "ple") else "emission"
        if x is not None and c is not None:
            r = X.compare_band(c, x, k2, a.abs_band)
            cmps[kind] = r
            for lab, mm in (("calc", r["calc"]), ("exp", r["exp"])):
                print(_t(T_PEAK).format(k=_t(f"{KIND[kind]} ({lab})"), pe=mm["peak_eV"], pn=mm["peak_nm"], w=mm["fwhm_meV"],
                                    wn=mm["fwhm_nm"], m=_t(MIRR) if mm["mirrored"] else "", o=""))
            print(_t(T_DIFF).format(dp=r["d_peak_meV"], dn=r["d_peak_nm"], dw=r["d_fwhm_meV"], ov=r["overlap"],
                                ovs=r["overlap_shifted"], rm=r["rmse"], rms=r["rmse_shifted"]))
            if "onset_eV" in r["exp"]:
                print(_t(T_ONSET).format( e=r["exp"]["onset_eV"], n=r["exp"]["onset_nm"]))
            _rows_add(rows, kind, "peak_eV", r["calc"]["peak_eV"], r["exp"]["peak_eV"], "eV")
            _rows_add(rows, kind, "peak_nm", r["calc"]["peak_nm"], r["exp"]["peak_nm"], "nm")
            _rows_add(rows, kind, "fwhm_meV", r["calc"]["fwhm_meV"], r["exp"]["fwhm_meV"], "meV")
            _rows_add(rows, kind, "onset_eV", r["calc"].get("onset_eV"), r["exp"].get("onset_eV"), "eV")
            _rows_add(rows, kind, "overlap", r["overlap"], None, "")
            _rows_add(rows, kind, "overlap_aligned", r["overlap_shifted"], None, "")
            dp = r["d_peak_meV"]
            if abs(dp) >= 80:
                print(_t(A_SHIFT).format(k=_t(KIND[kind]), d=abs(dp), hl=_t("too high" if dp > 0 else "too low"), s=-dp / 1000,
                                     ov=r["overlap_shifted"]))
            dw = r["d_fwhm_meV"]
            if math.isfinite(dw) and dw <= -40:
                b = math.sqrt(max(r["exp"]["fwhm_meV"] ** 2 - r["calc"]["fwhm_meV"] ** 2, 0.0))
                print(_t(A_BROAD).format(d=-dw, b=b))
            elif math.isfinite(dw) and dw >= 60:
                print(_t(A_NARROW).format(d=dw))
            if r["overlap_shifted"] >= 0.95:
                print(_t(A_SHAPE).format(ov=r["overlap_shifted"]))
        else:
            src = x if x is not None else c
            mm = X.band_metrics(src["E"], src["I"], k2, a.abs_band)
            lab = "exp" if x is not None else "calc"
            print(_t(T_PEAK).format(k=_t(f"{KIND[kind]} ({lab})"), pe=mm["peak_eV"], pn=mm["peak_nm"], w=mm["fwhm_meV"],
                                wn=mm["fwhm_nm"], m=_t(MIRR) if mm["mirrored"] else "", o=""))
            cmps[kind] = {lab: mm}
            _rows_add(rows, kind, "peak_eV", mm["peak_eV"] if lab == "calc" else None,
                      mm["peak_eV"] if lab == "exp" else None, "eV")
            _rows_add(rows, kind, "fwhm_meV", mm["fwhm_meV"] if lab == "calc" else None,
                      mm["fwhm_meV"] if lab == "exp" else None, "meV")
        plot_pairs.append((kind, c, x, cmps[kind] if (x is not None and c is not None) else None))
    # Stokes shift and 0-0 crossing
    for ab in ("absorption", "ple"):
        if ab in cmps and "emission" in cmps:
            st = {}
            for lab in ("calc", "exp"):
                if lab in cmps[ab] and lab in cmps["emission"]:
                    st[lab] = X.stokes(cmps[ab][lab], cmps["emission"][lab])
            if "exp" in st:
                print(_t(T_STOKES).format(src=_t(KIND[ab]), x=st["exp"], c="—" if "calc" not in st else "{:.0f} meV".format(st["calc"])))
                _rows_add(rows, "stokes", f"stokes_{ab}_meV", st.get("calc"), st["exp"], "meV")
                e00x = X.crossing_e00(meas[ab], meas["emission"], cmps[ab]["exp"], cmps["emission"]["exp"])
                e00c = None
                if "calc" in st and calc.get("absorption") is not None and calc.get("emission") is not None:
                    e00c = X.crossing_e00(calc["absorption"], calc["emission"], cmps[ab]["calc"], cmps["emission"]["calc"])
                if e00x:
                    print(_t(T_E00).format(x=e00x, c="—" if e00c is None else "{:.3f} eV".format(e00c)))
                    _rows_add(rows, "stokes", f"E00_cross_{ab}_eV", e00c, e00x, "eV")
                rep[f"stokes_{ab}"] = {"stokes_meV": st, "E00_cross_eV": {"exp": e00x, "calc": e00c}}
            break
    if plot_pairs:
        X.plot_spectra(out + "_spectra.png", plot_pairs, a.unit, a.shift)
        print(f"Wrote {out}_spectra.png")
    rep["bands"] = cmps
    # ---------------- decay
    if a.decay:
        dec = X.load_decay(a.decay, a.time_unit or None)
        irf = None
        if a.irf:
            ir = X.load_decay(a.irf, a.time_unit or dec["unit"])
            irf = np.interp(dec["t"], ir["t"], ir["y"], left=0.0, right=0.0)
        res = X.fit_decay(dec["t"], dec["y"], a.nexp, irf, a.fit_start, a.fit_end)
        print(_t(T_DEC).format(f=os.path.basename(dec["path"]), n=len(dec["t"]), u=dec["unit"],
                               m=_t(M_RECONV if irf is not None else M_TAIL), p=_t(M_POIS) if res["poisson"] else ""))
        for f in res["fits"]:
            print(_t(T_FIT).format(n=f["n"], taus=" / ".join(f"{v:.4g}" for v in f["tau_ns"]),
                               fr=" / ".join(f"{v:.2f}" for v in f["fraction"]), ti=f["tau_int_ns"], c=f["chi2_red"],
                               p=_t(PREF) if f["n"] == res["preferred"] else ""))
        pref = next(f for f in res["fits"] if f["n"] == res["preferred"])
        for i, v in enumerate(pref["tau_ns"]):
            _rows_add(rows, "decay", f"tau{i + 1}_ns", None, v, "ns")
        kin = X.kinetics(pref, a.plqy, a.phi_prompt)
        if kin:
            if kin["model"] == "single":
                print(_t(T_KIN1).format(q=kin["PLQY"], kr=kin["k_r_S1"], knr=kin["k_nr_S1"]))
            else:
                print(_t(T_KIN2).format(q=kin["PLQY"], pp=kin["Phi_prompt"], pd=kin["Phi_delayed"], kr=kin["k_r_S1"],
                                    ki=kin["k_ISC"], kri=kin["k_RISC"]))
        cr = None
        if a.calc_rates:
            cr = X.find_rates(json.load(open(a.calc_rates, encoding="utf-8")), a.temp)
            if cr is None:
                print(_t(T_NORATES).format(f=a.calc_rates))
        if cr:
            xm = dict(kin or {})
            if pref["n"] == 1:
                xm.setdefault("tau_prompt_s", pref["tau_ns"][0] * 1e-9)
            else:
                xm.setdefault("tau_prompt_s", pref["tau_ns"][0] * 1e-9)
                xm.setdefault("tau_delayed_s", pref["tau_ns"][-1] * 1e-9)
            if kin and kin["model"] == "single":
                xm["tau_prompt_s"] = kin["tau_s"]
            print(_t(T_RATES).format(f=os.path.basename(a.calc_rates), t=cr.get("T_K", a.temp)))
            cmp_r = {}
            for k in ("tau_prompt_s", "tau_delayed_s", "k_r_S1", "k_ISC", "k_RISC", "PLQY"):
                c, x = cr.get(k), xm.get(k)
                if c and x and c > 0 and x > 0 and math.isfinite(c) and math.isfinite(x):
                    r = math.log10(c / x)
                    cmp_r[k] = {"calc": c, "exp": x, "log10_ratio": r}
                    print(_t(T_RATE).format(k=k, c=c, x=x, r=r))
                    _rows_add(rows, "rates", k, c, x, "s or s⁻¹")
            rep["rates"] = cmp_r
        rep["decay"] = {"file": dec["path"], "unit": dec["unit"], "mode": res["mode"], "preferred": res["preferred"],
                        "fits": [{k: v for k, v in f.items() if k not in ("t", "model")} for f in res["fits"]],
                        "kinetics": kin, "calc_rates": cr}
        X.plot_decay(out + "_decay.png", dec, res)
        with open(out + "_decay_fit.csv", "w", newline="", encoding="utf-8") as fh:
            w = csv.writer(fh)
            w.writerow(["t_ns", "measured"] + [f"fit_{f['n']}exp" for f in res["fits"]])
            for i, t in enumerate(dec["t"]):
                w.writerow([f"{t:.6g}", f"{dec['y'][i]:.6g}"] + [f"{np.interp(t, f['t'], f['model'], left=np.nan, right=np.nan):.6g}" for f in res["fits"]])
        print(f"Wrote {out}_decay.png, {out}_decay_fit.csv")
    # ---------------- n, k
    if a.nk:
        xe = X.load_nk(a.nk)
        if not a.calc_nk:
            raise ValueError("--nk needs --calc-nk (refractive JSON or n k table)")
        ce = X.load_calc_nk(a.calc_nk)
        if "n_e" not in xe:
            print(_t(N_ISO))
        r = X.compare_nk(ce, xe)
        print(_t(T_NKHEAD).format(x=os.path.basename(xe["path"]), c=os.path.basename(a.calc_nk), lo=r["range_nm"][0],
                                  hi=r["range_nm"][1]))
        for comp in ("o", "e"):
            if comp not in r:
                continue
            d = r[comp]
            t = _t(T_NKT).format(m=d["mean_dn_transparent"], r=d["rms_dn_transparent"]) if "mean_dn_transparent" in d else ""
            print(_t(T_NK).format(c=comp, m=d["mean_dn"], r=d["rms_dn"], t=t))
            _rows_add(rows, "nk", f"mean_dn_{comp}", d["mean_dn"], None, "")
            for L, v in d["probe"].items():
                print(_t(T_NKP).format(L=L, c=v["calc"], x=v["exp"]))
                _rows_add(rows, "nk", f"n_{comp}_{L}nm", v["calc"], v["exp"], "")
            if "k_max_exp" in d:
                print(_t(T_KMAX).format(kc=d["k_max_calc"], lc=d["lam_kmax_calc"], kx=d["k_max_exp"], lx=d["lam_kmax_exp"],
                                    d=d["d_lam_kmax_nm"]))
                _rows_add(rows, "nk", f"lam_kmax_{comp}_nm", d["lam_kmax_calc"], d["lam_kmax_exp"], "nm")
                _rows_add(rows, "nk", f"k_max_{comp}", d["k_max_calc"], d["k_max_exp"], "")
        if "birefringence" in r:
            b = r["birefringence"]
            print(_t(T_BIR).format(L=b["lam_nm"], c=b["calc"], x=b["exp"]))
            _rows_add(rows, "nk", "birefringence", b["calc"], b["exp"], "")
        rep["nk"] = r
        X.plot_nk(out + "_nk.png", ce, xe)
        print(f"Wrote {out}_nk.png")
    if not (meas or calc or a.decay or a.nk):
        raise ValueError("nothing to compare: give measured data (--pl, --abs, --ple, --phos, --decay, --nk)")
    rep["metrics"] = rows
    with open(out + ".json", "w", encoding="utf-8") as fh:
        json.dump(rep, fh, indent=1, default=lambda o: o.tolist() if hasattr(o, "tolist") else float(o))
    with open(out + "_metrics.csv", "w", newline="", encoding="utf-8") as fh:
        w = csv.writer(fh)
        w.writerow(["group", "quantity", "calc", "exp", "calc_minus_exp", "unit"])
        for r in rows:
            w.writerow([r["group"], r["quantity"]] + ["" if r[k] is None else f"{r[k]:.6g}"
                                                      for k in ("calc", "exp", "calc_minus_exp")] + [r["unit"]])
    print(f"Wrote {out}.json, {out}_metrics.csv")


def add_parsers(sub):
    p = sub.add_parser("exp-compare", help="Measured optical data against the predictions: PL / absorption / PLE / "
                       "phosphorescence spectra (peak, FWHM, onset, Stokes shift, shape overlap), decay curves (one or "
                       "two exponentials, rates with the PLQY) and ellipsometry n, k; text exports of the instruments "
                       "are read directly")
    g = p.add_argument_group("measured")
    g.add_argument("--pl", default="", help="measured PL (fluorescence) spectrum; FILE@N or FILE@name picks a column")
    g.add_argument("--abs", default="", help="measured absorption (absorbance or transmittance) spectrum")
    g.add_argument("--ple", default="", help="measured PL excitation spectrum (compared with the calculated absorption)")
    g.add_argument("--phos", default="", help="measured phosphorescence spectrum (low temperature or delayed gate)")
    g.add_argument("--decay", default="", help="measured PL decay (time, counts)")
    g.add_argument("--irf", default="", help="instrument response of the decay (same time axis): reconvolution fit")
    g.add_argument("--nk", default="", help="measured n, k (ellipsometry export: wavelength or energy, n, k; "
                   "or n_o, k_o, n_e, k_e)")
    g.add_argument("--plqy", type=float, default=None, help="measured PLQY (0–1): rate constants from the decay")
    g.add_argument("--phi-prompt", type=float, default=None, help="measured prompt part of the PLQY (default: from "
                   "the intensity fractions of the fit)")
    c = p.add_argument_group("calculated")
    c.add_argument("--calc-spectrum", default="", help="CSV of the spectrum command (E_eV, absorption, fluorescence, "
                   "phosphorescence)")
    c.add_argument("--calc-abs", default="", help="calculated absorption as a table (x, intensity)")
    c.add_argument("--calc-pl", default="", help="calculated emission as a table (x, intensity)")
    c.add_argument("--calc-phos", default="", help="calculated phosphorescence as a table (x, intensity)")
    c.add_argument("--calc-td", default="", help="Gaussian or ORCA excited-state output: vertical excitations "
                   "broadened into an absorption spectrum")
    c.add_argument("--td-fwhm", type=float, default=0.30, help="--calc-td: Gaussian FWHM / eV")
    c.add_argument("--td-shift", type=float, default=0.0, help="--calc-td: shift of the excitation energies / eV")
    c.add_argument("--calc-rates", default="", help="JSON of tadf, tvcf or emitter-report (k_r, k_ISC, k_RISC, τ, PLQY)")
    c.add_argument("--temp", type=float, default=300.0, help="temperature / K of the calculated rates")
    c.add_argument("--calc-nk", default="", help="refractive JSON (with --e0 or --td) or n k table (--write-nk)")
    o = p.add_argument_group("options")
    o.add_argument("--abs-band", choices=["lowest", "max"], default="lowest",
                   help="absorption band compared: the lowest-energy band (S0→S1) or the strongest")
    o.add_argument("--baseline", choices=["auto", "edge", "none"], default="auto",
                   help="baseline of measured spectra: auto (emission: lowest points; absorption: none), edge, none")
    o.add_argument("--time-unit", default="", choices=["", "ps", "ns", "us", "ms", "s"],
                   help="time unit of the decay when the header does not say")
    o.add_argument("--nexp", type=int, choices=[1, 2], default=2, help="largest number of exponentials fitted")
    o.add_argument("--fit-start", type=float, default=None, help="start of the fitted range / ns (default: maximum)")
    o.add_argument("--fit-end", type=float, default=None, help="end of the fitted range / ns")
    o.add_argument("--shift", action="store_true", help="figure: move each calculated band onto the measured peak")
    o.add_argument("--unit", choices=["nm", "eV"], default="nm", help="x axis of the spectra figure")
    o.add_argument("--out", default="", help="prefix of the outputs (default exp_compare)")
    p.set_defaults(func=cmd_exp_compare)
