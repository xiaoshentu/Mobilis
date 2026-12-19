# -*- coding: utf-8 -*-
"""Command-line front ends of the OLED additions of 1.68: color, bde-gen, bde-read, refractive, evap,
device-diagram, phosphor; theta-calib (1.69)."""
import json
import os

import numpy as np

from .cli_photo import _floats


def _out(a, default):
    return a.out or default


# ------------------------------------------------------------------------------------------------ color
def cmd_color(a):
    """CIE colour coordinates of an emission spectrum and, with --stack, the angular colour shift of the device."""
    from . import colorimetry as C
    from .fret import read_columns
    x, y = read_columns(a.spectrum)
    lam, P, unit, q = C.to_power_nm(x, y, a.x_unit, a.quantity)
    print(f"{a.spectrum}: x axis in {unit}, intensities taken as {q} counts → power per nm")
    m = C.metrics(lam, P, a.gamut, a.white)
    dl = m["dominant_nm"]
    dom = "—" if dl is None else (f"{dl:.1f} nm" if dl > 0 else f"complementary {-dl:.1f} nm (purple)")
    print(f"CIE 1931 (x, y) = ({m['x']:.4f}, {m['y']:.4f}); CIE 1976 (u', v') = ({m['u_prime']:.4f}, {m['v_prime']:.4f})")
    print(f"  peak {m['peak_nm']:.0f} nm, FWHM {m['fwhm_nm']:.0f} nm; dominant wavelength {dom}, excitation purity "
          f"{m['purity']:.3f} (white point {a.white.upper()})")
    print(f"  luminous efficacy of radiation {m['LER_lm_W']:.0f} lm/W")
    print(f"  nearest {a.gamut.upper()} primary {m['nearest_primary']}: Δxy {m['delta_xy_primary']:.4f}, Δu'v' "
          f"{m['delta_uv_primary']:.4f}")
    if m["fraction_outside_380_780"] > 0.01:
        print(f"[note] {100 * m['fraction_outside_380_780']:.1f}% of the spectrum lies outside 380–780 nm (not counted)")
    prefix = _out(a, "color")
    res = {"spectrum": a.spectrum, "x_unit": unit, "quantity": q, "metrics": m}
    pts = [("spectrum", m["x"], m["y"])]
    path = None
    if a.stack:
        from . import outcoupling as OC
        text = open(a.stack, encoding="utf-8").read() if os.path.isfile(a.stack) else a.stack
        files = {}
        for item in a.nk:
            k, _, f = item.partition("=")
            files[k] = OC.read_nk(f)
        theta = a.theta
        if theta is None and a.theta_json:
            theta = json.load(open(a.theta_json, encoding="utf-8"))["theta"]
        theta = 2 / 3 if theta is None else theta
        zf = tuple(float(v) for v in a.z.replace(",", " ").split())
        angles = np.array(_floats(a.angles)) if a.angles else np.arange(0, 85, 5.0)
        ang, I = C.angular_spectra(text, lam, P, theta, zf, files, angles, a.wl_points)
        ac = C.angular_color(ang, lam, I, a.gamut, a.white)
        print(f"Device ({text.strip()}), Θ = {theta:.3f}, emitter position {a.z} of the EML:")
        print(f"  {'θ/°':>5} {'x':>7} {'y':>7} {'Δu′v′':>7} {'peak/nm':>8} {'I/I(0)':>7} {'I/Lamb.':>8}")
        for r in ac["rows"]:
            print(f"  {r['angle_deg']:5.0f} {r['x']:7.4f} {r['y']:7.4f} {r['delta_uv']:7.4f} {r['peak_nm']:8.0f} "
                  f"{r['I_rel']:7.3f} {r['lambertian_ratio']:8.3f}")
        print(f"  largest Δu'v' within 0–60°: {ac['max_delta_uv_0_60']:.4f}, at an angle of {ac['angle_max_delta_uv']:.0f}°")
        res["angular"] = ac
        res["device"] = {"stack": text.strip(), "theta": theta, "z": zf}
        r0 = ac["rows"][0]
        pts.append(("device 0°", r0["x"], r0["y"]))
        path = [(r["x"], r["y"]) for r in ac["rows"]]
        with open(prefix + "_angular.csv", "w", encoding="utf-8") as fh:
            keys = list(ac["rows"][0])
            fh.write(",".join(keys) + "\n")
            for r in ac["rows"]:
                fh.write(",".join(f"{r[k]:.6g}" for k in keys) + "\n")
        with open(prefix + "_angular_spectra.csv", "w", encoding="utf-8") as fh:
            fh.write("lambda_nm," + ",".join(f"I_{v:.0f}deg" for v in ang) + "\n")
            for j in range(0, len(lam), max(1, len(lam) // 800)):
                fh.write(f"{lam[j]:.2f}," + ",".join(f"{I[i, j]:.6g}" for i in range(len(ang))) + "\n")
        C.plot_angular(ac, prefix + "_angular.png", os.path.basename(prefix))
    json.dump(res, open(prefix + ".json", "w", encoding="utf-8"), indent=1, default=float)
    C.plot_cie(pts, prefix + "_cie.png", a.gamut, os.path.basename(prefix), path)
    extra = f", {prefix}_angular.csv, {prefix}_angular_spectra.csv, {prefix}_angular.png" if a.stack else ""
    print(f"Wrote {prefix}.json, {prefix}_cie.png{extra}")


# ------------------------------------------------------------------------------------------------ BDE
def cmd_bde_gen(a):
    """Fragment inputs for the bond dissociation energies of the acyclic single bonds."""
    from . import bde as B
    from .bench import molecule_from_file
    sym, X = molecule_from_file(a.structure)
    states = tuple(s.strip() for s in a.states.split(",") if s.strip())
    name = a.name or os.path.splitext(os.path.basename(a.structure))[0]
    man = B.generate(list(sym), X, a.outdir, name, states, a.with_h, a.method, a.nproc, a.mem, not a.no_freq)
    print(f"{a.structure}: {len(sym)} atoms, {len(man['bonds'])} distinct bonds to cut, {len(man['fragments'])} "
          f"fragments, {len(man['jobs'])} jobs ({man['method']}{', opt+freq' if man['freq'] else ', opt'})")
    for b in man["bonds"]:
        eq = "" if b["multiplicity"] == 1 else f" (×{b['multiplicity']}: {', '.join(b['equivalent'])})"
        fa = next(f for f in man["fragments"] if f["id"] == b["frag_a"])
        fb = next(f for f in man["fragments"] if f["id"] == b["frag_b"])
        print(f"  {b['id']} {b['label']}{eq}: {fa['id']} {fa['formula']} + {fb['id']} {fb['formula']}")
    print(f"Wrote {len(man['jobs'])} gjf, run_bde.bat and bde_manifest.json to {a.outdir}")
    print("The parent outputs (S0, cation, anion opt / opt+freq; S1, T1) must use the same method and basis: "
          "batch1-gen jobs 01–05")


def cmd_bde_read(a):
    """Bond dissociation energies from the finished fragment jobs and the parent outputs."""
    from . import bde as B
    rows, info = B.analyze(a.folder, a.s0, a.cation or None, a.anion or None, a.s1 or None, a.t1 or None,
                           a.e_s1, a.e_t1, a.energy)
    if info["missing"]:
        print(f"[note] {len(info['missing'])} fragment output(s) missing or unfinished: " + ", ".join(info["missing"][:10]))
    if not rows:
        raise SystemExit("no bond with finished fragment jobs")
    ex = (f"E(S1) {info['E_S1_eV']:.3f} eV" if info["E_S1_eV"] is not None else "no S1") + ", " + \
         (f"E(T1) {info['E_T1_eV']:.3f} eV" if info["E_T1_eV"] is not None else "no T1")
    print(f"BDE from {info['energy']} energies ({info['method']}); {ex}")
    print(f"  {'bond':<14} {'×':>2} {'S0':>6} {'S1':>6} {'T1':>6} {'M+':>6} {'M-':>6} {'S0−2T1':>7} {'M+−T1':>6} "
          f"{'M-−T1':>6}  (eV)")

    def f(v):
        return f"{v:6.2f}" if v is not None else f"{'—':>6}"
    for r in rows:
        print(f"  {r['label']:<14} {r['multiplicity']:>2} {f(r['BDE_S0_eV'])} {f(r['BDE_S1_eV'])} {f(r['BDE_T1_eV'])} "
              f"{f(r['BDE_cation_eV'])} {f(r['BDE_anion_eV'])} {f(r['margin_TTA_eV']):>7} "
              f"{f(r['margin_TPA_cation_eV'])} {f(r['margin_TPA_anion_eV'])}")
    neg = [r["label"] for r in rows if any((r[k] is not None and r[k] < 0) for k in
                                           ("BDE_S1_eV", "BDE_T1_eV", "margin_TTA_eV", "margin_TPA_cation_eV",
                                            "margin_TPA_anion_eV"))]
    if neg:
        print("Negative values (dissociation energetically possible from that state / process): " + ", ".join(neg))
    print("BDE(S1/T1) = BDE(S0) − E_ad; S0−2T1: hot exciton after triplet–triplet annihilation; M±−T1: hot polaron "
          "after triplet–polaron annihilation")
    prefix = _out(a, os.path.join(a.folder, "bde"))
    json.dump({"info": info, "bonds": rows}, open(prefix + ".json", "w", encoding="utf-8"), indent=1, default=float)
    keys = [k for k in rows[0] if k != "equivalent"]
    with open(prefix + ".csv", "w", encoding="utf-8") as fh:
        fh.write(",".join(keys) + "\n")
        for r in rows:
            fh.write(",".join("" if r[k] is None else (f"{r[k]:.5f}" if isinstance(r[k], float) else str(r[k]))
                              for k in keys) + "\n")
    B.plot(rows, info, prefix + ".png", os.path.basename(a.folder.rstrip("/\\")))
    print(f"Wrote {prefix}.json, {prefix}.csv, {prefix}.png")


# ------------------------------------------------------------------------------------------------ refractive
REFR_KEYS = ("n_o", "n_e", "n_iso", "birefringence", "vuks_birefringence", "S_long_alpha", "N_cm-3")


def _refractive_thole(a, RF, alpha, sym, X, M):
    """refractive --thole: per-molecule Thole tensors in the film conformations, tensor Clausius–Mossotti."""
    from . import filmoptics as FT
    from . import seedagg as SA
    if not sym:
        raise SystemExit("--thole needs the geometry of the polarizability job (Gaussian output with archive, fchk "
                         "or ORCA output)")
    films = []
    for f in a.film:
        got, miss = SA.expand([f])
        films += got
        for d in miss:
            print(f"[note] {d}: no finished film, skipped")
    if not films:
        raise SystemExit("--thole needs --film (film frames, film directory or seeds directory)")
    cal = FT.calibrate(sym, X, np.asarray(alpha) * FT.BOHR3_A3, a.thole_fit)
    w_r, w_m = cal["principal_ref"], cal["principal_model"]
    print(f"Thole model calibrated on {a.polar} ({cal['mode']}): atomic α × {cal['scale']:.3f}, damping a = "
          f"{cal['a']:.2f}")
    print(f"  principal α / Å³: reference {w_r[0]:.1f}, {w_r[1]:.1f}, {w_r[2]:.1f}; Thole {w_m[0]:.1f}, {w_m[1]:.1f}, "
          f"{w_m[2]:.1f} (anisotropy {cal['anisotropy_ref']:.1f} → {cal['anisotropy_model']:.1f})")
    if cal["mode"] == "iso" and abs(cal["anisotropy_model"] - cal["anisotropy_ref"]) > 0.15 * cal["anisotropy_ref"]:
        print("[note] the molecular anisotropy differs by more than 15 %: --thole-fit full fits it as well")
    td = None
    if a.td:
        td = RF.read_td_states(a.td)
        if a.td_shift:
            td["E_eV"] = np.asarray(td["E_eV"], float) + a.td_shift
    factor = FT.dispersion_factor(a.wavelength, a.e0, td, np.asarray(alpha), a.gamma, a.e_bg, a.lineshape)
    lam_txt = (f"{a.wavelength:g} nm (α × {factor:.3f} from " + ("the excited states" if td else "E0") + ")") \
        if (a.e0 or td) else "long wavelength (static α; give --td or --e0 for a wavelength)"
    N_given = rho_N = None
    if a.density:
        rho_N = a.density * RF.N_A / M
        N_given = rho_N
    per = []
    for lab, f in films:
        r = FT.analyse_film(f, sym, cal, a.resname or None, None, 10 * a.trim, 10 * a.trim, N_given, factor,
                            a.profile or None, a.max_mol or None)
        r["label"] = lab
        per.append(r)
        if r["thin_film"]:
            print(f"[note] {lab}: film too thin to leave out {a.trim:g} nm at each surface; all molecules used (the "
                  "density from the film is then too low: give --density)")
        print(f"  {lab}: {r['molecules_per_frame']:.0f} interior molecules × {r['frames']} frames, N = "
              f"{r['N_cm-3']:.3e} cm⁻³" + ("" if N_given else " (from the film)") + f", S(long α axis) "
              f"{r['S_long_alpha']:+.3f}: n_o {r['n_o']:.4f}, n_e {r['n_e']:.4f}, Δn {r['birefringence']:+.4f}")
    print(f"Tensor Clausius–Mossotti at {lam_txt}:")
    agg = SA.aggregate(per, REFR_KEYS)
    if len(per) > 1:
        print(f"  {len(per)} films (seeds), mean ± standard deviation:")
    print(f"  n_o = {SA.fmt(agg['n_o'], 4, False)},  n_e = {SA.fmt(agg['n_e'], 4, False)}")
    print(f"  Δn = n_e − n_o = {SA.fmt(agg['birefringence'], 4)}   (Vuks form with the same tensors: "
          f"{SA.fmt(agg['vuks_birefringence'], 4)})")
    print("  Δn < 0: molecules on average lying flat; > 0: standing")
    prefix = _out(a, "refractive")
    out = {"method": "thole", "polar": a.polar, "calibration": {k: v for k, v in cal.items() if k != "alpha"},
           "wavelength_nm": a.wavelength if (a.e0 or td) else None, "factor": factor, "M_g_mol": M,
           "density_g_cm3": a.density, "trim_nm": a.trim, "films": per, "aggregate": agg, "n_seeds": len(per)}
    out.update({k: agg[k]["mean"] for k in REFR_KEYS})
    out.update({k + "_sd": agg[k]["sd"] for k in REFR_KEYS})
    if a.profile and len(per) == 1 and per[0].get("depth_profile"):
        out["depth_profile"] = per[0]["depth_profile"]
    for r in per:
        r.pop("all", None)
    json.dump(out, open(prefix + ".json", "w", encoding="utf-8"), indent=1, default=float)
    msg = f"Wrote {prefix}.json"
    if a.write_nk:
        RF.write_nk(a.write_nk, agg["n_o"]["mean"])
        msg += f", {a.write_nk} (n_o)"
    if a.write_nk_e:
        RF.write_nk(a.write_nk_e, agg["n_e"]["mean"])
        msg += f", {a.write_nk_e} (n_e)"
    print(msg)


def cmd_refractive(a):
    """In-plane and out-of-plane refractive indices of an amorphous film (Lorentz–Lorenz / Vuks)."""
    from . import refractive as RF
    if isinstance(a.film, str):                         # called with a namespace of an older version
        a.film = [a.film] if a.film else []
    alpha, sym, X = RF.read_polar(a.polar)
    w, _ = RF.principal(alpha)
    print(f"{a.polar}: α principal values {w[0]:.1f}, {w[1]:.1f}, {w[2]:.1f} bohr³ (isotropic {w.mean():.1f} bohr³ = "
          f"{w.mean() * 0.148185:.1f} Å³)")
    M = a.mw
    if M is None:
        if not sym:
            raise SystemExit("give --mw (no geometry in this output)")
        from .gaussian_io import MASSES
        M = float(sum(MASSES[s] for s in sym))
        print(f"  molar mass from the geometry: {M:.2f} g/mol")
    if getattr(a, "thole", False):
        if a.density is None and a.density_json:
            d = json.load(open(a.density_json, encoding="utf-8"))
            a.density = d.get("density_interior_g_cm3") or d.get("density_g_cm3")
        return _refractive_thole(a, RF, alpha, sym, X, M)
    if a.film:
        if len(a.film) > 1 or os.path.isdir(a.film[0]):
            raise SystemExit("several films or a film directory: use --thole")
        a.film = a.film[0]
    rho = a.density
    if rho is None and a.density_json:
        d = json.load(open(a.density_json, encoding="utf-8"))
        rho = d.get("density_interior_g_cm3") or d.get("density_g_cm3")
    if rho is None:
        raise SystemExit("give --density or --density-json (bulk.json of bulk-run or the film-density JSON)")
    if a.film:
        if not sym:
            raise SystemExit("--film needs the geometry of the polarizability job (Gaussian output with archive, fchk "
                             "or ORCA output)")
        pm = {} if (a.profile or a.td) else None
        from .filmorder import parse_atoms
        T, S, rmax, nres = RF.film_tensor(a.film, sym, X, alpha, a.resname or None, per_molecule=pm,
                                          fit_atoms=parse_atoms(a.fit_atoms, len(sym)), max_rmsd=a.max_rmsd)
        src = f"MD film {a.film} ({nres} molecules per frame, fit RMSD ≤ {rmax:.2f} Å): S(long axis) = {S:.3f}"
    elif a.S is not None:
        T, src = RF.uniaxial_tensor(alpha, a.S), f"order parameter of the long polarizability axis S = {a.S:.3f}"
    elif a.theta is not None:
        S = 1 - 1.5 * a.theta
        T, src = RF.uniaxial_tensor(alpha, S), (f"Θ = {a.theta:.3f} of the long polarizability axis (S = {S:.3f}); "
                                                "Θ of the transition dipole only if it lies along that axis")
    else:
        T, src = np.eye(3) * w.mean(), "isotropic film"
    r = RF.indices(T, rho, M)
    print(f"Orientation: {src}")
    print(f"ρ = {rho:.3f} g/cm³, M = {M:.1f} g/mol → N = {r['N_cm-3']:.3e} cm⁻³, Kα_iso = {r['K_alpha_iso']:.3f}")
    print(f"  n̄ = {r['n_iso']:.4f};  n_o (in-plane) = {r['n_o']:.4f},  n_e (normal) = {r['n_e']:.4f},  "
          f"Δn = n_e − n_o = {r['birefringence']:+.4f}")
    print("  static electronic α: n at long wavelength; at visible wavelengths n is a few per cent higher "
          "(frequency-dependent α)")
    prefix = _out(a, "refractive")
    out = {"polar": a.polar, "alpha_bohr3": np.asarray(alpha).tolist(), "alpha_lab_bohr3": np.asarray(T).tolist(),
           "orientation": src, "density_g_cm3": rho, "M_g_mol": M, **r}
    disp = None
    if a.e0:
        disp = RF.dispersion(T, rho, M, a.e0, RF.lambda_grid(a.lam))
        out["dispersion"] = disp
        out["E0_eV"] = a.e0
        print(f"Dispersion (one oscillator, E0 = {a.e0:g} eV = {RF.HC_EV_NM / a.e0:.0f} nm):")
        print("    λ/nm     n̄       n_o      n_e      Δn")
        for d in disp:
            print(f"  {d['lambda_nm']:6.0f}  {d['n_iso']:.4f}  {d['n_o']:.4f}  {d['n_e']:.4f}  {d['birefringence']:+.4f}")
    if a.td:
        td = RF.read_td_states(a.td)
        if a.td_shift:
            td["E_eV"] = np.asarray(td["E_eV"], float) + a.td_shift
            print(f"  excited-state energies shifted by {a.td_shift:+g} eV (--td-shift)")
        if not sym:
            raise SystemExit("--td needs the geometry of the polarizability job (to rotate the transition dipoles)")
        d_au, rmsd = RF.align_states(td, sym, X)
        if a.film:
            lab = RF.lab_operator(R=np.concatenate(pm["R"]))
        elif a.S is not None or a.theta is not None:
            lab = RF.lab_operator(alpha=alpha, S=a.S if a.S is not None else 1 - 1.5 * a.theta)
        else:
            lab = RF.lab_operator()
        rows, info = RF.sos_dispersion(alpha, td["E_eV"], d_au, lab, r["N_cm-3"], RF.lambda_grid(a.lam), a.gamma,
                                       a.e_bg, shape=a.lineshape)
        disp = rows
        out["dispersion"] = rows
        out["sos"] = {**info, "td_shift_eV": a.td_shift, "td": a.td, "n_states": int(len(td["E_eV"])),
                      "fit_rmsd_A": rmsd}
        print(f"Dispersion and absorption from {len(td['E_eV'])} excited states of {a.td} ("
              + ("Gaussian FWHM " if a.lineshape == "gauss" else "Lorentz width ") + f"{a.gamma:g} eV; frames fitted, RMSD {rmsd:.2f} Å):")
        print(f"  the states give {100 * info['covered_fraction']:.0f}% of the static α; the rest is one oscillator at "
              f"{info['E_bg_eV']:.2f} eV")
        if info["covered_fraction"] > 1.05:
            print("[note] the states give more than the static α (TD functional or basis differ from the polar job): "
                  "use the same method for both")
        print("    λ/nm     n_o     k_o      n_e     k_e      Δn")
        for d in rows:
            print(f"  {d['lambda_nm']:6.0f}  {d['n_o']:.4f}  {d['k_o']:.4f}  {d['n_e']:.4f}  {d['k_e']:.4f}  "
                  f"{d['birefringence']:+.4f}")
        kmax = max(rows, key=lambda d: max(d["k_o"], d["k_e"]))
        print(f"  strongest absorption in the range at {kmax['lambda_nm']:.0f} nm: k_o = {kmax['k_o']:.3f}, "
              f"k_e = {kmax['k_e']:.3f}" + (" (k_e > k_o: transition dipoles out of the plane)"
                                             if kmax["k_e"] > kmax["k_o"] else ""))
    if a.profile:
        if not a.film:
            raise SystemExit("--profile needs --film")
        nfr = len(pm["T"])
        prof = RF.depth_profile(np.concatenate(pm["T"]), np.concatenate(pm["z"]), float(np.mean(pm["area"])), nfr,
                                a.profile)
        out["depth_profile"] = prof
        print(f"Depth profile (slices of {a.profile:g} Å along the film normal, {nfr} frames; surfaces with few "
              f"molecules skipped):")
        print("    z/Å         N/cm⁻³     n_o      n_e      Δn")
        for p in prof:
            print(f"  {p['z0']:6.1f}–{p['z1']:<6.1f} {p['N_cm-3']:.3e}  {p['n_o']:.4f}  {p['n_e']:.4f}  "
                  f"{p['birefringence']:+.4f}")
        import csv
        with open(prefix + "_profile.csv", "w", newline="", encoding="utf-8") as fh:
            w = csv.writer(fh)
            w.writerow(["z0_A", "z1_A", "molecules", "N_cm-3", "n_o", "n_e", "birefringence"])
            for p in prof:
                w.writerow([f"{p[k]:.6g}" for k in ("z0", "z1", "molecules", "N_cm-3", "n_o", "n_e", "birefringence")])
    json.dump(out, open(prefix + ".json", "w", encoding="utf-8"), indent=1, default=float)
    msg = f"Wrote {prefix}.json"
    if a.write_nk and a.td:
        RF.write_nk_complex(a.write_nk, disp, "o")
        msg += f", {a.write_nk} (n_o, k_o (λ); outcouple --nk NAME={a.write_nk})"
    elif a.write_nk:
        if disp:
            RF.write_nk_table(a.write_nk, disp, "n_o")
            msg += f", {a.write_nk} (n_o(λ); outcouple --nk NAME={a.write_nk}; outcouple treats layers as isotropic)"
        else:
            RF.write_nk(a.write_nk, r["n_o"])
            msg += (f", {a.write_nk} (n_o, constant; outcouple --nk NAME={a.write_nk}; outcouple treats layers as "
                    "isotropic)")
    if a.write_nk_e and a.td:
        RF.write_nk_complex(a.write_nk_e, disp, "e")
        msg += f", {a.write_nk_e} (n_e, k_e)"
    elif a.write_nk_e:
        if disp:
            RF.write_nk_table(a.write_nk_e, disp, "n_e")
        else:
            RF.write_nk(a.write_nk_e, r["n_e"])
        msg += f", {a.write_nk_e} (n_e)"
    print(msg)


# ------------------------------------------------------------------------------------------------ evaporation
def cmd_evap(a):
    """Sublimation enthalpy from MD, sublimation temperature vs source vapour pressure, homolysis temperature."""
    from . import evaporation as EV
    if a.bulk_xvg:
        eb, ebe = EV.read_xvg_mean(a.bulk_xvg)
    elif a.e_bulk is not None:
        eb, ebe = a.e_bulk, 0.0
    else:
        raise SystemExit("give --bulk-xvg or --e-bulk (potential energy of the bulk box, kJ/mol)")
    if a.gas_xvg:
        eg, ege = EV.read_xvg_mean(a.gas_xvg)
    elif a.e_gas is not None:
        eg, ege = a.e_gas, 0.0
    else:
        raise SystemExit("give --gas-xvg or --e-gas (potential energy of one isolated molecule, kJ/mol)")
    rho, n_mol, T = a.density, a.n_mol, a.temp
    if a.bulk_json:
        d = json.load(open(a.bulk_json, encoding="utf-8"))
        rho = rho or d.get("density_g_cm3")
        T = T or d.get("T")
        n_mol = n_mol or d.get("n_total") or sum(d.get("counts", [])) or None
    if not (rho and n_mol and T):
        raise SystemExit("need --density, --n-mol and --temp (or --bulk-json)")
    c = EV.cohesive(eb, n_mol, eg, a.mw, rho, T)
    err = (ebe / n_mol) ** 2 + ege ** 2
    print(f"E_pot bulk {eb:.1f} kJ/mol ({n_mol} molecules), gas {eg:.1f} kJ/mol, T = {T:g} K, ρ = {rho:.3f} g/cm³")
    print(f"  E_coh = {c['E_coh_kJ_mol']:.1f} ± {err ** 0.5:.1f} kJ/mol; ΔH_sub = {c['dH_sub_kJ_mol']:.1f} kJ/mol "
          f"({c['dH_sub_eV']:.3f} eV); CED = {c['CED_MPa']:.0f} J/cm³; δ = {c['hildebrand_MPa05']:.1f} MPa^½")
    res = {"cohesion": c, "T_K": T}
    dS = a.dS_sub
    if dS is None and a.ref_T is not None:
        dS = EV.dS_from_reference(c["dH_sub_kJ_mol"], a.ref_T, a.ref_p)
        print(f"  ΔS_sub = {dS:.1f} J mol⁻¹ K⁻¹ from the reference point {a.ref_T:g} K at {a.ref_p:g} Pa")
    if dS is not None:
        rows = [{"p_Pa": p, "T_K": EV.T_sub(c["dH_sub_kJ_mol"], dS, p)} for p in _floats(a.p_vap)]
        print("  sublimation temperature vs vapour pressure at the source: " +
              ", ".join(f"{r['p_Pa']:g} Pa → {r['T_K'] - 273.15:.0f} °C" for r in rows))
        res.update(dS_sub=dS, T_sub=rows)
    else:
        print("[note] no sublimation temperature: ΔS_sub is not given by the MD; give --dS-sub or a measured point "
              "--ref-T (K) at --ref-p (Pa)")
    bde, lab = a.bde, None
    if bde is None and a.bde_json:
        lab, bde = EV.weakest_bond(a.bde_json)
    if bde is not None:
        Td = EV.T_decomp(bde, a.A, a.k_crit)
        print(f"  weakest bond{(' ' + lab) if lab else ''}: BDE(S0) {bde:.2f} eV, homolysis at k = {a.k_crit:g} s⁻¹ (A = {a.A:g} s⁻¹) "
              f"above {Td - 273.15:.0f} °C (upper bound for decomposition by homolysis)")
        res.update(weakest_bond=lab, BDE_eV=bde, T_homolysis_K=Td)
        if dS is not None:
            print("  window T_homolysis − T_sub: " +
                  ", ".join(f"{r['p_Pa']:g} Pa: {Td - r['T_K']:.0f} K" for r in res["T_sub"]))
    prefix = _out(a, "evap")
    json.dump(res, open(prefix + ".json", "w", encoding="utf-8"), indent=1, default=float)
    print(f"Wrote {prefix}.json")


# ------------------------------------------------------------------------------------------------ device diagram
def cmd_device(a):
    """Energy-level diagram of an OLED stack and checks of injection steps, traps and triplet confinement."""
    from . import devicestack as DS
    db = dict(DS.TYPICAL)
    if a.levels:
        db.update(DS.read_levels(a.levels))
        src = f"{a.levels} (+ built-in typical values)"
    else:
        src = "built-in typical values (±0.2–0.3 eV between reports; give --levels for referenced values)"
    em = {}
    for who, d in (("emitter", (a.emitter_ip, a.emitter_ea, a.emitter_s1, a.emitter_t1)),
                   ("host", (a.host_ip, a.host_ea, None, a.host_t1))):
        nm = getattr(a, f"{who}_name")
        if any(v is not None for v in d):
            em[nm] = {k: v for k, v in zip(("homo", "lumo", "s1", "t1"), d) if v is not None}
            em[nm]["role"] = "host" if who == "host" else "emitter"
    layers = DS.parse_stack(a.stack, db, em)
    res = DS.analyze(layers, a.barrier_warn, a.trap_warn, a.t1_margin)
    print(f"Levels: {src}")
    print("Holes (anode → EML), steps in eV (+ uphill):")
    for s in res["holes"]:
        tag = " (electrode, vacuum-level alignment)" if s["electrode"] else (" (charge generation)" if s["charge_generation"] else "")
        print(f"  {s['from']:>8} → {s['to']:<8} {s['step_eV']:+.2f}{tag}")
    print("Electrons (cathode → EML):")
    for s in res["electrons"]:
        tag = " (electrode, vacuum-level alignment)" if s["electrode"] else ""
        print(f"  {s['from']:>8} → {s['to']:<8} {s['step_eV']:+.2f}{tag}")
    if "hole_trap_eV" in res or "electron_trap_eV" in res:
        print(f"Emitter in {res['eml']}: hole trap {res.get('hole_trap_eV', float('nan')):+.2f} eV, electron trap "
              f"{res.get('electron_trap_eV', float('nan')):+.2f} eV")
    for c in res.get("triplet_confinement", []):
        print(f"  T1({c['layer']}) − T1(emitter) = {c['dT1_eV']:+.2f} eV")
    for n in res["notes"]:
        print(f"[note] {n}")
    prefix = _out(a, "device")
    json.dump({"layers": layers, "analysis": res, "levels": src}, open(prefix + ".json", "w", encoding="utf-8"),
              indent=1, default=float)
    DS.plot(layers, prefix + ".png", os.path.basename(prefix))
    print(f"Wrote {prefix}.json, {prefix}.png")


# ------------------------------------------------------------------------------------------------ phosphor
def cmd_phosphor(a):
    """T1 sublevels: zero-field splitting, radiative rates, τ(T); fit to measured lifetimes."""
    from . import phosphor as PH
    temps = _floats(a.temps)
    th, fit, exp = None, None, None
    if a.orca_soc:
        E, f = PH.read_orca_soc(a.orca_soc)
        kr = PH.rates_from_f(E, f, a.n)
        print(f"{a.orca_soc}: lowest three SOC states {E[0]:.1f}, {E[1]:.1f}, {E[2]:.1f} cm⁻¹, f = "
              f"{f[0]:.2e}, {f[1]:.2e}, {f[2]:.2e}")
    elif a.levels_cm:
        E = np.array(_floats(a.levels_cm))
        if a.f:
            kr = PH.rates_from_f(E, _floats(a.f), a.n)
        elif a.kr:
            kr = np.array(_floats(a.kr))
        else:
            raise SystemExit("--levels-cm needs --f or --kr")
    else:
        E = kr = None
    if E is not None:
        if len(E) != 3:
            raise SystemExit("three sublevels needed")
        knr = np.array(_floats(a.knr)) if a.knr else np.zeros(3)
        th = PH.thermal(E, kr, knr, temps)
        print(f"ZFS: ΔE12 = {th['ZFS_12_cm']:.2f} cm⁻¹, ΔE13 = {th['ZFS_13_cm']:.2f} cm⁻¹ ({th['ZFS_meV']:.2f} meV); "
              f"n = {a.n:g}")
        for i in range(3):
            print(f"  sublevel {i + 1}: k_r = {th['k_r_sub_s'][i]:.3e} s⁻¹, τ = {th['tau_sub_us'][i]:.3g} μs")
        print(f"  {'T/K':>6} {'k_r/s⁻¹':>10} {'τ/μs':>9} {'PLQY':>6}")
        for r in th["series"]:
            print(f"  {r['T_K']:6.0f} {r['k_r_s']:10.3e} {r['tau_us']:9.3g} {r['PLQY']:6.3f}")
    if a.exp_tau:
        pts = [tuple(float(v) for v in x.split(":")) for x in a.exp_tau.replace(";", ",").split(",") if x.strip()]
        T, tau = np.array([p[0] for p in pts]), np.array([p[1] for p in pts])
        exp = (T, tau)
        fit = PH.fit_tau(T, tau)
        print(f"Fit to {len(T)} measured lifetimes: ΔE12 = {fit['ZFS_12_cm']:.1f} cm⁻¹, ΔE13 = {fit['ZFS_13_cm']:.1f} "
              f"cm⁻¹; τ_1 = {1e6 / fit['k1_s']:.3g} μs, τ_2 = {1e6 / fit['k2_s']:.3g} μs, τ_3 = {1e6 / fit['k3_s']:.3g} μs; "
              f"rms {100 * fit['rms_rel']:.1f}%")
        if fit["underdetermined"]:
            print("[note] fewer than 6 temperatures for 5 parameters: the fit is not unique")
        if th is None:
            th = PH.thermal([0.0, fit["ZFS_12_cm"], fit["ZFS_13_cm"]], [fit["k1_s"], fit["k2_s"], fit["k3_s"]],
                            (0, 0, 0), temps)
    if th is None:
        raise SystemExit("give --orca-soc, --levels-cm or --exp-tau")
    prefix = _out(a, "phosphor")
    json.dump({"sublevels": th, "fit": fit}, open(prefix + ".json", "w", encoding="utf-8"), indent=1, default=float)
    PH.plot(th, prefix + ".png", exp, fit, os.path.basename(prefix))
    print(f"Wrote {prefix}.json, {prefix}.png")


# ------------------------------------------------------------------------------------------------ parsers

# ------------------------------------------------------------------------------------------------ theta-calib
def cmd_theta_calib(a):
    """Calibration of computed Θ (vapour-deposition MD) on emitters of the same series with measured Θ."""
    from . import thetacalib as TC
    refs, pred = [], []
    if a.table:
        refs, pred = TC.read_table(a.table)
    for item in a.ref:
        calc, sep, exp = item.rpartition("=")
        if not sep or not calc:
            raise SystemExit(f"--ref {item}: write computed=measured, e.g. MOL_theta.json=0.92 or 0.97=92")
        t, _ = TC.read_theta(calc)
        refs.append((TC.name_of(calc), t, TC.as_theta(exp)))
    for item in a.predict:
        t, _ = TC.read_theta(item)
        pred.append((TC.name_of(item), t))
    try:
        r = TC.calibrate(refs, pred, a.model)
    except ValueError as e:
        raise SystemExit(str(e))
    form = (f"S_exp = {r['k']:.3f} · S_calc   (Θ_cal = 2/3 + {r['k']:.3f} (Θ_calc − 2/3))" if r["model"] == "scale"
            else f"S_exp = {r['a']:+.3f} + {r['k']:.3f} · S_calc")
    print(f"Θ calibration on {r['n_ref']} reference emitters, S = 1 − 3Θ/2: {form}")
    if r["loo_rms"] is not None:
        print(f"  leave-one-out error of Θ: RMS {100 * r['loo_rms']:.1f}%, mean |ΔΘ| {100 * r['loo_mae']:.1f}%, "
              f"largest {100 * r['loo_max']:.1f}%")
    if r["spearman_rho"] is not None:
        print(f"  Spearman ρ (computed vs measured Θ) = {r['spearman_rho']:.2f}")
    print(f"  {'emitter':<16} {'Θ_calc/%':>9} {'Θ_cal/%':>8} {'Θ_exp/%':>8} {'LOO/%':>7}")
    for x in r["references"]:
        lo = "" if x["loo_error"] is None else f"{100 * x['loo_error']:+7.1f}"
        print(f"  {x['name']:<16} {100 * x['theta_calc']:9.1f} {100 * x['theta_cal']:8.1f} {100 * x['theta_exp']:8.1f} {lo:>7}")
    for x in r["predictions"]:
        u = "" if x["uncertainty"] is None else f" ± {100 * x['uncertainty']:.1f}"
        print(f"  {x['name']:<16} {100 * x['theta_calc']:9.1f} {100 * x['theta_cal']:8.1f}{u}   (prediction)")
    for w in r["warnings"]:
        print(f"[note] {w}")
    if a.out:
        with open(a.out, "w", encoding="utf-8") as fh:
            json.dump(r, fh, indent=1, ensure_ascii=False)
        print(f"written {a.out}")
    if a.write_dir:
        os.makedirs(a.write_dir, exist_ok=True)
        for x in r["predictions"] + r["references"]:
            f = os.path.join(a.write_dir, f"{x['name']}_theta_cal.json")
            with open(f, "w", encoding="utf-8") as fh:
                json.dump({"theta": x["theta_cal"], "theta_calc": x["theta_calc"], "theta_exp": x.get("theta_exp"),
                           "uncertainty": x.get("uncertainty", r["loo_rms"]), "calibration": {
                               k: r[k] for k in ("model", "a", "k", "n_ref", "loo_rms", "definition")}}, fh, indent=1)
        print(f"written {len(r['predictions']) + len(r['references'])} files *_theta_cal.json in {a.write_dir} "
              "(outcouple --theta-json)")

def add_parsers(sub):
    p = sub.add_parser("color", help="CIE 1931 / 1976 colour coordinates, dominant wavelength, purity and luminous "
                       "efficacy of an emission spectrum; with --stack the angle-resolved colour shift of the OLED")
    p.add_argument("--spectrum", required=True, help="emission spectrum: x (nm or eV) and intensity; 'file.csv:column' "
                   "picks a column (e.g. the fluorescence column of spectrum)")
    p.add_argument("--x-unit", choices=["auto", "nm", "ev"], default="auto", help="unit of the x column")
    p.add_argument("--quantity", choices=["auto", "photon", "power"], default="auto",
                   help="photon counts or power (auto: per eV → photon, as written by spectrum; per nm → power)")
    p.add_argument("--gamut", choices=["bt2020", "dci-p3", "srgb", "ntsc"], default="bt2020",
                   help="colour gamut whose nearest primary is reported")
    p.add_argument("--white", choices=["d65", "e", "c"], default="d65", help="white point for the dominant wavelength")
    p.add_argument("--stack", default="", help="device stack as for outcouple (text or file): angular colour shift")
    p.add_argument("--theta", type=float, default=None, help="horizontal dipole ratio Θ (default 2/3)")
    p.add_argument("--theta-json", default="", help="JSON of the theta command")
    p.add_argument("--z", default="0.5", help="emitter position(s) in the EML (fractions from the substrate side)")
    p.add_argument("--nk", nargs="*", default=[], help="optical constants NAME=file (λ n k), as for outcouple")
    p.add_argument("--angles", default="", help="viewing angles / ° (default 0–80 in steps of 5)")
    p.add_argument("--wl-points", type=int, default=41, help="wavelengths at which the cavity is computed")
    p.add_argument("--out", default="", help="prefix of the output files")
    p.set_defaults(func=cmd_color)

    p = sub.add_parser("bde-gen", help="Bond dissociation energies: Gaussian inputs of the radical (and ion) fragments "
                       "of every acyclic single bond, equivalent bonds grouped")
    p.add_argument("structure", help="parent structure (S0 output / fchk / xyz / gjf / pdb)")
    p.add_argument("--outdir", default="bde", help="folder of the fragment jobs")
    p.add_argument("--name", default="", help="name prefix of the jobs (default: file name)")
    p.add_argument("--states", default="cation,anion", help="ionic fragments to compute: cation, anion (comma list; "
                   "empty for neutral radicals only)")
    p.add_argument("--with-h", action="store_true", help="also cut bonds to hydrogen")
    p.add_argument("--method", default="b3lyp", help="method as in batch1-gen (b3lyp, wb97xd, pbe0, … or a Gaussian "
                   "method/basis string); use that of the parent jobs")
    p.add_argument("--nproc", type=int, default=32)
    p.add_argument("--mem", default="40GB")
    p.add_argument("--no-freq", action="store_true", help="opt only (electronic BDE); default opt+freq (enthalpies)")
    p.set_defaults(func=cmd_bde_gen)

    p = sub.add_parser("bde-read", help="Bond dissociation energies in S0, S1, T1, cation and anion from the fragment "
                       "jobs and the parent outputs; margins against TTA and triplet–polaron annihilation")
    p.add_argument("folder", help="folder of bde-gen")
    p.add_argument("--s0", required=True, help="parent S0 output (opt or opt+freq)")
    p.add_argument("--cation", default="", help="parent cation output (opt / opt+freq)")
    p.add_argument("--anion", default="", help="parent anion output")
    p.add_argument("--s1", default="", help="parent S1 output (TD opt): adiabatic E(S1)")
    p.add_argument("--t1", default="", help="parent T1 output (TD opt): adiabatic E(T1)")
    p.add_argument("--e-s1", type=float, default=None, help="E(S1) / eV instead of --s1")
    p.add_argument("--e-t1", type=float, default=None, help="E(T1) / eV instead of --t1")
    p.add_argument("--energy", choices=["auto", "electronic", "enthalpy"], default="auto",
                   help="auto: enthalpies when every output has a frequency calculation")
    p.add_argument("--out", default="", help="prefix of the output files (default FOLDER/bde)")
    p.set_defaults(func=cmd_bde_read)

    p = sub.add_parser("refractive", help="Refractive indices n_o (in-plane) and n_e (film normal) of an amorphous "
                       "film from the polarizability, density and orientation (Lorentz–Lorenz / Vuks, or per-molecule Thole with "
                       "the tensor Clausius–Mossotti relation)")
    p.add_argument("--polar", required=True, help="Gaussian polar output (e.g. job 12 of batch1-gen --transport) or "
                   "fchk, or ORCA polarizability output")
    p.add_argument("--mw", type=float, default=None, help="molar mass / g mol⁻¹ (default from the geometry)")
    p.add_argument("--density", type=float, default=None, help="film density / g cm⁻³")
    p.add_argument("--density-json", default="", help="bulk.json (bulk-run) or film-density JSON")
    p.add_argument("--film", nargs="*", default=[], help="MD film (.gro, film-setup atom order): orientation of every "
                   "molecule; with --thole also several films, a film directory or a seeds directory")
    p.add_argument("--thole", action="store_true",
                   help="polarizability of every molecule in its own film conformation (atomic Thole model calibrated "
                        "on the --polar result) and tensor Clausius–Mossotti relation; surface layers left out")
    p.add_argument("--thole-fit", choices=["iso", "full"], default="full",
                   help="--thole calibration: iso (mean polarizability) or full (also the three principal values)")
    p.add_argument("--trim", type=float, default=1.0, help="--thole: film surface layers left out at the bottom and "
                   "top / nm")
    p.add_argument("--wavelength", type=float, default=620.0,
                   help="--thole: wavelength of the result / nm, with --td or --e0 (ellipsometry is often quoted at 620)")
    p.add_argument("--max-mol", type=int, default=0, help="--thole: at most this many molecules per frame (0: all)")
    p.add_argument("--resname", default="", help="--film: residue name of the molecule")
    p.add_argument("--fit-atoms", default="", help="atom numbers (1-based, e.g. 1-24) of the rigid core used to orient flexible molecules (default: heavy atoms)")
    p.add_argument("--max-rmsd", type=float, default=1.5, help="largest fit RMSD / Å accepted for --film (default 1.5)")
    p.add_argument("--S", type=float, default=None, help="order parameter of the long polarizability axis")
    p.add_argument("--theta", type=float, default=None, help="Θ = ⟨sin²β⟩ of the long polarizability axis")
    p.add_argument("--write-nk", default="", help="write an n k table (n_o) for outcouple --nk")
    p.add_argument("--write-nk-e", default="", help="write an n k table of n_e (out-of-plane)")
    p.add_argument("--e0", type=float, default=None,
                   help="oscillator energy / eV for n(λ): α(ω) = α(0)/(1 − (ħω/E0)²); about the first strong absorption")
    p.add_argument("--lam", default="380:800:20", help="wavelengths / nm for --e0, start:end:step or a list")
    p.add_argument("--td", default="", help="Gaussian TD output of the same molecule: n(λ) and absorption k(λ) for "
                                            "in-plane and out-of-plane light from the excited states (sum over states)")
    p.add_argument("--gamma", type=float, default=0.15, help="--td: width of each absorption band / eV")
    p.add_argument("--lineshape", choices=["gauss", "lorentz"], default="gauss",
                   help="--td: band shape; gauss (default): no absorption tail far below the band, as in amorphous films")
    p.add_argument("--td-shift", type=float, default=0.0,
                   help="--td: shift of all excited-state energies / eV, e.g. measured minus computed absorption peak")
    p.add_argument("--e-bg", type=float, default=None, help="--td: energy of the oscillator for the part of α not "
                                                             "covered by the states / eV (default 1.5 × highest state)")
    p.add_argument("--profile", type=float, default=0.0,
                   help="--film: depth profile of n_o, n_e in slices of this thickness / Å (surface layers)")
    p.add_argument("--out", default="", help="prefix of the output files")
    p.set_defaults(func=cmd_refractive)

    p = sub.add_parser("evap", help="Vacuum evaporation: cohesive energy and sublimation enthalpy from MD, sublimation "
                       "temperature vs vapour pressure, homolysis temperature of the weakest bond")
    p.add_argument("--bulk-xvg", default="", help="gmx energy output of the bulk production run (Potential)")
    p.add_argument("--e-bulk", type=float, default=None, help="mean potential energy of the bulk box / kJ mol⁻¹")
    p.add_argument("--gas-xvg", default="", help="gmx energy output of one isolated molecule (same force field, T)")
    p.add_argument("--e-gas", type=float, default=None, help="mean potential energy of one isolated molecule / kJ mol⁻¹")
    p.add_argument("--n-mol", type=int, default=None, help="molecules in the bulk box")
    p.add_argument("--mw", type=float, required=True, help="molar mass / g mol⁻¹")
    p.add_argument("--density", type=float, default=None, help="bulk density / g cm⁻³")
    p.add_argument("--temp", type=float, default=None, help="MD temperature / K")
    p.add_argument("--bulk-json", default="", help="bulk.json of bulk-run (density, T, molecule count)")
    p.add_argument("--dS-sub", type=float, default=None, help="sublimation entropy at 1 bar / J mol⁻¹ K⁻¹")
    p.add_argument("--ref-T", type=float, default=None, help="measured sublimation temperature / K at --ref-p")
    p.add_argument("--ref-p", type=float, default=1.0, help="pressure of the reference point / Pa")
    p.add_argument("--p-vap", default="0.01,0.1,1", help="source vapour pressures / Pa for the sublimation temperature")
    p.add_argument("--bde", type=float, default=None, help="weakest BDE(S0) / eV")
    p.add_argument("--bde-json", default="", help="bde-read JSON (weakest bond)")
    p.add_argument("--A", type=float, default=1e15, help="pre-exponential factor of homolysis / s⁻¹")
    p.add_argument("--k-crit", type=float, default=1e-5, help="homolysis rate counted as decomposition / s⁻¹")
    p.add_argument("--out", default="", help="prefix of the output files")
    p.set_defaults(func=cmd_evap)

    p = sub.add_parser("device-diagram", help="OLED energy-level diagram; injection steps, traps on the emitter and "
                       "triplet confinement")
    p.add_argument("--stack", required=True, help="layers separated by |, e.g. 'ITO | HAT-CN | TAPC | "
                   "EML(mCP:emitter) | TPBi | LiF/Al'")
    p.add_argument("--levels", default="", help="your level table (JSON or CSV, columns name/homo/lumo/t1/s1/wf/role/cgl)")
    p.add_argument("--emitter-name", default="emitter", help="label of the emitter in the diagram")
    p.add_argument("--emitter-ip", type=float, default=None, help="emitter HOMO level (solid-state IP) / eV")
    p.add_argument("--emitter-ea", type=float, default=None, help="emitter LUMO level (solid-state EA) / eV")
    p.add_argument("--emitter-s1", type=float, default=None, help="emitter S1 energy / eV")
    p.add_argument("--emitter-t1", type=float, default=None, help="emitter T1 energy / eV (triplet confinement)")
    p.add_argument("--host-name", default="host", help="label of the host in the diagram")
    p.add_argument("--host-ip", type=float, default=None, help="host HOMO level (solid-state IP) / eV")
    p.add_argument("--host-ea", type=float, default=None, help="host LUMO level (solid-state EA) / eV")
    p.add_argument("--host-t1", type=float, default=None, help="host T1 energy / eV")
    p.add_argument("--barrier-warn", type=float, default=0.3, help="report steps larger than this / eV")
    p.add_argument("--trap-warn", type=float, default=0.3, help="report traps deeper than this / eV")
    p.add_argument("--t1-margin", type=float, default=0.1, help="report neighbours with T1 less than this above the "
                   "emitter / eV")
    p.add_argument("--out", default="", help="prefix of the output files")
    p.set_defaults(func=cmd_device)

    p = sub.add_parser("phosphor", help="Phosphorescence from the three T1 sublevels: zero-field splitting, radiative "
                       "rates, τ(T) and PLQY(T); fit to measured lifetimes")
    p.add_argument("--orca-soc", default="", help="ORCA SOC-TDDFT output (lowest three SOC states)")
    p.add_argument("--levels-cm", default="", help="instead: three sublevel energies / cm⁻¹")
    p.add_argument("--f", default="", help="with --levels-cm: oscillator strengths of the sublevels")
    p.add_argument("--kr", default="", help="with --levels-cm: radiative rates / s⁻¹")
    p.add_argument("--knr", default="", help="non-radiative rates of the sublevels / s⁻¹")
    p.add_argument("--n", type=float, default=1.0, help="refractive index of the medium (k_r ∝ n²; 1: gas phase)")
    p.add_argument("--temps", default="4,10,20,50,77,150,200,250,300", help="temperatures / K")
    p.add_argument("--exp-tau", default="", help="measured lifetimes 'T:τ_μs,…' to fit ZFS and sublevel rates")
    p.add_argument("--out", default="", help="prefix of the output files")
    p.set_defaults(func=cmd_phosphor)

    p = sub.add_parser("theta-calib", help="Calibrate computed horizontal dipole ratios Θ (vapour-deposition MD, which "
                       "is biased towards face-on) on emitters of the same series with measured Θ: S = 1 − 3Θ/2, "
                       "S_exp = k·S_calc, leave-one-out errors, calibrated Θ for outcouple --theta-json")
    p.add_argument("--ref", nargs="*", default=[], help="reference emitters 'computed=measured': theta JSON or number "
                   "on the left, measured Θ on the right (fraction or percent), e.g. A_theta.json=0.92 B_theta.json=94")
    p.add_argument("--predict", nargs="*", default=[], help="emitters to predict: theta JSON (theta --out) or numbers")
    p.add_argument("--table", default="", help="instead or in addition: CSV with columns name, theta_calc (number or "
                   "theta JSON), theta_exp (empty for emitters to predict)")
    p.add_argument("--model", choices=["scale", "linear", "auto"], default="scale",
                   help="scale: S_exp = k·S_calc (keeps isotropy; works from one reference); linear: S_exp = a + b·S_calc "
                   "(≥ 4 references); auto: linear when ≥ 4 references span the computed S, else scale")
    p.add_argument("--out", default="", help="JSON with the fit, the leave-one-out errors and all calibrated values")
    p.add_argument("--write-dir", default="", help="folder for one <name>_theta_cal.json per emitter (outcouple "
                   "--theta-json, color --theta-json)")
    p.set_defaults(func=cmd_theta_calib)
