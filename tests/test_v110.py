# -*- coding: utf-8 -*-
"""v1.67.0: FRET / hyperfluorescence, ECD / CPL, resonance Raman, two-photon absorption.

Checks against independent results: Förster's continuum solution for randomly placed acceptors, the Kramers–
Heisenberg–Dirac sum over vibronic states for the time-dependent Raman amplitudes and absorption, the analytic
two-state model of TPA and its rotational invariance, sum rules of ε and Δε, constant g(E) for proportional moments,
and the command line in both interface languages."""
import json
import math
import os
import subprocess
import sys
import tempfile

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
sys.path.insert(0, ROOT)
sys.path.insert(0, HERE)
os.environ["PYTHONIOENCODING"] = "utf-8"  # _WINENV
os.environ.setdefault("MOBILIS_LANG", "en")

from mobility_tool import chiroptic as CH  # noqa: E402
from mobility_tool import fret as F  # noqa: E402
from mobility_tool import raman as RA  # noqa: E402
from mobility_tool import tpa as TP  # noqa: E402
from mobility_tool.tvcf import Pair  # noqa: E402

CM = 1 / 8065.543937


def gauss(x, c, s):
    return np.exp(-0.5 * ((x - c) / s) ** 2)


# ------------------------------------------------------------------------------------------------ FRET
def check_overlap():
    lam = np.linspace(380, 700, 2000)
    em = gauss(lam, 480, 20)                       # donor emission per nm
    eps = 5e4 * gauss(lam, 470, 15)                # ε per wavelength
    Fd = em / np.trapezoid(em, lam)
    J_ref = np.trapezoid(Fd * eps * lam ** 4, lam)
    # the same spectra as given to the program: emission per nm (density), ε in nm
    Ed, Id = F.to_energy(lam, em, per="density")
    Ea, ea = F.to_energy(lam, eps, per="unit")
    J, _ = F.overlap(Ed, Id, Ea, ea)
    # emission given per energy (eV axis): same J
    E = HC_E = 1239.841984 / lam
    J2, _ = F.overlap(*F.to_energy(E, em * lam ** 2 / 1239.841984, per="density"), Ea, ea)
    print(f"  J {J:.5e} / reference {J_ref:.5e} / eV input {J2:.5e}")
    assert abs(J / J_ref - 1) < 2e-3 and abs(J2 / J_ref - 1) < 2e-3
    r0 = F.r0_nm(J_ref, 2 / 3, 1.0, 1.8)
    assert abs(r0 - 0.02108 * (2 / 3 / 1.8 ** 4 * J_ref) ** (1 / 6)) < 1e-12
    # ε from a band shape and f: ∫ε dν̃ = f / 4.319e-9
    Eg = np.linspace(2.0, 4.0, 3000)
    e = F.eps_from_shape(Eg, gauss(Eg, 3.0, 0.1), 0.35)
    assert abs(np.trapezoid(e, Eg * F.EV_CM) * 4.319e-9 / 0.35 - 1) < 1e-6
    e2 = F.eps_from_states([(3.0, 0.35)], Eg, 0.25)
    assert abs(np.trapezoid(e2, Eg * F.EV_CM) * 4.319e-9 / 0.35 - 1) < 1e-4
    del HC_E


def check_forster_continuum():
    """Donor with one decay channel among random acceptors (dynamic κ² = 2/3): η = √π x e^{x²} erfc(x),
    x = (2/3) π^{3/2} n_A R0³."""
    from scipy.special import erfc
    a, R0 = 5.0, 40.0
    A6 = R0 ** 6 / (2 / 3)
    for x_A, tol in ((0.0002, 0.02), (0.002, 0.01)):
        s = F.sample_transfer(x_A, a, A6, 1e7, 3 * R0, nconf=4000, kappa2=2 / 3, seed=7)
        o = F.kinetics({"k_r": 1e7}, {"k_r": 1e8}, s["k_F"], s["k_DexT"], s["k_DexS"], [1, 0, 0, 0])
        b = 4 / 3 * math.pi ** 1.5 * (x_A / a ** 3) * R0 ** 3
        ref = 1 - math.sqrt(math.pi) * b / 2 * math.exp(b * b / 4) * erfc(b / 2)    # donor yield ratio Φ/Φ0
        print(f"  x_A {x_A}: η_FRET {o['eta_FRET']:.4f}, Förster continuum {1 - ref:.4f}")
        assert abs(o["eta_FRET"] - (1 - ref)) < tol
    # static orientations: ⟨κ²⟩ = 2/3; Θ sampling gives ⟨sin²θ⟩ = Θ
    s = F.sample_transfer(0.01, 9.0, A6, 1e7, 60.0, nconf=600, kappa2="static", seed=3)
    assert abs(s["kappa2_mean"] - 2 / 3) < 0.03, s["kappa2_mean"]
    rng = np.random.default_rng(2)
    for th in (0.3, 0.8, 0.95):
        v = F._orient(rng, 200000, th)
        assert abs(np.mean(1 - v[:, 2] ** 2) - th) < 3e-3


def check_hyperfluor_kinetics():
    from mobility_tool.tvcf import tadf_kinetics
    sens = {"k_r": 2e6, "k_nr": 1e5, "k_isc": 5e7, "k_risc": 3e5, "k_nrT": 2e3}
    emit = {"k_r": 1.5e8, "k_nr": 5e6, "k_isc": 2e7, "k_risc": 5e4, "k_nrT": 1e3}
    ref = F.kinetics(sens, emit, np.zeros(1), np.zeros(1), np.zeros(1), [1, 0, 0, 0])
    tk = tadf_kinetics(sens["k_r"], sens["k_nr"], sens["k_isc"], sens["k_risc"], 0.0, sens["k_nrT"])
    phi = tk["PLQY_total"]
    print(f"  sensitizer alone PLQY {ref['PLQY']:.5f} (tadf_kinetics {phi:.5f})")
    assert abs(ref["PLQY"] - phi) < 1e-6
    s = F.sample_transfer(0.01, 9.5, 8.79e-5 / 1.8 ** 4 * 3e15, sens["k_r"], 80.0, 500, "static", None, None,
                          1e9, 1.0, False, 4)
    for p0 in ([1, 0, 0, 0], [0.25, 0.75, 0, 0]):
        o = F.kinetics(sens, emit, s["k_F"], s["k_DexT"], s["k_DexS"], p0)
        tot = o["Phi_D"] + o["Phi_A"] + o["loss_nr_D"] + o["loss_nr_A"]
        tr = o["transient"]
        print(f"  p0 {p0}: PLQY {o['PLQY']:.4f}, Φ_A {o['Phi_A']:.4f}, η_FRET {o['eta_FRET']:.3f}, "
              f"η_DexT {o['eta_DexT']:.3f}, sum of channels {tot:.6f}, Φ_p + Φ_d {tr['Phi_p'] + tr['Phi_d']:.4f}")
        assert abs(tot - 1) < 1e-6
        assert abs(tr["Phi_p"] + tr["Phi_d"] - o["PLQY"]) < 1e-3 * o["PLQY"]


# ------------------------------------------------------------------------------------------------ chiral
def fake_td_log(path, states, factor=-235.7217, magnetic_scale=1.0):
    """Gaussian-like TD output: excitations, electric / magnetic transition dipoles, R(velocity) and R(length)."""
    L = [" Ground to excited state transition electric dipole moments (Au):",
         "       state          X           Y           Z        Dip. S.      Osc."]
    for n, s in enumerate(states, 1):
        mu = s["mu"]
        L.append(f"         {n}   {mu[0]:10.4f}  {mu[1]:10.4f}  {mu[2]:10.4f}  {mu @ mu:10.4f}  {s['f']:8.4f}")
    L += [" Ground to excited state transition velocity dipole moments (Au):",
          "       state          X           Y           Z        Dip. S.      Osc.",
          "         1        0.0000      0.0000      0.0000      0.0000      0.0000",
          " Ground to excited state transition magnetic dipole moments (Au):",
          "       state          X           Y           Z"]
    for n, s in enumerate(states, 1):
        m = s["m"] * magnetic_scale
        L.append(f"         {n}   {m[0]:10.4f}  {m[1]:10.4f}  {m[2]:10.4f}")
    L += [" <0|del|b> * <b|rxdel|0> (Au), Rotatory Strengths (R) in",
          " cgs (10**-40 erg-esu-cm/Gauss)",
          "       state          XX          YY          ZZ    R(velocity)    E-M Angle"]
    for n, s in enumerate(states, 1):
        L.append(f"         {n}   0.0000   0.0000   0.0000  {0.9 * factor * (s['mu'] @ s['m']):10.4f}   90.00")
    L += [" <0|r|b> * <b|rxdel|0>  (Au), Rotatory Strengths (R) in",
          " cgs (10**-40 erg-esu-cm/Gauss)",
          "       state          XX          YY          ZZ     R(length)"]
    for n, s in enumerate(states, 1):
        p = s["mu"] * s["m"]
        L.append(f"         {n}  {p[0]:9.4f}  {p[1]:9.4f}  {p[2]:9.4f}  {factor * (s['mu'] @ s['m']):10.4f}")
    L += ["", " Excitation energies and oscillator strengths:", ""]
    for n, s in enumerate(states, 1):
        L.append(f" Excited State   {n}:      Singlet-A      {s['E']:.4f} eV  {1239.841984 / s['E']:.2f} nm  "
                 f"f={s['f']:.4f}  <S**2>=0.000")
        L.append("     100 -> 101        0.70000")
        L.append("")
    L.append(" Normal termination of Gaussian 16")
    open(path, "w", encoding="utf-8").write("\n".join(L) + "\n")


def td_states():
    rng = np.random.default_rng(11)
    out = []
    for E in (2.9, 3.4, 3.9, 4.3):
        mu = rng.normal(size=3) * 0.8
        m = rng.normal(size=3) * 0.6
        f = 2 / 3 * E / 27.211386245988 * float(mu @ mu)
        out.append({"E": E, "mu": np.round(mu, 4), "m": np.round(m, 4), "f": round(f, 4)})
    return out


def check_chiral():
    with tempfile.TemporaryDirectory() as d:
        sts = td_states()
        fake_td_log(f"{d}/td.log", sts)
        st, cal = CH.read_td_chiral(f"{d}/td.log")
        print(f"  TD reader: {len(st)} states, factor {cal['factor']:.4f}, spread {cal['factor_spread']:.1e}")
        assert len(st) == 4 and abs(cal["factor"] + 235.7217) < 0.5
        E = np.linspace(1.5, 5.8, 6000)
        eps, deps = CH.electronic(st, E, 0.25)
        nu = E * F.EV_CM
        Rsum = 22.96 * np.trapezoid(deps / nu, nu)
        print(f"  ∫Δε/ν̃: R {Rsum:.4f} vs Σ R {sum(s['R_len'] for s in st):.4f}; ∫ε dν̃ / Σ f "
              f"{np.trapezoid(eps, nu) * 4.319e-9 / sum(s['f'] for s in st):.5f}")
        assert abs(Rsum - sum(s["R_len"] for s in st)) < 1e-3 * sum(abs(s["R_len"]) for s in st)
    # vibronic: proportional moments → constant g; FC limit g = 4R/D
    p = Pair.displaced([300, 800, 1400, 1600], [0.3, 0.2, 0.5, 0.4], "S1", "S0")
    mu0 = np.array([1.2, 0.3, -0.4])
    c = 2e-3
    G = np.random.default_rng(1).normal(size=(4, 3)) * 0.05
    r = CH.vibronic(p, 300, 2.8, mu0, c * mu0, -235.7217, G, c * G)
    gexp = 4 * -235.7217 * c / CH.D_AU_CGS
    dev = np.nanmax(np.abs(r["g"][np.isfinite(r["g"])] / gexp - 1))
    print(f"  CPL with HT, m ∥ μ: g_band {r['g_band']:.6e} (expected {gexp:.6e}), max deviation over the band {dev:.1e}")
    assert dev < 1e-8 and abs(r["g_band"] / gexp - 1) < 1e-8
    r2 = CH.vibronic(p, 300, 2.8, mu0, np.array([0.002, -0.001, 0.003]), -235.7217, G, np.zeros((4, 3)))
    pk = CH.peak_g(r2)
    assert pk["g_max"] - pk["g_min"] > 1e-6                  # HT of μ alone: g varies over the band
    # FC absorption: ∫ε dν̃ = 4.319e-9⁻¹ (2/3)∫(E/E_h)σ dE  ≈ f evaluated at the band centre
    ra = CH.vibronic(p.swapped(), 300, -2.8, mu0, c * mu0, -235.7217, kind="absorption")
    ec = np.trapezoid(ra["E_eV"] * ra["I"], ra["E_eV"]) / np.trapezoid(ra["I"], ra["E_eV"])
    f_c = 2 / 3 * ec / 27.211386245988 * float(mu0 @ mu0)
    ratio = np.trapezoid(ra["I"], ra["E_eV"] * F.EV_CM) * 4.319e-9 / f_c
    print(f"  vibronic ECD: ∫ε dν̃ / f(band centre) = {ratio:.4f}, g_band {ra['g_band']:.4e}")
    assert abs(ratio - 1) < 0.02 and abs(ra["g_band"] / gexp - 1) < 1e-8


def check_ht_magnetic():
    from mobility_tool import htderiv as H
    with tempfile.TemporaryDirectory() as d:
        mu0, m0 = np.array([0.5, 0.2, -0.1]), np.array([0.3, -0.2, 0.4])
        gmu, gm = np.array([0.02, -0.01, 0.03]), np.array([0.05, 0.01, -0.02])
        jobs = []
        h = 0.1
        for k, sign in ((1, 1.0), (2, -1.0)):           # mode 2: the displaced jobs come out with the opposite phase
            for nm, s in (("p", 1), ("m", -1)):
                st = {"E": 3.0, "mu": sign * (mu0 + s * h * gmu * k), "m": sign * (m0 + s * h * gm * k), "f": 0.1}
                fake_td_log(f"{d}/x_{k}{nm}.log", [st])
            jobs.append({"mode": k, "freq_cm": 500.0 * k, "dQ_amu": h, "plus": f"x_{k}p", "minus": f"x_{k}m"})
        fake_td_log(f"{d}/x_ref.log", [{"E": 3.0, "mu": mu0, "m": m0, "f": 0.1}])
        json.dump({"kind": "dipole", "n_modes": 2, "reference": "x_ref", "jobs": jobs, "fchk": "none"},
                  open(f"{d}/manifest.json", "w"))
        res = H.read_jobs(d)
        mv = res["magnetic_values"]
        print(f"  ht-read magnetic: dm/dQ mode 1 {np.round(mv[0], 4)}, mode 2 {np.round(mv[1], 4)}")
        assert np.allclose(mv[0], gm, atol=2e-3) and np.allclose(mv[1], 2 * gm, atol=2e-3)
        H.write_magnetic_table(res, f"{d}/ht_magnetic.csv")
        assert open(f"{d}/ht_magnetic.csv").read().count("\n") == 3


# ------------------------------------------------------------------------------------------------ Raman
def check_raman():
    from mobility_tool.aggregate import fc_overlap
    w = np.array([600.0, 1400.0]) * CM
    S = np.array([0.4, 0.8])
    e00, gam = 2.5, 400.0
    m = RA.Model(w, S, e00, gam)
    EL = np.array([2.3, 2.5, 2.62, 2.75, 3.0])
    a1, a2 = m.amplitudes(EL)
    vm = 25
    O = [fc_overlap(s, vm) for s in S]
    G = gam * CM

    def sos(k, nu, El):
        v0, v1 = np.meshgrid(np.arange(vm + 1), np.arange(vm + 1), indexing="ij")
        amp = np.ones(v0.shape)
        for j, vj in enumerate((v0, v1)):
            amp = amp * O[j][nu if j == k else 0, vj] * O[j][0, vj]
        ev = e00 + v0 * w[0] + v1 * w[1]
        return abs((amp / (ev - El - 1j * G)).sum()) ** 2

    worst = 0.0
    for i, El in enumerate(EL):
        for k in range(2):
            worst = max(worst, abs(a1[i, k] / sos(k, 1, El) - 1), abs(a2[i, k] / sos(k, 2, El) - 1))
    E = np.linspace(2.3, 3.2, 7)
    A = m.absorption(E)
    v0, v1 = np.meshgrid(np.arange(vm + 1), np.arange(vm + 1), indexing="ij")
    fc = O[0][0, v0] ** 2 * O[1][0, v1] ** 2
    ev = e00 + v0 * w[0] + v1 * w[1]
    ref = np.array([El * (fc * G / ((ev - El) ** 2 + G ** 2)).sum() for El in E])
    wa = float(np.abs(A / ref - 1).max())
    print(f"  Raman amplitudes vs sum over states: max rel. deviation {worst:.1e}; absorption {wa:.1e}")
    assert worst < 2e-3 and wa < 1e-3
    # far below resonance the relative intensities approach the short-time limit ω²Δ² only roughly; check ordering
    I1, _ = m.intensities([2.0], overtones=True)
    assert np.argmax(I1[0]) == np.argmax(m.short_time())


# ------------------------------------------------------------------------------------------------ TPA
def check_tpa():
    wf = 3.0 / TP.EH_EV
    mu0f = np.array([0.0, 0.0, 2.0])
    dmu = np.array([0.0, 0.0, 3.0])
    mu = {(0, 1): mu0f, (1, 0): mu0f, (0, 0): np.array([0.1, 0.2, 0.3]), (1, 1): np.array([0.1, 0.2, 3.3])}
    S, miss = TP.tensors(mu, {1: 3.0})
    d = TP.delta(S[1])
    d2 = TP.two_state(mu0f, dmu, wf)
    print(f"  two-state: δ {d:.6g} = 16/5 μ²Δμ²/ω² {16 / 5 * 4 * 9 / wf ** 2:.6g} = δ_2SM {d2:.6g}")
    assert abs(d / d2 - 1) < 1e-12 and abs(d2 / (16 / 5 * 4 * 9 / wf ** 2) - 1) < 1e-12 and not miss
    # angle dependence of the two-state model (θ = 90°: factor 1/3) and invariance under rotation
    mu[(1, 1)] = mu[(0, 0)] + np.array([3.0, 0.0, 0.0])
    S, _ = TP.tensors(mu, {1: 3.0})
    assert abs(TP.delta(S[1]) / (16 / 15 * 4 * 9 / wf ** 2) - 1) < 1e-12
    rng = np.random.default_rng(3)
    en = {1: 2.8, 2: 3.3, 3: 3.9, 4: 4.4}
    mu = {}
    for i in range(5):
        for j in range(i, 5):
            v = rng.normal(size=3)
            mu[(i, j)] = mu[(j, i)] = v
    from scipy.spatial.transform import Rotation
    Rm = Rotation.from_euler("xyz", [30, 50, -20], degrees=True).as_matrix()
    mur = {k: Rm @ v for k, v in mu.items()}
    for f in (1, 3):
        a = TP.delta(TP.tensors(mu, en, finals=[f])[0][f])
        b = TP.delta(TP.tensors(mur, en, finals=[f])[0][f])
        assert abs(a / b - 1) < 1e-10
    # σ: N π³ α a0⁵ ω² δ g / c at the peak, g = 1/(πΓ)
    w = 1.5 / TP.EH_EV
    g = 1 / (math.pi * 0.1 / TP.EH_EV)
    ref = 4 * math.pi ** 3 * TP.ALPHA * TP.A0_CM ** 5 * w ** 2 * 1000.0 * g / TP.C_CM / 1e-50
    assert abs(TP.sigma_gm(1000.0, 3.0, 0.1) / ref - 1) < 1e-12
    print(f"  δ = 1000 a.u. at 3.0 eV, Γ 0.1 eV → {ref:.3f} GM")


# ------------------------------------------------------------------------------------------------ command line
def run(args, lang, cwd):
    env = dict(os.environ, MOBILIS_LANG=lang, PYTHONIOENCODING="utf-8")
    r = subprocess.run([sys.executable, "-m", "mobility_tool"] + args, cwd=ROOT, capture_output=True, text=True,
                       encoding="utf-8", errors="replace", env=env, timeout=900)
    if r.returncode != 0:
        print(r.stdout[-2000:], r.stderr[-3000:])
    assert r.returncode == 0, args[0]
    return r.stdout


def check_cli():
    from test_v52 import make_fchks
    import re
    han = re.compile(r"[一-鿿]")
    with tempfile.TemporaryDirectory() as d:
        make_fchks(d)
        lam = np.linspace(380, 650, 400)
        np.savetxt(f"{d}/don.csv", np.c_[lam, gauss(lam, 470, 25)], delimiter=",", header="nm,fluorescence",
                   comments="")
        np.savetxt(f"{d}/acc.csv", np.c_[lam, gauss(lam, 455, 12)], delimiter=",", header="nm,abs", comments="")
        sts = td_states()
        fake_td_log(f"{d}/td.log", sts)
        fake_td_log(f"{d}/s1td.log", sts[:1])
        with open(f"{d}/dip.txt", "w") as fh:
            rng = np.random.default_rng(5)
            fh.write("# i j x y z dE\n")
            for i in range(4):
                for j in range(i, 4):
                    v = rng.normal(size=3)
                    e = f" {[0, 2.9, 3.4, 3.9][j]:.4f}" if i == 0 and j > 0 else ""
                    fh.write(f"{i} {j} {v[0]:.5f} {v[1]:.5f} {v[2]:.5f}{e}\n")
        cmds = [
            ["fret", "--donor-em", f"{d}/don.csv:fluorescence", "--acceptor-abs", f"{d}/acc.csv", "--acceptor-f", "0.4",
             "--plqy", "0.8", "--k-r-donor", "2e6", "--out", f"{d}/fr"],
            ["hyperfluor", "--donor-em", f"{d}/don.csv", "--acceptor-abs", f"{d}/acc.csv", "--acceptor-f", "0.4",
             "--sens", "k_r=2e6,k_isc=5e7,k_risc=3e5,k_nrT=2e3", "--emit", "k_r=1.5e8,k_isc=2e7,k_risc=5e4",
             "--wt-emit", "1,3", "--nconf", "300", "--dexter-k0", "1e9", "--excitation", "electrical",
             "--out", f"{d}/hf"],
            ["chiral", "--td", f"{d}/td.log", "--cpl-td", f"{d}/s1td.log", "--s0", f"{d}/s0.fchk", "--s1",
             f"{d}/s1.fchk", "--out", f"{d}/ch"],
            ["rraman", "--s0", f"{d}/s0.fchk", "--s1", f"{d}/s1.fchk", "--exc", "400,430", "--out", f"{d}/rr"],
            ["tpa", "--dipoles", f"{d}/dip.txt", "--out", f"{d}/tp"],
        ]
        for c in cmds:
            for lang in ("en", "zh"):
                out = run(c, lang, d)
                if lang == "en":
                    bad = [ln for ln in out.splitlines() if han.search(ln.replace(d, ""))]
                    assert not bad, (c[0], bad[:3])
            print(f"  {c[0]}: " + out.strip().splitlines()[-1][:110])
        for f in ("fr.json", "fr_overlap.png", "hf.csv", "hf.png", "ch_summary.json", "ch_cpl.csv", "ch_ecd_vibronic.csv",
                  "rr_lines.csv", "rr_profiles.csv", "rr.png", "tp.csv", "tp.png"):
            assert os.path.exists(f"{d}/{f}"), f
        js = json.load(open(f"{d}/ch_summary.json"))
        assert "cpl" in js and "ecd_vibronic" in js and abs(js["cpl"]["g_band"] / js["cpl"]["g_vertical"] - 1) < 1e-6
        for c in ("fret", "hyperfluor", "chiral", "rraman", "tpa"):
            for lang in ("en", "zh"):
                out = run([c, "-h"], lang, d)
                assert out.strip()


def check_i18n():
    """The message / help check of test_v50 (without its end-to-end runs) covers the new modules."""
    import test_v50
    from mobility_tool import i18n
    zh, en = test_v50.strings()
    new = {"fret.py", "chiroptic.py", "raman.py", "tpa.py", "cli_photo.py", "htderiv.py", "gui_domains.py"}
    zh = [x for x in zh if x[0] in new]
    en = [x for x in en if x[0] in new]
    i18n.CLI_LANG = "en"
    bad_zh = sorted({s for _, s in zh if test_v50.HAN.search(i18n.tr_cli(s))})
    i18n.CLI_LANG = "zh"
    bad_en = sorted({s for _, s in en if test_v50.SENT.search(test_v50.TECH.sub(" ", i18n.tr_cli(s)))})
    i18n.CLI_LANG = "en"
    for s in bad_zh[:30]:
        print("zh untranslated:", repr(s))
    for s in bad_en[:60]:
        print("en untranslated:", repr(s))
    assert not bad_zh and not bad_en, (len(bad_zh), len(bad_en))
    print(f"  {len(zh)} Chinese and {len(en)} English strings of the new modules translated")


if __name__ == "__main__":
    check_overlap()
    check_forster_continuum()
    check_hyperfluor_kinetics()
    check_chiral()
    check_ht_magnetic()
    check_raman()
    check_tpa()
    check_i18n()
    check_cli()
    print("test_v110 ok")
