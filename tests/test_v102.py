"""v1.63.0: local intramolecular modes in TLT (polaron narrowing of the fast modes, σ_E of the slow modes) and
extrinsic traps / contact resistance as analysis options of film-kmc (explicit trap sites, dilute traps in
equilibrium, trap charge in the SCLC device, series resistance)."""
import json
import os
import subprocess
import sys
import tempfile

import numpy as np

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, ROOT)
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from test_v74 import cli, write_xyz  # noqa: E402
from test_v86 import cubic, ordered_film  # noqa: E402
from test_v67 import CIF  # noqa: E402

from mobility_tool import filmkmc as K  # noqa: E402
from mobility_tool import filmsclc as S  # noqa: E402
from mobility_tool import localmodes as LM  # noqa: E402
from mobility_tool.bench import acene  # noqa: E402
from mobility_tool.kmc import graph_from_paths  # noqa: E402
from mobility_tool.mobility import KB_EV  # noqa: E402
from mobility_tool.transport import tlt_mobility  # noqa: E402
from mobility_tool.tunneling import CM_TO_EV  # noqa: E402

T = 300.0
KT = KB_EV * T


def test_local_modes():
    assert abs(LM.default_split_cm(T) - KT / CM_TO_EV) < 1e-9 and 200 < LM.default_split_cm(T) < 215
    # one fast mode in both files: g² = S (two halves), f = exp(−S coth(ħω/2kT))
    hw = 1500 * CM_TO_EV
    lc = LM.local_coupling([(1500.0, 0.3), (1500.0, 0.3)], T)
    assert abs(lc["factor"] - np.exp(-0.3 / np.tanh(hw / (2 * KT)))) < 1e-12 and lc["sigma_E_eV"] == 0.0
    assert abs(lc["lambda_fast_eV"] - 0.6 * hw) < 1e-12 and lc["n_fast"] == 2 and lc["n_slow"] == 0
    # slow mode, classical limit σ_E² = λ_slow kT
    lc = LM.local_coupling([(10.0, 2.0), (10.0, 2.0)], T)
    lam = 4.0 * 10 * CM_TO_EV
    assert lc["factor"] == 1.0 and abs(lc["sigma_E_eV"] ** 2 / (lam * KT) - 1) < 1e-3
    # quantum slow mode below the split: σ_E² = Σ E_pol ħω coth (larger than the classical value at low T)
    lq = LM.local_coupling([(150.0, 0.2)], 50.0, split_cm=200.0)
    h1 = 150 * CM_TO_EV
    assert abs(lq["sigma_E_eV"] ** 2 - 0.1 * h1 * h1 / np.tanh(h1 / (2 * KB_EV * 50))) < 1e-15
    assert LM.resolve(None, "hole", T) == (1.0, 0.0, None)
    f, s, d = LM.resolve({"hole": [(1500.0, 0.3)], "electron": None}, "hole", T)
    assert f < 1 and s == 0.0 and d["n_fast"] == 1 and LM.resolve({"hole": [(1500.0, 0.3)]}, "electron", T)[0] == 1.0


def test_tlt_scaling():
    a, ht = 5.0, 0.005
    g1 = graph_from_paths([dict(vector=[a, 0, 0], V=0.05, count=2), dict(vector=[0, 6.0, 0], V=0.02, count=2)], "V")
    g2 = graph_from_paths([dict(vector=[a, 0, 0], V=0.025, count=2), dict(vector=[0, 6.0, 0], V=0.01, count=2)], "V")
    kw = dict(hbar_tau=ht, sizes=(20, 20, 1), keep_axes=(0, 1), n_real=4, seed=5)
    r1 = tlt_mobility(g1, T, "hole", 0.3, jscale=0.5, **kw)
    r2 = tlt_mobility(g2, T, "hole", 0.3, **kw)
    assert np.allclose(r1["mu_tensor_cm2_Vs"], r2["mu_tensor_cm2_Vs"], rtol=1e-10), (r1["mu_principal"],
                                                                                     r2["mu_principal"])
    r0 = tlt_mobility(g1, T, "hole", 0.3, **kw)
    assert r1["mu_principal"][0] < r0["mu_principal"][0]
    rE = tlt_mobility(g1, T, "hole", 0.3, sigma_E=0.05, **kw)
    assert rE["mu_principal"][0] < r0["mu_principal"][0] and rE["L_A"] < r0["L_A"]


def test_tlt_cli():
    with tempfile.TemporaryDirectory() as d:
        f1, f2 = os.path.join(d, "n.csv"), os.path.join(d, "c.csv")
        for f in (f1, f2):
            with open(f, "w") as fh:
                fh.write("freq_cm-1,S\n60,0.5\n1400,0.12\n1600,0.10\n")
        env = dict(os.environ, PYTHONIOENCODING="utf-8", MOBILIS_LANG="en")
        out = subprocess.run([sys.executable, "-m", "mobility_tool", "tlt", CIF, "--realizations", "3", "--size", "10",
                              "--local-modes", f1, f2], cwd=ROOT, env=env, capture_output=True, text=True)
        assert out.returncode == 0, out.stderr
        lc = LM.from_files([f1, f2], T)
        assert f"f = {lc['factor']:.3f}" in out.stdout and f"σ_E = {1000 * lc['sigma_E_eV']:.1f} meV" in out.stdout
        ratio = float(out.stdout.split("cm²/Vs, L ≈")[-1].split("(")[1].split("×")[0])
        assert 0 < ratio < 1, out.stdout


def test_traps():
    net = cubic(sig=0.0)
    n = len(net["eps"])
    t = K.add_trap_sites(net, 0.05, 0.3, 0.0, seed=2)
    k = int(round(0.05 * n))
    assert len(t["trap_sites"]) == k and np.allclose(t["eps"][t["trap_sites"]], -0.3)
    assert np.count_nonzero(t["eps"]) == k and not np.any(net["eps"])            # original untouched
    try:
        K.add_trap_sites(net, 1e-6, 0.3)
        raise AssertionError("fraction below one site accepted")
    except ValueError:
        pass
    # dilute traps on an ordered host: μ_eff/μ = 1 / (1 + c_t e^{depth/kT})
    for c, dep in ((1e-5, 0.3), (1e-3, 0.1)):
        th, ratio = K.trap_factor(np.zeros(100), T, c, dep)
        assert abs(th - 1 / (1 + c * np.exp(dep / KT))) < 1e-12 and abs(ratio - c * np.exp(dep / KT)) < 1e-9
    th_w = K.trap_factor(np.zeros(100), T, 1e-5, 0.3, 0.05)[0]
    assert th_w < K.trap_factor(np.zeros(100), T, 1e-5, 0.3)[0]                     # a width deepens the traps
    # one explicit trap among 216 sites vs the dilute-trap factor (multiple trapping): same order of magnitude
    one = K.add_trap_sites(net, 1 / n, 0.15, 0.0, seed=1)
    mu0 = K.solve(net, 0.2, 0.05, T)[0]["mu_inplane"]
    mu1 = K.solve(one, 0.2, 0.05, T)[0]["mu_inplane"]
    thx = K.trap_factor(net["eps"], T, 1 / n, 0.15)[0]
    assert abs((mu1 / mu0) / thx - 1) < 0.05, (mu1 / mu0, thx)              # 0.393 vs 0.395 at 0.15 eV
    # SCLC with dilute traps: trapped charge lowers the current at low voltage; no traps = unchanged
    N = 1e21
    fr, fs = [1e-8, 1e-6, 1e-4, 1e-2], [1e4, 1e6]
    tab = np.full((4, 2), 1e-4)
    eps = cubic(sig=0.05, seed=3)["eps"]
    m0 = S.MobilityModel(fr, fs, tab, eps, T, N)
    mt = S.MobilityModel(fr, fs, tab, eps, T, N, {"N_cm3": 1e17, "E_eV": float(np.mean(eps)) - 0.4, "width_eV": 0.0})
    nfree = 1e15
    eta = S.eta_for_density(eps, nfree / N, T)
    ref = 1e17 * float(S.fermi(np.array([np.mean(eps) - 0.4]), eta, T)[0])
    assert abs(mt.nt(np.array([nfree]))[0] / ref - 1) < 0.02 and not np.any(m0.nt(np.array([nfree])))
    V = np.array([0.5, 2.0, 8.0])
    J0 = S.jv_curve(m0, 100.0, V, 1e19)
    Jt = S.jv_curve(mt, 100.0, V, 1e19)
    assert np.all(Jt <= J0 * 1.0001) and Jt[0] < 0.7 * J0[0], (Jt / J0)


def test_film_kmc_cli():
    sym, Y = acene(2)
    sym = list(sym)
    with tempfile.TemporaryDirectory() as d:
        write_xyz(os.path.join(d, "m.xyz"), sym, Y)
        g_ = os.path.join(d, "f.gro")
        ordered_film(g_, sym, Y, n=(4, 4, 6), sp=(9.0, 7.0, 3.7), nframes=1, noise=0.04)
        common = ["--gro", g_, "--species", f"HST={d}/m.xyz", "--z-period", "22.2", "--quiet"]
        sd, fc = (os.path.join(d, x) for x in ("sd", "fc"))
        cli("site-disorder", *common, "--mode", "static", "--radius", "14", "--out", sd)
        cli("film-couplings", *common, "--out", fc)
        base = ["film-kmc", "--sites", sd + "_sites.csv", "--pairs", fc + "_pairs.csv", "--lam", "0.2", "--lam-out",
                "0.05", "--carriers", "hole"]
        k0, k1, k2 = (os.path.join(d, x) for x in ("k0", "k1", "k2"))
        V = ["--sclc-thickness", "80", "--sclc-voltages", "1", "2", "4", "8", "16"]
        cli(*base, *V, "--out", k0)
        txt = cli(*base, *V, "--trap-conc", "1e18", "--trap-depth", "0.3", "--rc", "20", "--out", k1)
        r0 = json.load(open(k0 + ".json", encoding="utf-8"))["carriers"]["hole"][0]
        r1 = json.load(open(k1 + ".json", encoding="utf-8"))["carriers"]["hole"][0]
        tl = r1["trap_limited"]
        assert 0 < tl["factor"] < 1 and abs(tl["mu_inplane"] - tl["factor"] * r1["mu_inplane"]) < 1e-20
        assert abs(r1["mu_inplane"] / r0["mu_inplane"] - 1) < 1e-9            # the network itself is unchanged
        s0, s1 = r0["sclc"][0], r1["sclc"][0]
        assert s1["traps"]["V_TFL_V"] > 0 and s1["J_A_cm2"][0] < s0["J_A_cm2"][0]
        va = np.array(s1["voltages_applied"])
        assert np.allclose(va, np.array(s1["voltages"]) + np.array(s1["J_A_cm2"]) * 20)
        assert "with_rc" in s1 and ("稀陷阱" in txt or "dilute traps" in txt) and "R_c" in txt
        cli(*base, "--trap-fraction", "0.05", "--trap-depth", "0.3", "--out", k2)
        r2 = json.load(open(k2 + ".json", encoding="utf-8"))["carriers"]["hole"][0]
        assert r2["mu_inplane"] < r0["mu_inplane"]
        bad = subprocess.run([sys.executable, "-m", "mobility_tool", *base, "--trap-conc", "1e16"], cwd=ROOT,
                             capture_output=True, text=True, env=dict(os.environ, PYTHONIOENCODING="utf-8"))
        assert bad.returncode != 0 and "--trap-depth" in bad.stderr


def main():
    test_local_modes()
    test_tlt_scaling()
    test_traps()
    test_tlt_cli()
    test_film_kmc_cli()
    print("test_v102 ok")


if __name__ == "__main__":
    main()
