"""v1.53.0: μ(T) — exact zero-field mobility of the frozen film at several temperatures, fitted like experimental
data (GDM / correlated σ, Arrhenius E_a; finite-size points left out), and the T = 0 Jortner rate (mlj0) kept for
comparison."""
import json
import os
import sys
import tempfile
import time

import numpy as np

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, ROOT)
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from test_v74 import cli, write_xyz  # noqa: E402
from test_v86 import cubic, ordered_film  # noqa: E402

from mobility_tool import filmkmc as K  # noqa: E402
from mobility_tool.bench import acene  # noqa: E402
from mobility_tool.mobility import KB_EV  # noqa: E402


def main():
    t0 = time.time()
    # ---- the fits recover the parameters of synthetic data exactly
    T = np.array([200, 225, 250, 275, 300, 325, 350.0])
    b = 1 / (KB_EV * T)
    f = K.fit_temperature(T, 1e-3 * np.exp(-(2 * 0.09 / 3 * b) ** 2), 0.09)
    assert abs(f["sigma_GDM_eV"] - 0.09) < 1e-9 and abs(f["sigma_CDM_eV"] - 0.09 * (2 / 3) / 0.6) < 1e-9
    f = K.fit_temperature(T, 1e-2 * np.exp(-0.25 * b))
    assert abs(f["Ea_arrhenius_eV"] - 0.25) < 1e-9 and f["r2_arrhenius"] > 0.999999
    f = K.fit_temperature(T, 1e-2 * np.exp(-0.1 * b - (0.05 * b) ** 2))
    assert abs(f["Ea_polaron_eV"] - 0.1) < 1e-6 and abs(f["sigma_eff_eV"] - 0.075) < 1e-6
    # finite-size points (n_eff < 20) are left out when ≥ 3 remain
    f = K.fit_temperature(T, 1e-3 * np.exp(-(0.06 * b) ** 2), n_eff=[5, 10, 30, 40, 50, 60, 70])
    assert f["T_excluded_finite_size"] == [200.0, 225.0] and f["n"] == 5

    # ---- ordered lattice, Marcus: μ ∝ T^−3/2 e^(−λ/4kT) → Arrhenius E_a = λ/4 − (3/2) k T̄
    net = cubic(n=8, nz=8, sig=0.0)
    rows = K.temperature_scan(net, 0.4, 0.0, T, "marcus")
    f = K.fit_temperature(T, [x["mu_inplane"] for x in rows])
    ea = 0.1 - 1.5 * KB_EV / np.mean(1 / T)
    assert abs(f["Ea_arrhenius_eV"] / ea - 1) < 0.03, (f["Ea_arrhenius_eV"], ea)
    assert "mu_zz" in rows[0] or not net.get("z_periodic")

    # ---- Gaussian disorder, Miller–Abrahams (the case GDM was derived for): σ_GDM close to the DOS width
    net = cubic(n=20, nz=20, sig=0.06, seed=4)
    rows = K.temperature_scan(net, 0.2, 0.05, T, "miller")
    f = K.fit_temperature(T, [x["mu_inplane"] for x in rows], 0.06, [x["n_eff_sites"] for x in rows])
    assert 0.8 < f["sigma_GDM_eV"] / 0.06 < 1.3 and f["r2_GDM"] > 0.99, f
    assert rows[0]["n_eff_sites"] < rows[-1]["n_eff_sites"]                  # deeper relaxation when cold

    # ---- T = 0 Jortner: no detailed balance, slower uphill hops → lower mobility in a disordered film
    kt = KB_EV * 300
    up, dn = K.rate(1e-4, 0.3, 0.2, 0.05, 300, "mlj0"), K.rate(1e-4, -0.3, 0.2, 0.05, 300, "mlj0")
    assert up / dn / np.exp(-0.3 / kt) < 0.1
    # (v1.71.2: zero_field_mobility — homogenization for mlj, linear response of the master equation for mlj0)
    mu = {m: K.zero_field_mobility(net, 0.2, 0.05, 300, m)["mu_inplane"] for m in ("mlj", "mlj0")}
    assert mu["mlj0"] < mu["mlj"], mu

    # ---- command line: --temperatures on a z-periodic film; --rate mlj0
    sym, Y = acene(2)
    sym = list(sym)
    with tempfile.TemporaryDirectory() as d:
        write_xyz(os.path.join(d, "m.xyz"), sym, Y)
        g_ = os.path.join(d, "f.gro")
        ordered_film(g_, sym, Y, n=(4, 4, 6), sp=(9.0, 7.0, 3.7), nframes=1, noise=0.04)
        common = ["--gro", g_, "--species", f"HST={d}/m.xyz", "--z-period", "22.2", "--quiet"]
        sd, fc, km = (os.path.join(d, x) for x in ("sd", "fc", "km"))
        cli("site-disorder", *common, "--mode", "static", "--radius", "14", "--out", sd)
        cli("film-couplings", *common, "--out", fc)
        txt = cli("film-kmc", "--sites", sd + "_sites.csv", "--pairs", fc + "_pairs.csv", "--lam", "0.2", "--lam-out",
                  "0.05", "--carriers", "hole", "--temperatures", "250", "300", "350", "400", "--out", km)
        js = json.load(open(km + ".json", encoding="utf-8"))
        r = js["carriers"]["hole"][0]
        assert len(r["mu_T"]) == 4 and "mu_zz" in r["mu_T"][0] and "sigma_GDM_eV" in r["mu_T_fit"]
        assert "mu_T_fit_zz" in r and "GDM" in txt and os.path.getsize(km + "_muT.png") > 5000
        txt0 = cli("film-kmc", "--sites", sd + "_sites.csv", "--pairs", fc + "_pairs.csv", "--lam", "0.2", "--lam-out",
                   "0.05", "--carriers", "hole", "--rate", "mlj0", "--out", km + "0")
        assert "T = 0" in txt0
    print(f"test_v89 ok ({time.time() - t0:.0f} s)")


if __name__ == "__main__":
    main()
