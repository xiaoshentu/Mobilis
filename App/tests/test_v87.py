"""v1.51.0: SCLC — mean-field master equation μ(F, n) with site exclusion, drift–diffusion + Poisson (Newton),
Mott–Gurney / Murgatroyd extraction, film-kmc --sclc-thickness."""
import json
import os
import sys
import tempfile

import numpy as np

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, ROOT)
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from test_v74 import cli, write_xyz  # noqa: E402
from test_v86 import cubic, ordered_film  # noqa: E402

from mobility_tool import filmkmc as K  # noqa: E402
from mobility_tool import filmsclc as S  # noqa: E402
from mobility_tool.bench import acene  # noqa: E402


class Model:
    """μ = μ0 exp(γ √F), g = g0 (no density dependence)."""

    def __init__(self, mu0=1e-4, gamma=0.0, g0=1.0):
        self.mu0, self.gamma, self.g0 = mu0, gamma, g0

    def mu(self, n, F):
        # flat below 1e4 V/cm, as the μ(F, n) table (√|F| has an infinite slope at F = 0)
        return self.mu0 * np.exp(self.gamma * np.sqrt(np.maximum(np.abs(F), 1e4))) * np.ones(np.shape(n))

    def g(self, n):
        return np.full(np.shape(n), self.g0)


def main():
    T = 300.0
    # ---- mean field: exclusion on an ordered lattice gives exactly (1 − n/N); low density = single carrier
    net = cubic(sig=0.0)
    F = (0.0, 0.0, 1e5)
    e = K.edge_rates(net, 0.2, 0.05, T, field=F)
    mu1 = K.steady_state_mobility(net, *e, F, T=T)["mu_field"]
    for fr in (1e-8, 0.1, 0.3):
        mu, info = S.mean_field_mobility(net, e, fr, F, T)
        assert abs(mu / mu1 - (1 - fr)) < 1e-6, (fr, mu / mu1)
    # disorder: mobility rises with the density (filling of the tail states)
    net = cubic(sig=0.08, seed=3)
    e = K.edge_rates(net, 0.2, 0.05, T, field=F)
    mu1 = K.steady_state_mobility(net, *e, F, T=T)["mu_field"]
    m = [S.mean_field_mobility(net, e, fr, F, T)[0] for fr in (1e-8, 1e-3, 1e-2, 1e-1)]
    assert abs(m[0] / mu1 - 1) < 1e-4 and m[1] < m[2] < m[3] and m[3] > 5 * m[0], m
    # zero-field occupation is Fermi–Dirac: the Einstein enhancement g ≥ 1 and → 1 at low density
    assert abs(S.einstein_g(net["eps"], 1e-7, T) - 1) < 0.01 and S.einstein_g(net["eps"], 0.1, T) > 1.5
    # bilinear table interpolation reproduces the table at the nodes
    fr_, fs_ = [1e-5, 1e-3], [1e4, 1e5]
    tab = np.array([[1e-4, 2e-4], [3e-4, 6e-4]])
    mm = S.MobilityModel(fr_, fs_, tab, net["eps"], T, 1e21)
    assert np.allclose(mm.mu(np.array([1e16, 1e18]), np.array([1e4, 1e5])), [1e-4, 6e-4])

    # ---- drift–diffusion (g = 1): approaches Mott–Gurney from above (diffusion of the injected carriers),
    # mesh-converged; Mott–Gurney extraction overestimates μ by the known diffusion correction
    V = np.logspace(-1, np.log10(20), 10)
    L = 100.0
    MG = 9 / 8 * 3 * S.E0 * 1e-4 * V ** 2 / (L * 1e-7) ** 3
    J1 = S.jv_curve(Model(), L, V, 1e20)
    r = J1 / MG
    assert np.all(r > 1) and r[-1] < 1.15 and np.all(np.diff(r) < 0), r
    J2 = S.jv_curve(Model(), L, V[-4:], 1e20, nodes=241)
    assert np.all(np.abs(J2 / J1[-4:] - 1) < 0.02), J2 / J1[-4:]
    ex = S.extract(V, J1, L)
    assert 1.0 < ex["mu_MG"] / 1e-4 < 1.4, ex
    # field-dependent mobility μ0 exp(γ√F): Murgatroyd recovers γ and μ0 roughly (0.891 is an approximation and
    # diffusion adds to J)
    g = 1.5e-3
    Jg = S.jv_curve(Model(gamma=g), L, V, 1e20)
    ex = S.extract(V, Jg, L)
    assert abs(ex["gamma_Murgatroyd"] / g - 1) < 0.5 and 0.5 < ex["mu0_Murgatroyd"] / (1e-4 * np.exp(g * 100)) < 2.0, ex
    assert np.all(Jg > J1)
    # lower contact density (barrier): less current
    assert S.jv_curve(Model(), L, V[-3:], 1e17)[-1] < J1[-1]

    # ---- command line on a z-periodic film
    sym, Y = acene(2)
    sym = list(sym)
    with tempfile.TemporaryDirectory() as d:
        write_xyz(os.path.join(d, "m.xyz"), sym, Y)
        g_ = os.path.join(d, "f.gro")
        ordered_film(g_, sym, Y, n=(4, 4, 6), sp=(9.0, 7.0, 3.7), nframes=1, noise=0.04)
        common = ["--gro", g_, "--species", f"HST={d}/m.xyz", "--z-period", "22.2", "--quiet"]
        sd, fc, km = (os.path.join(d, x) for x in ("sd", "fc", "km"))
        cli("site-disorder", *common, "--mode", "static", "--radius", "14", "--out", sd)
        assert json.load(open(sd + ".json", encoding="utf-8"))["boxes"][0][3][2] == 22.2
        cli("film-couplings", *common, "--out", fc)
        txt = cli("film-kmc", "--sites", sd + "_sites.csv", "--pairs", fc + "_pairs.csv", "--lam", "0.2",
                  "--lam-out", "0.05", "--carriers", "hole", "--sclc-thickness", "80", "--sclc-voltages", "0.5", "1",
                  "2", "4", "8", "16", "--out", km)
        js = json.load(open(km + ".json", encoding="utf-8"))
        sc = js["carriers"]["hole"][0]["sclc"][0]
        assert sc["site_density_cm3"] > 1e20 and len(sc["J_A_cm2"]) == 6 and all(x > 0 for x in sc["J_A_cm2"])
        assert np.array(sc["mu_table"]).shape == (6, 4) and "Mott" in txt
        assert os.path.getsize(km + "_sclc.png") > 5000
    print("test_v87 ok")


if __name__ == "__main__":
    main()
