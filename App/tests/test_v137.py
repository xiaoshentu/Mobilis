# -*- coding: utf-8 -*-
"""v1.87.0: tsl (thermally stimulated luminescence glow curves from a DOS).

Independent checks: the transport-energy condition holds at the returned E_tr and E_tr rises with T; the peak
temperature and width grow with σ and a slower heating rate moves the peak to lower T (as measured); the glow
releases (almost) all carriers; site energies drawn from a Gaussian give nearly the Gaussian curve and a broader
tail gives a later peak; σ is recovered from the peak temperature of a computed curve; CLI with a measured curve in
English and Chinese."""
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
os.environ["PYTHONIOENCODING"] = "utf-8"
os.environ.setdefault("MOBILIS_LANG", "en")
os.environ.setdefault("MPLBACKEND", "Agg")
from mobility_tool import tsl as TS  # noqa: E402

D = tempfile.mkdtemp()


def grid(s):
    return np.linspace(-7 * s, 3 * s, 1201)


def test_transport_energy():
    s, a = 0.1, 2.0
    gr = grid(s)
    g = TS.gaussian_dos(s, 1e21, gr) * 1e-24
    E = []
    for T in (20.0, 100.0, 300.0):
        Etr, r = TS.transport_energy(gr, g, T, a)
        k = int(np.argmin(abs(gr - Etr)))
        N = np.cumsum(g)[k] * (gr[1] - gr[0])
        lhs = 2 / (3 * a) * (4 * math.pi / 3) ** (-1 / 3) * N ** (-4 / 3) * g[k]
        assert abs(lhs * TS.KB_EV * T - 1) < 0.05, (T, lhs * TS.KB_EV * T)
        assert abs(r - (4 * math.pi / 3 * N) ** (-1 / 3)) < 1e-9
        E.append(Etr)
    assert E[0] < E[1] < E[2]


def test_trends():
    res = {}
    for s in (0.06, 0.10):
        res[s] = TS.glow(grid(s), TS.gaussian_dos(s, 1e21, grid(s)))
    assert res[0.10]["T_peak_K"] > res[0.06]["T_peak_K"] + 20 and res[0.10]["fwhm_K"] > res[0.06]["fwhm_K"]
    assert res[0.10]["released_fraction"] > 0.99
    slow = TS.glow(grid(0.10), TS.gaussian_dos(0.10, 1e21, grid(0.10)), beta=0.01)
    assert slow["T_peak_K"] < res[0.10]["T_peak_K"]
    # site energies from the same Gaussian: close; a broader (exponential) tail: later peak
    rng = np.random.default_rng(1)
    e = rng.normal(scale=0.10, size=20000)
    gr = np.linspace(-0.7, 0.4, 1401)
    g, sd, bw = TS.sample_dos(e, 1e21, gr)
    r = TS.glow(gr, g)
    assert abs(r["T_peak_K"] - res[0.10]["T_peak_K"]) < 0.08 * res[0.10]["T_peak_K"], r["T_peak_K"]
    tail = np.concatenate([e, -0.25 - rng.exponential(0.08, size=600)])
    g2, _, _ = TS.sample_dos(tail, 1e21, np.linspace(-1.0, 0.4, 1601))
    r2 = TS.glow(np.linspace(-1.0, 0.4, 1601), g2)
    assert r2["T_peak_K"] > r["T_peak_K"] + 10, (r2["T_peak_K"], r["T_peak_K"])
    return res


def test_sigma_from_peak():
    r = TS.glow(grid(0.085), TS.gaussian_dos(0.085, 1e21, grid(0.085)))
    s = TS.sigma_from_peak(r["T_peak_K"], 1e21)
    assert abs(s - 0.085) < 0.003, s


def test_cli():
    rng = np.random.default_rng(2)
    p = os.path.join(D, "sites.csv")
    with open(p, "w") as fh:
        fh.write("mol,E_h_eV\n" + "".join(f"{k},{-5.4 + rng.normal(scale=0.09):.5f}\n" for k in range(3000)))
    r = TS.glow(grid(0.1), TS.gaussian_dos(0.1, 1e21, grid(0.1)))
    ex = os.path.join(D, "exp.txt")
    np.savetxt(ex, np.c_[r["T_K"][::8], r["I"][::8]])
    for lang in ("en", "zh"):
        env = {**os.environ, "MOBILIS_LANG": lang}
        pre = os.path.join(D, f"tsl_{lang}")
        out = subprocess.run([sys.executable, "-m", "mobility_tool", "tsl", "--energies", p, "--column", "E_h_eV",
                              "--exp", ex, "--out", pre], cwd=ROOT, capture_output=True, text=True, encoding="utf-8",
                             env=env, timeout=600)
        assert out.returncode == 0, out.stdout + out.stderr
        js = json.load(open(pre + ".json", encoding="utf-8"))
        assert abs(js["sigma_eV"] - 0.09) < 0.006 and abs(js["exp"]["sigma_gauss_eV"] - 0.1) < 0.004
        assert os.path.exists(pre + ".csv") and os.path.exists(pre + ".png")
        if lang == "zh":
            assert "热释光" in out.stdout, out.stdout


def main():
    test_transport_energy()
    res = test_trends()
    print(f"  Gaussian DOS: σ 60 meV → peak {res[0.06]['T_peak_K']:.0f} K, σ 100 meV → {res[0.10]['T_peak_K']:.0f} K")
    test_sigma_from_peak(); test_cli()
    print("test_v137 ok")


if __name__ == "__main__":
    main()
