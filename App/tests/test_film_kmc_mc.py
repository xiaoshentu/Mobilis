# -*- coding: utf-8 -*-
"""film-kmc-mc: many carriers with site exclusion and Coulomb repulsion on the film network (mckmc.py, v1.80).

Synthetic slab of test_film_network (6 × 6 × 3 sites, 10 Å, periodic in x and y). Checks: one carrier reproduces the
exact single-carrier mobility at the same field; without disorder and without Coulomb, n carriers give
μ = μ₁ (1 − n/N) (exclusion only, exact for a uniform lattice) and the mean-field result agrees; Coulomb repulsion
lowers μ at high density and its effect vanishes for a large permittivity; electrons drift against the field with
a positive mobility; the rate table matches film-kmc rates for mlj2; the command writes JSON and figure in English
and Chinese."""
import json
import os
import subprocess
import sys
from pathlib import Path

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
sys.path.insert(0, ROOT)
sys.path.insert(0, HERE)
os.environ.setdefault("MPLBACKEND", "Agg")

_src = open(os.path.join(HERE, "test_film_network.py"), encoding="utf-8").read()
exec(_src[:_src.index("s_csv, p_csv = write_film")])               # write_film, TMP, K, FC, SN, A

from mobility_tool import mckmc as MC  # noqa: E402
from mobility_tool.filmsclc import mean_field_mobility  # noqa: E402


def add_anion(s_csv):
    lines = open(s_csv).read().splitlines()
    out = [lines[0] + ",E_anion_eV"] + [ln + "," + ln.split(",")[-1] for ln in lines[1:]]
    open(s_csv, "w").write("\n".join(out) + "\n")


s_csv, p_csv = write_film(str(TMP / "flat"))
add_anion(s_csv)
sites, pairs = K.read_sites(s_csv), FC.read_pairs_csv(p_csv)
box = SN.lattice_from_pairs(sites, pairs)
net = K.build_network(sites, pairs, "hole")
T, lam, F = 300.0, 0.2, (1e5, 0.0, 0.0)
tabs = MC.rate_tables(net, lam, 0.0, T, "marcus")
edges = K.edge_rates(net, lam, 0.0, T, "marcus", 0.2, F)
mu1, _ = mean_field_mobility(net, edges, 1e-9, np.asarray(F), T)

# one carrier = exact
r = MC.simulate(net, box, tabs, 1, F, T, coulomb=False, steps=6000, seed=2)
assert abs(r["mu_cm2_Vs"] / mu1 - 1) < 0.01, (r, mu1)
# exclusion on a uniform lattice: μ₁ (1 − n/N), and mean field agrees
ns = len(net["eps"])
for n in (10, 30):
    r = MC.simulate(net, box, tabs, n, F, T, coulomb=False, steps=12000, seed=3)
    want = mu1 * (1 - n / ns)
    assert abs(r["mu_cm2_Vs"] / want - 1) < 0.05, (n, r["mu_cm2_Vs"], want)
    mf, _ = mean_field_mobility(net, edges, n / ns, np.asarray(F), T)
    assert abs(mf / want - 1) < 0.02, (n, mf, want)
# Coulomb lowers μ at high density; ε_r → ∞ recovers exclusion only
rc = MC.simulate(net, box, tabs, 30, F, T, eps_r=3.0, r_cut=25.0, coulomb=True, steps=12000, seed=3)
rx = MC.simulate(net, box, tabs, 30, F, T, eps_r=1e6, r_cut=25.0, coulomb=True, steps=12000, seed=3)
assert rc["mu_cm2_Vs"] < 0.7 * mu1 * (1 - 30 / ns), rc
assert abs(rx["mu_cm2_Vs"] / (mu1 * (1 - 30 / ns)) - 1) < 0.05, rx
# electrons: positive mobility
net_e = K.build_network(sites, pairs, "electron")
re_ = MC.simulate(net_e, box, MC.rate_tables(net_e, lam, 0.0, T, "marcus"), 1, F, T, coulomb=False, steps=6000)
assert abs(re_["mu_cm2_Vs"] / mu1 - 1) < 0.01, re_
# rate table = film-kmc rates (mlj2, two species)
lam2 = {"HOS": {"q": 0.15, "cl": 0.0, "hw": 0.17, "ratio": 1.4}}
t2 = MC.rate_tables(net, lam2, 0.1, T, "mlj2", 0.17)
sub = {"res": ["HOS", "HOS"], "eps": np.array([0.0, 0.07]), "i": np.array([0]), "j": np.array([1]),
       "r": np.zeros((1, 3)), "J2": np.array([1.0]), "carrier": "hole", "pos": np.zeros((2, 3))}
i, j, _, k = K.edge_rates(sub, lam2, 0.1, T, "mlj2", 0.17)
for a_, b_, dg in ((0, 1, 0.07), (1, 0, -0.07)):
    kk = k[(i == a_) & (j == b_)][0]
    assert abs(MC._table_rates(t2, "HOS", "HOS", np.array([dg]))[0] / kk - 1) < 1e-3

# command, English and Chinese (disordered film)
s2, p2 = write_film(str(TMP / "dis"), sigma=0.07, jitter=0.2, seed=5)
add_anion(s2)
env = dict(os.environ, PYTHONPATH=ROOT)
for lang in ("en", "zh"):
    out = str(TMP / f"mc_{lang}")
    cmd = [sys.executable, "-m", "mobility_tool", "--lang", lang, "film-kmc-mc", "--sites", s2, "--pairs", p2,
           "--lam", "0.2", "--rate", "marcus", "--lam-out", "0", "--fractions", "0.02,0.1", "--steps", "3000",
           "--out", out]
    p = subprocess.run(cmd, capture_output=True, text=True, env=env, timeout=600)
    assert p.returncode == 0, p.stdout + p.stderr
    d = json.load(open(out + ".json", encoding="utf-8"))
    assert len(d["rows"]) == 2 and d["mu_single_cm2_Vs"] > 0 and Path(out + ".png").exists()
    assert all(r_["exclusion"]["mu_cm2_Vs"] > 0 and "mean_field" in r_ for r_ in d["rows"])
    if lang == "zh":
        assert "单载流子" in p.stdout, p.stdout
print("test_film_kmc_mc OK")
