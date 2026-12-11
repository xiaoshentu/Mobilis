# -*- coding: utf-8 -*-
"""film-network: large networks with the disorder statistics of a computed film (stochnet.py, v1.73).

A synthetic slab (6 × 6 × 3 sites on a 10 Å lattice, periodic in x and y) written as site-disorder / film-couplings
CSV files. Checks: the box is recovered from the pair images; tiling keeps the coordination and the number of edges;
without energetic disorder and with equal couplings μ is the same for every size and equals the exact simple-cubic
value; the random field reproduces a prescribed correlation a·exp(−r/ξ) (fitted back on a large tiled network) and
the width per species; resampled couplings keep the distribution of each hop-length bin; μ(L) of a disordered film
and the extrapolation are written by the command in English and Chinese."""
import csv
import json
import os
import subprocess
import sys
import tempfile
from pathlib import Path

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
sys.path.insert(0, ROOT)
os.environ.setdefault("MPLBACKEND", "Agg")
TMP = Path(tempfile.mkdtemp())

from mobility_tool import filmcoupling as FC  # noqa: E402
from mobility_tool import filmkmc as K  # noqa: E402
from mobility_tool import stochnet as SN  # noqa: E402

NX, NY, NZ, A = 6, 6, 3, 10.0


def write_film(prefix, sigma=0.0, J_meV=10.0, seed=0, jitter=0.0):
    rng = np.random.default_rng(seed)
    idx = {}
    with open(f"{prefix}_sites.csv", "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["frame", "res", "mol", "x_A", "y_A", "z_A", "E_cation_eV"])
        m = 0
        for x in range(NX):
            for y in range(NY):
                for z in range(NZ):
                    m += 1
                    idx[(x, y, z)] = m
                    w.writerow([0, "HOS", m, x * A + 1, y * A + 1, z * A + 1, f"{sigma * rng.standard_normal():.6f}"])
    with open(f"{prefix}_pairs.csv", "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["frame", "i", "j", "res_i", "res_j", "na", "nb", "nc", "dx_A", "dy_A", "dz_A", "r_A", "dmin_A",
                    "J_hole_meV", "J_electron_meV"])
        for (x, y, z), i in idx.items():
            for d in ((1, 0, 0), (0, 1, 0), (0, 0, 1)):
                X, Y, Z = x + d[0], y + d[1], z + d[2]
                if Z >= NZ:
                    continue
                na, nb = X // NX, Y // NY
                j = idx[(X % NX, Y % NY, Z)]
                J = J_meV * (1 + jitter * rng.standard_normal())
                w.writerow([0, i, j, "HOS", "HOS", na, nb, 0, d[0] * A, d[1] * A, d[2] * A, A, 3.5, f"{J:.4f}",
                            f"{J:.4f}"])
    return f"{prefix}_sites.csv", f"{prefix}_pairs.csv"


s_csv, p_csv = write_film(str(TMP / "flat"))
sites, pairs = K.read_sites(s_csv), FC.read_pairs_csv(p_csv)
box = SN.lattice_from_pairs(sites, pairs)
assert box[2] is None and np.allclose(box[0], [60, 0, 0]) and np.allclose(box[1], [0, 60, 0]), box
net = K.build_network(sites, pairs, "hole")
img, err = SN.edge_images(net, box)
assert err < 1e-6 and np.abs(img).max() == 1
big, sb = SN.tile(net, box, 3)
assert len(big["eps"]) == 9 * len(net["eps"]) and len(big["i"]) == 9 * len(net["i"])
deg0 = np.bincount(np.concatenate([net["i"], net["j"]]), minlength=len(net["eps"]))
deg = np.bincount(np.concatenate([big["i"], big["j"]]), minlength=len(big["eps"]))
assert np.array_equal(deg, np.tile(deg0, 9)) and np.allclose(sb[0], [180, 0, 0])
# no disorder: μ independent of size and equal to the exact lattice value  μ = e a² k / kT  (in-plane, per direction)
T, lam = 300.0, 0.2
res = SN.size_scan(net, box, [1, 2, 3], lam, 0.0, T, "marcus", seeds=1, couplings="keep", a_xi=(0.0, 1.0))
k = K.rate(np.array([0.01 ** 2]), np.array([0.0]), lam, 0.0, T, "marcus")[0]
mu_exact = (A * 1e-8) ** 2 * k / (K.KB_EV * T)
for r in res["sizes"]:
    assert abs(r["mu"] / mu_exact - 1) < 1e-6, (r["mu"], mu_exact)
assert abs(res["mu_original"] / mu_exact - 1) < 1e-6 and res["converged"]

# random field: prescribed correlation recovered on a large network
rng = np.random.default_rng(5)
bigc, sbc = SN.tile(net, box, 8)
g = SN.random_field(bigc["pos"], sbc, 0.7, 12.0, rng)
assert abs(g.mean()) < 1e-9 and abs(g.std() - 1) < 1e-9
r, C, cnt = SN.correlation(bigc["pos"], g, sbc, r_max=60.0, dr=5.0)
a_fit, xi_fit = SN.fit_correlation(r, C, cnt)
assert 0.5 < a_fit < 0.9 and 7.0 < xi_fit < 18.0, (a_fit, xi_fit)
g0 = SN.random_field(bigc["pos"], sbc, 0.0, 12.0, rng)
r0, C0, c0 = SN.correlation(bigc["pos"], g0, sbc, r_max=40.0, dr=5.0)
assert np.nanmax(np.abs(C0[c0 > 100])) < 0.06

# disordered film with coupling jitter: statistics carried over, couplings resampled within bins
s2, p2 = write_film(str(TMP / "dis"), sigma=0.08, J_meV=8.0, seed=2, jitter=0.4)
sites2, pairs2 = K.read_sites(s2), FC.read_pairs_csv(p2)
net2 = K.build_network(sites2, pairs2, "hole")
z, stats = SN.standardized(net2)
big2, _ = SN.realize(net2, box, 3, 0.5, 8.0, stats, np.random.default_rng(1))
assert abs(big2["eps"].mean() - stats["HOS"]["mean"]) < 0.02 and abs(big2["eps"].std() / stats["HOS"]["sigma"] - 1) < 0.1
assert set(np.round(big2["J2"], 12)) <= set(np.round(net2["J2"], 12))
assert not np.array_equal(big2["J2"], np.tile(net2["J2"], 9))      # not a copy of the tiles
# each tiled edge takes a coupling of its own hop-length bin (z hops only from z hops)
dz = np.abs(net2["r"][:, 2]) > 1
assert set(np.round(big2["J2"][np.tile(dz, 9)], 12)) <= set(np.round(net2["J2"][dz], 12))
ex = SN.extrapolate([{"L_A": 60, "mu": 2.0}, {"L_A": 120, "mu": 1.5}, {"L_A": 180, "mu": 1.3333333}])
assert abs(ex["mu_inf"] - 1.0) < 1e-3 and not ex["converged"]


def run(args, lang="en"):
    env = dict(os.environ, MOBILIS_LANG=lang, PYTHONIOENCODING="utf-8", MPLBACKEND="Agg")
    return subprocess.run([sys.executable, "-m", "mobility_tool"] + args, cwd=ROOT, capture_output=True, text=True,
                          encoding="utf-8", env=env, timeout=600)


p = run(["film-network", "--sites", s2, "--pairs", p2, "--lam", "0.2", "--lam-out", "0.1", "--sizes", "1,2,3", "--seeds", "2",
         "--out", str(TMP / "n")])
assert p.returncode == 0, p.stdout + p.stderr
assert "μ∞ =" in p.stdout and "original film" in p.stdout, p.stdout
j = json.loads((TMP / "n.json").read_text(encoding="utf-8"))
h = j["carriers"]["hole"]
assert [r["n"] for r in h["sizes"]] == [1, 2, 3] and h["sizes"][2]["sites"] == 9 * NX * NY * NZ
assert all(r["mu"] > 0 for r in h["sizes"]) and (TMP / "n_hole.png").stat().st_size > 1000
z_ = run(["film-network", "--sites", s2, "--pairs", p2, "--lam", "0.2", "--sizes", "1,2", "--seeds", "1",
          "--corr", "0.5,8", "--no-ablation", "--out", str(TMP / "z")], lang="zh")
assert z_.returncode == 0 and "原始薄膜" in z_.stdout, z_.stdout + z_.stderr
print("ok")
