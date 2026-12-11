# -*- coding: utf-8 -*-
"""adp-disorder: dynamic disorder of the transfer integrals from measured displacement parameters (v1.94).

1. TLS fit: U of a synthetic rigid molecule generated from known T, L, S is recovered exactly (R ≈ 0).
2. Symmetry expansion: U of a symmetry image equals R U Rᵀ of the asymmetric atom (pentacene, P-1).
3. Pentacene (room-temperature CIF with U_ij): σ_J bounds in a physical range, libration-only ≤ independent,
   the linear estimate close to the sampled one, shares sum to one, amplitude scaling ∝ √scale.
4. Command in English and Chinese, JSON and figure written; a CIF without U_ij gives a clear error."""
import json
import math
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
CIF = os.path.join(ROOT, "tests", "data", "pentacene_RT.cif")

from mobility_tool import adpdisorder as AD  # noqa: E402

# 1. TLS round trip
rng = np.random.default_rng(3)
X = rng.normal(size=(14, 3)) * [4.0, 2.0, 0.3]
A = rng.normal(size=(6, 6)) * 0.05
C = A @ A.T
T, S, L = C[:3, :3], C[3:, :3], C[3:, 3:]
S = S - np.eye(3) * np.trace(S) / 3
o = X.mean(0)
U = []
for x in X:
    M = AD._M(x - o)
    U.append(T + M @ L @ M.T + M @ S + S.T @ M.T)
f = AD.tls_fit(X, U, origin=o)
assert f["R"] < 1e-8, f["R"]
assert np.allclose(f["T"], T, atol=1e-8) and np.allclose(f["L"], L, atol=1e-8)

# 2. symmetry images
adp = AD.read_adp(CIF)
assert adp["n_aniso"] >= 20 and len(adp["cell_atoms"]) == 2 * adp["n_atoms"]
lab, sym, f0, U0, an = next(a for a in adp["atoms"] if a[4])
lat = adp["lattice"]
img = (-f0) % 1.0                                          # inversion −x, −y, −z
k = int(np.argmin([np.linalg.norm(((g - img + 0.5) % 1 - 0.5) @ lat) for _, g, _, _ in adp["cell_atoms"]]))
assert np.allclose(adp["cell_atoms"][k][2], U0, atol=1e-10)   # inversion leaves U unchanged

# 3. pentacene
r = AD.analyse(CIF, n_samples=60)
assert r["tls"]["R"] < 0.2
s = r["summary"]["hole"]
assert 0.1 < s["sigma_over_J_lib"] <= s["sigma_over_J"] < 1.2, s
for g in r["groups"]:
    c = g["hole"]
    if abs(c["J0_meV"]) < 10:
        continue
    assert c["sigma_lib_meV"] <= c["sigma_meV"] * 1.15
    assert abs(sum(c["shares"].values()) - 1) < 1e-6
    assert 0.6 < c["sigma_lin_meV"] / c["sigma_meV"] < 1.6, c
r4 = AD.analyse(CIF, n_samples=60, scale=4 * r["scale"])
g1 = next(g for g in r["groups"] if g["id"] == 1)["hole"]["sigma_lin_meV"]
g4 = next(g for g in r4["groups"] if g["id"] == 1)["hole"]["sigma_lin_meV"]
assert abs(g4 / g1 - 2.0) < 0.05, g4 / g1


# 4. command
def run(args, lang="en"):
    env = dict(os.environ, MOBILIS_LANG=lang, PYTHONIOENCODING="utf-8", OPENBLAS_NUM_THREADS="1")
    return subprocess.run([sys.executable, "-m", "mobility_tool"] + args, cwd=ROOT, capture_output=True, text=True,
                          encoding="utf-8", env=env, timeout=600)


p = run(["adp-disorder", CIF, "--samples", "30", "--tlt", "--realizations", "3", "--size", "10",
         "--out", str(TMP / "p")])
assert p.returncode == 0, p.stdout + p.stderr
assert "lower bound" in p.stdout and "TLT hole" in p.stdout
j = json.loads((TMP / "p.json").read_text(encoding="utf-8"))
assert j["tlt"]["hole"]["mu_lower_sigma"] > j["tlt"]["hole"]["mu_upper_sigma"] > 0
assert (TMP / "p.png").exists()
z = run(["adp-disorder", CIF, "--samples", "20", "--out", str(TMP / "z")], lang="zh")
assert z.returncode == 0 and "下限" in z.stdout and "上限" in z.stdout, z.stdout + z.stderr
e = run(["adp-disorder", os.path.join(ROOT, "tests", "data", "rubrene_QQQCIG09.cif")])
assert e.returncode != 0 and "anisotropic displacement" in e.stderr, e.stderr
print("ok")
