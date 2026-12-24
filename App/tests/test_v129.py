# -*- coding: utf-8 -*-
"""v1.81.0: refractive --e0 (n(λ) with a one-oscillator polarizability), --write-nk-e, --profile (depth profile of
n_o, n_e in slices of an MD film).

Independent checks: n(λ) satisfies Lorentz–Lorenz with α(0)/(1 − (hc/λE0)²) and decreases with λ; λ above the
oscillator energy is refused; a two-layer film (vertical molecules below, flat above, equal density) gives n_e > n_o
in the lower slices and n_e < n_o in the upper ones, slice densities equal molecules / (area·dz); CLI in English and
Chinese writes the profile CSV and the n(λ) tables."""
import csv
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
os.environ["PYTHONIOENCODING"] = "utf-8"
os.environ.setdefault("MOBILIS_LANG", "en")
os.environ.setdefault("MPLBACKEND", "Agg")
from mobility_tool import refractive as RF  # noqa: E402
from mobility_tool.morphology import write_gro  # noqa: E402
from test_v111 import _archive_log  # noqa: E402

D = tempfile.mkdtemp()
SYM = ["C", "C", "C", "C", "H", "H"]
X = np.array([[0, 0, -2.0], [0, 0, -0.7], [0, 0, 0.7], [0, 0, 2.0], [0, 0.9, 2.6], [0, -0.9, -2.6]])
ALPHA = np.diag([50.0, 60.0, 150.0])


def test_dispersion():
    rows = RF.dispersion(np.eye(3) * 80.0, 1.1, 300.0, 4.0, RF.lambda_grid("400:800:100"))
    N = 1.1 * RF.N_A / 300.0
    K = 4 * math.pi / 3 * N * RF.BOHR3_CM3
    for r in rows:
        a = 80.0 / (1 - (RF.HC_EV_NM / r["lambda_nm"] / 4.0) ** 2)
        assert abs((r["n_iso"] ** 2 - 1) / (r["n_iso"] ** 2 + 2) - K * a) < 1e-12
    n = [r["n_iso"] for r in rows]
    assert all(x > y for x, y in zip(n, n[1:])) and n[-1] > RF.indices(np.eye(3) * 80.0, 1.1, 300.0)["n_iso"]
    try:
        RF.dispersion(np.eye(3) * 80.0, 1.1, 300.0, 3.0, [400.0])
        raise AssertionError
    except ValueError:
        pass


def two_layer(path):
    rng = np.random.default_rng(1)
    Xall, names, resid, resn, k = [], [], [], [], 0
    flat = np.array([[1, 0, 0], [0, 0, 1], [0, -1, 0.0]])          # long axis (z of the reference) → x
    for layer, R in ((0, np.eye(3)), (1, flat)):
        for ix in range(6):
            for iy in range(6):
                for iz in range(3):
                    k += 1
                    c = np.array([ix * 8.0 + 4, iy * 8.0 + 4, 5 + layer * 30 + iz * 8.0]) + rng.normal(0, 0.2, 3)
                    Xall.append(X @ R.T + c)
                    names += [f"{s}{i}" for i, s in enumerate(SYM)]
                    resid += [k] * len(SYM); resn += ["MOL"] * len(SYM)
    write_gro(path, [{"names": names, "resid": np.array(resid), "resname": resn, "X": np.vstack(Xall),
                      "box": np.diag([48.0, 48.0, 100.0]), "title": "two layers"}])


def test_profile():
    g = os.path.join(D, "two.gro"); two_layer(g)
    pm = {}
    RF.film_tensor(g, SYM, X, ALPHA, per_molecule=pm)
    prof = RF.depth_profile(np.concatenate(pm["T"]), np.concatenate(pm["z"]), float(np.mean(pm["area"])), 1, 12.0)
    low = [p for p in prof if p["z1"] <= 30]
    high = [p for p in prof if p["z0"] >= 30]
    assert low and high
    assert all(p["birefringence"] > 0.01 for p in low) and all(p["birefringence"] < -0.01 for p in high), prof
    for p in prof:
        assert abs(p["N_cm-3"] - p["molecules"] / (48.0 * 48.0 * 12.0 * 1e-24)) < 1e-6 * p["N_cm-3"]


def test_cli():
    _archive_log(os.path.join(D, "polar.log"), SYM, X, [50, 0, 60, 0, 0, 150])
    g = os.path.join(D, "two.gro"); two_layer(g)
    for lang in ("en", "zh"):
        pre = os.path.join(D, f"rf_{lang}")
        r = subprocess.run([sys.executable, "-m", "mobility_tool", "refractive", "--polar", os.path.join(D, "polar.log"),
                            "--density", "1.0", "--mw", "500", "--film", g, "--profile", "12", "--e0", "4.5", "--lam", "450,550,650",
                            "--write-nk", pre + "_o.nk", "--write-nk-e", pre + "_e.nk", "--out", pre], cwd=ROOT,
                           capture_output=True, text=True, encoding="utf-8", env={**os.environ, "MOBILIS_LANG": lang},
                           timeout=300)
        assert r.returncode == 0, r.stdout + r.stderr
        js = json.load(open(pre + ".json", encoding="utf-8"))
        assert len(js["dispersion"]) == 3 and js["depth_profile"]
        assert len(list(csv.reader(open(pre + "_profile.csv", encoding="utf-8")))) == len(js["depth_profile"]) + 1
        nk = [ln.split() for ln in open(pre + "_e.nk")]
        assert len(nk) == 3 and abs(float(nk[0][1]) - js["dispersion"][0]["n_e"]) < 1e-4
        if lang == "zh":
            assert "色散" in r.stdout and "深度分布" in r.stdout, r.stdout


def main():
    test_dispersion(); test_profile(); test_cli()
    print("test_v129 ok")


if __name__ == "__main__":
    main()
