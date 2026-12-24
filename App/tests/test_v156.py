# -*- coding: utf-8 -*-
"""v1.98.4: (1) film-kmc --nondispersive: mobility of the non-dispersive limit, extrapolated from the raised
temperatures at which enough sites are effectively occupied (Lukyanov and Andrienko 2010; Mondal et al. 2021);
(2) distributed multipoles on flexible molecules: every atom's dipole / quadrupole follows its own local frame.
Only the new parts are tested."""
import json
import os
import subprocess
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
sys.path.insert(0, ROOT)
os.environ.setdefault("MPLBACKEND", "Agg")
_src = open(os.path.join(HERE, "test_film_network.py"), encoding="utf-8").read()
exec(_src[:_src.index("s_csv, p_csv = write_film")])               # write_film, TMP, K, FC, SN, A


def nondispersive():
    # weak disorder: every temperature is non-dispersive, so the fit reproduces the direct solution at 300 K
    s_csv, p_csv = write_film(str(TMP / "weak"), sigma=0.03, seed=3)
    net = K.build_network(K.read_sites(s_csv), FC.read_pairs_csv(p_csv), "hole")
    nd = K.nondispersive_extrapolation(net, 0.2, 0.0, [300.0], "marcus", 0.2)
    assert nd["ok"] and nd["T_fit"][0] == 300.0 and len(nd["T_fit"]) == 5, nd
    direct = K.zero_field_mobility(net, 0.2, 0.0, 300.0, "marcus", 0.2)["mu_inplane"]
    ex = nd["mu_inplane"]["mu_extrap"]["300"]
    assert abs(ex / direct - 1) < 0.1 and nd["mu_inplane"]["r2"] > 0.95, (ex, direct, nd["mu_inplane"])
    # strong disorder: low temperatures are left out, the fit starts above 300 K
    s_csv, p_csv = write_film(str(TMP / "strong"), sigma=0.07, seed=3)
    net = K.build_network(K.read_sites(s_csv), FC.read_pairs_csv(p_csv), "hole")
    nd = K.nondispersive_extrapolation(net, 0.2, 0.0, [300.0], "marcus", 0.2)
    assert nd["ok"] and nd["T_fit"][0] > 300.0 and min(nd["n_eff_fit"]) >= 20, nd
    scan = {x["T"]: x["n_eff_sites"] for x in nd["scan"]}
    assert scan[300.0] < 20 and all(scan[t] >= 20 for t in nd["T_fit"]), scan
    # no temperature qualifies
    nd = K.nondispersive_extrapolation(net, 0.2, 0.0, [300.0], "marcus", 0.2, n_min=1e9)
    assert nd["ok"] is False
    # command line, both languages
    for lang, word in (("en", "Non-dispersive extrapolation"), ("zh", "非色散区外推")):
        r = subprocess.run([sys.executable, "-m", "mobility_tool", "film-kmc", "--sites", s_csv, "--pairs", p_csv,
                            "--lam", "0.2", "--rate", "marcus", "--carriers", "hole", "--nondispersive",
                            "--temperatures", "250", "300", "--out", str(TMP / f"nd_{lang}")],
                           cwd=ROOT, capture_output=True, text=True, encoding="utf-8",
                           env=dict(os.environ, MOBILIS_LANG=lang, PYTHONIOENCODING="utf-8"))
        assert r.returncode == 0 and word in r.stdout, r.stdout[-1500:] + r.stderr[-1500:]
    js = json.load(open(str(TMP / "nd_en.json")))["carriers"]["hole"][0]["nondispersive"]
    assert js["ok"] and set(js["mu_inplane"]["mu_extrap"]) == {"250", "300"}, js


def local_frames():
    from mobility_tool.polar import _kabsch, local_rotations, local_sets
    rng = np.random.default_rng(0)
    # biphenyl-like: two rings joined by a bond; twist one ring by 60° about the bond
    ring = np.array([[1.39 * np.cos(a), 1.39 * np.sin(a), 0.0] for a in np.arange(6) * np.pi / 3])
    A_ = ring + [-1.39 - 0.745, 0, 0]
    B_ = ring + [1.39 + 0.745, 0, 0]
    Y = np.vstack([A_, B_])
    sym = ["C"] * 12
    sets = local_sets(sym, Y)
    assert all(len(s) >= 3 for s in sets)
    ang = np.pi / 3
    Rx = np.array([[1, 0, 0], [0, np.cos(ang), -np.sin(ang)], [0, np.sin(ang), np.cos(ang)]])
    X = Y.copy()
    X[6:] = Y[6:] @ Rx.T
    Rg = _kabsch(Y, Y @ Rx.T @ np.eye(3))
    R = local_rotations(Y, X, sets)
    far_a, far_b = 3, 9                      # atoms of each ring away from the bond
    assert np.allclose(R[far_a], np.eye(3), atol=1e-8)
    assert np.allclose(R[far_b], Rx.T, atol=1e-8)
    # rigid motion: all local frames equal the global best fit
    Q = np.linalg.qr(rng.standard_normal((3, 3)))[0]
    Q *= np.sign(np.linalg.det(Q))
    X2 = Y @ Q + 5.0
    R2 = local_rotations(Y, X2, sets)
    assert np.allclose(R2, _kabsch(Y, X2), atol=1e-10) and np.allclose(Rg, Rx.T, atol=1e-8)


def main():
    nondispersive()
    local_frames()
    print("test_v156 ok")


if __name__ == "__main__":
    main()
