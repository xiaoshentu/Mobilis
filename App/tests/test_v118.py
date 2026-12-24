# -*- coding: utf-8 -*-
"""v1.71.0: order (order parameters of the molecular axes in a film) and order-model (rate model of Scherer 2024).

Independent checks: a film of flat hexagonal molecules all lying in the xy plane gives S_z(normal) = 1 and
S(long) = −1/2; all standing with the long axis along z gives S(long) = 1, S_z(normal) = −1/2; randomly oriented
molecules give values near 0; trimming removes the requested layers; the depth profile of a film that is flat at the
bottom and standing at the top changes sign; --atoms restricts the axes to a subset. The rate model fitted to
values generated from known parameters recovers them, and a slower deposition (rate factor < 1) increases the
weight of standing molecules."""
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
sys.path.insert(0, HERE)
os.environ["PYTHONIOENCODING"] = "utf-8"  # _WINENV
os.environ.setdefault("MOBILIS_LANG", "en")
os.environ.setdefault("MPLBACKEND", "Agg")
TMP = Path(tempfile.mkdtemp())


def _run(args, lang="en", cwd=None):
    env = dict(os.environ, MOBILIS_LANG=lang, PYTHONIOENCODING="utf-8", MPLBACKEND="Agg")
    p = subprocess.run([sys.executable, "-m", "mobility_tool"] + args, cwd=cwd or ROOT, capture_output=True, text=True,
                       encoding="utf-8", env=env, timeout=600)
    return p

from mobility_tool import filmorder as FO  # noqa: E402
from mobility_tool.morphology import write_gro  # noqa: E402


def molecule():
    """Elongated flat molecule (naphthalene-like ring pair, 10 C + 8 H) in its own frame: long x, short y, normal z."""
    a = 1.4
    ring = np.array([[a * np.cos(t), a * np.sin(t), 0] for t in np.radians([30, 90, 150, 210, 270, 330])])
    C = np.unique(np.round(np.vstack([ring - [1.21, 0, 0], ring + [1.21, 0, 0]]), 3), axis=0)
    outer = np.linalg.norm(C[:, :2], axis=1) > 2.0                 # the eight C–H carbons
    u = C[outer] / np.linalg.norm(C[outer], axis=1, keepdims=True)
    H = C[outer] + 1.08 * u
    names = [f"C{k + 1}" for k in range(len(C))] + [f"H{k + 1}" for k in range(len(H))]
    return names, np.vstack([C, H])


def rot(axis, ang):
    axis = np.asarray(axis, float) / np.linalg.norm(axis)
    K = np.array([[0, -axis[2], axis[1]], [axis[2], 0, -axis[0]], [-axis[1], axis[0], 0]])
    return np.eye(3) + np.sin(ang) * K + (1 - np.cos(ang)) * K @ K


def film(path, orient, n=60, seed=1, z_split=None):
    rng = np.random.default_rng(seed)
    names, X0 = molecule()
    frame = {"names": [], "resid": [], "resname": [], "X": [], "box": np.diag([60.0, 60.0, 80.0]), "title": "test"}
    for i in range(n):
        z = 5 + 60 * i / n
        o = orient if z_split is None else (orient[0] if z < z_split else orient[1])
        if o == "flat":
            R = rot([0, 0, 1], rng.uniform(0, 2 * np.pi))
        elif o == "standing":                       # long axis along z, random rotation about it
            R = rot([0, 0, 1], rng.uniform(0, 2 * np.pi)) @ rot([0, 1, 0], np.pi / 2)
        else:
            q = rng.normal(size=4)
            q /= np.linalg.norm(q)
            w, x, y, zq = q
            R = np.array([[1 - 2 * (y * y + zq * zq), 2 * (x * y - zq * w), 2 * (x * zq + y * w)],
                          [2 * (x * y + zq * w), 1 - 2 * (x * x + zq * zq), 2 * (y * zq - x * w)],
                          [2 * (x * zq - y * w), 2 * (y * zq + x * w), 1 - 2 * (x * x + y * y)]])
        X = X0 @ R.T + [rng.uniform(5, 55), rng.uniform(5, 55), z]
        frame["names"] += names
        frame["resid"] += [i + 1] * len(names)
        frame["resname"] += ["NAP"] * len(names)
        frame["X"].append(X)
    frame["resid"] = np.array(frame["resid"])
    frame["X"] = np.vstack(frame["X"])
    write_gro(path, [frame])
    return path


def test_order():
    f = film(TMP / "flat.gro", "flat")
    r = FO.film_order(f)
    assert abs(r["S_normal"] - 1) < 1e-3 and abs(r["S_long"] + 0.5) < 1e-3, r
    assert r["normal_well_defined"]
    s = FO.film_order(film(TMP / "stand.gro", "standing"))
    assert abs(s["S_long"] - 1) < 1e-3 and abs(s["S_normal"] + 0.5) < 1e-3
    iso = FO.film_order(film(TMP / "iso.gro", "random", n=400, seed=3))
    assert abs(iso["S_long"]) < 0.08 and abs(iso["S_normal"]) < 0.08, iso
    t = FO.film_order(f, trim_bottom=1.0, trim_top=1.0)
    assert t["n_used"] < r["n_used"] and t["z_range_A"][0] >= r["z_range_A"][0] + 10 - 1e-6
    mix = FO.film_order(film(TMP / "mix.gro", ("flat", "standing"), n=100, z_split=35), nslab=4)
    p = mix["profile"]
    assert p[0]["S_normal"] > 0.9 and p[-1]["S_normal"] < -0.4
    sub = FO.film_order(f, atoms="1-6")              # one ring: still flat in the plane
    assert abs(sub["S_normal"] - 1) < 1e-3 and sub["atoms_used"] == 6
    print(f"order: flat S_z {r['S_normal']:+.3f}, standing S(long) {s['S_long']:+.3f}, random {iso['S_long']:+.3f}")


def test_rate_model():
    T = np.array([180, 200, 220, 240, 260, 280, 300.0])
    true = (0.25, -0.35, 2.0e4, 0.20)
    S = FO.rate_model(T, *true)
    fit = FO.fit_rate_model(T, S)
    assert abs(fit["S_f"] - 0.25) < 0.02 and abs(fit["S_u"] + 0.35) < 0.02 and abs(fit["dU_eV"] - 0.2) < 0.02, fit
    fx = FO.fit_rate_model(T, S, Sf=0.25, Su=-0.35)
    assert abs(fx["dU_eV"] - 0.2) < 1e-3 and abs(np.log(fx["A"] / 2e4)) < 0.05
    slow = float(FO.predict(fx, 220.0, 1e-3))
    assert slow < float(FO.predict(fx, 220.0))      # slower deposition → more standing (S towards S_u)
    print(f"rate model: ΔU = {fit['dU_eV']:.3f} eV, S(220 K) {float(FO.predict(fx, 220.0)):+.3f} → {slow:+.3f}")


def test_cli():
    f = film(TMP / "flat2.gro", "flat")
    p = _run(["order", str(f), "--trim-top", "0.5", "--T", "250", "--out", str(TMP / "o")])
    assert p.returncode == 0, p.stderr
    assert "S_z(normal)" in p.stdout and json.load(open(TMP / "o.json"))["T"] == 250
    tab = TMP / "ST.csv"
    T = [180, 200, 220, 240, 260, 280, 300]
    tab.write_text("T,S\n" + "".join(f"{t},{s}\n" for t, s in zip(T, FO.rate_model(np.array(T, float), 0.25, -0.35, 2e4, 0.2))))
    p = _run(["order-model", str(tab), "--T-pred", "250", "--rate-factor", "1e-3", "--out", str(TMP / "rm")])
    assert p.returncode == 0, p.stderr
    assert (TMP / "rm.png").exists() and "rate × 0.001" in p.stdout
    z = _run(["--lang", "zh", "order", str(f), "--out", str(TMP / "oz")])
    assert z.returncode == 0 and "长轴" in z.stdout, z.stdout + z.stderr
    print("order commands ok")


def main():
    test_order()
    test_rate_model()
    test_cli()


if __name__ == "__main__":
    main()
    print("test_v118 ok")
