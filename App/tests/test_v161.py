# -*- coding: utf-8 -*-
"""v2.1.0 (2): film-units (molecules split into hopping units: automatic split at sp³ carbons, Pipek–Mezey unit
orbitals within the frontier space, unit sites and pairs CSV for film-kmc), the quality check of the coupling
calibration (film-couplings), and the k-d tree path of C(r) for large films (same result as the dense path)."""
import csv
import json
import os
import subprocess
import sys
import tempfile

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
sys.path.insert(0, ROOT)
CASE = os.path.join(ROOT, "mobility_tool", "cases", "mcp")
REF = os.path.join(CASE, "reference")


def run(args, cwd, ok=True):
    r = subprocess.run([sys.executable, "-m", "mobility_tool"] + args, cwd=cwd, capture_output=True, text=True,
                       encoding="utf-8", env=dict(os.environ, MOBILIS_LANG="en", PYTHONPATH=ROOT,
                                                  PYTHONIOENCODING="utf-8", OPENBLAS_NUM_THREADS="2"), timeout=1200)
    if ok:
        assert r.returncode == 0, r.stdout[-2000:] + r.stderr[-2000:]
    return r


def units_auto():
    from mobility_tool import filmunits as FU
    from mobility_tool.bench import molecule_from_file
    sym, Y = molecule_from_file(os.path.join(HERE, "data", "TAPC_S0_B3LYP.xyz"))
    us = FU.auto_units(list(sym), np.asarray(Y))
    assert len(us) == 2 and sorted(i for u in us for i in u) == list(range(len(sym)))
    heavy = [sum(sym[i] != "H" for i in u) for u in us]
    assert min(heavy) >= 19, heavy
    n_atoms = [sum(1 for i in u if sym[i] == "N") for u in us]
    assert n_atoms == [1, 1]                                 # one triarylamine nitrogen per unit
    assert FU.parse_units("1-3;4-5", 5) == [[0, 1, 2], [3, 4]]
    try:
        FU.parse_units("1-3;3-5", 5)
        raise AssertionError("overlap accepted")
    except ValueError:
        pass
    # localization of a two-orbital space: symmetric and antisymmetric combinations of two unit orbitals
    S = np.eye(4)
    ao_unit = np.array([0, 0, 1, 1])
    a, b = np.array([1, 1, 0, 0]) / np.sqrt(2), np.array([0, 0, 1, 1]) / np.sqrt(2)
    C = np.stack([(a + b) / np.sqrt(2), (a - b) / np.sqrt(2)], 1)
    V, P = FU.localize(C, S, ao_unit, 2)
    assert np.allclose(np.diag(P), 1.0, atol=1e-6)
    e = np.array([-8.0, -8.1])
    H = V.T @ np.diag(e) @ V
    assert abs(abs(H[0, 1]) - 0.05) < 1e-6 and abs(H[0, 0] - H[1, 1]) < 1e-6


def mcp_units(d):
    from mobility_tool import filmexc as FE, filmunits as FU
    sp = FE.load_species(os.path.join(CASE, "mCP"))
    B = FU.bonds(sp["symbols"], sp["Y"])
    nidx = [i for i, x in enumerate(sp["symbols"]) if x == "N"]
    heavy = [i for i, x in enumerate(sp["symbols"]) if x != "H"]
    benz = min(FU._components([i for i in heavy if i not in nidx], B), key=len)   # the central benzene ring
    assert len(benz) == 6
    groups = FU._components([i for i in heavy if i not in benz], B)               # the two carbazoles
    assert len(groups) == 2
    lab = -np.ones(len(sp["symbols"]), int)
    groups = FU._components([i for i in heavy if i not in benz], B)
    for u, g in enumerate(sorted(groups, key=min)):
        lab[g] = u
    lab[benz] = 0
    for i, s in enumerate(sp["symbols"]):
        if s == "H":
            lab[i] = lab[int(np.argmax(B[i]))]
    spec = ";".join(",".join(f"{i + 1}" for i in np.where(lab == u)[0]) for u in range(lab.max() + 1))
    assert lab.max() == 1
    for src, dst in ((os.path.join(REF, "mcp_sd_sites.csv"), "s.csv"), (os.path.join(REF, "mcp_cpl_pairs.csv"), "p.csv")):
        rows = list(csv.DictReader(open(src, encoding="utf-8-sig")))
        last = max(int(r["frame"]) for r in rows)
        out = [dict(r, frame="0") for r in rows if int(r["frame"]) == last]
        w = csv.DictWriter(open(os.path.join(d, dst), "w", newline=""), fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(out)
    g = ["film-units", "--gro", os.path.join(CASE, "md", "mCP_bulk_frames.gro"), "--frames", "1", "--species",
         "mCP=" + os.path.join(CASE, "mCP"), "--sites", "s.csv", "--pairs", "p.csv", "--carriers", "hole",
         "--z-period", "box", "--quiet"]
    r = run(g + ["--units", "mCP=auto", "--out", "x"], d, ok=False)
    assert r.returncode != 0 and "only one unit" in r.stdout + r.stderr
    out = run(g + ["--units", "mCP=" + spec, "--out", "u"], d).stdout
    js = json.load(open(os.path.join(d, "u.json"), encoding="utf-8"))
    rep = js["report"]["mCP:hole"]
    assert rep["units"] == 2 and rep["population_mean"] > 0.8 and 0 <= rep["frac_localized"] <= 1
    sites = list(csv.DictReader(open(os.path.join(d, "u_sites.csv"), encoding="utf-8")))
    n_mol = len({r["mol"] for r in csv.DictReader(open(os.path.join(d, "s.csv"), encoding="utf-8-sig"))})
    assert len(sites) == 2 * n_mol and {r["unit"] for r in sites} == {"0", "1"}
    pairs = list(csv.DictReader(open(os.path.join(d, "u_pairs.csv"), encoding="utf-8")))
    par = {r["mol"]: r["parent_mol"] for r in sites}
    intra = [p for p in pairs if par[p["i"]] == par[p["j"]]]
    assert len(intra) == n_mol and all(abs(float(p["J_hole_meV"])) > 0 for p in intra)
    assert "unit network" in out or "one site" in out
    k = run(["film-kmc", "--sites", "u_sites.csv", "--pairs", "u_pairs.csv", "--lam", "0.09", "--lam-out", "0.02",
             "--carriers", "hole", "--out", "ku"], d).stdout
    rk = json.load(open(os.path.join(d, "ku.json"), encoding="utf-8"))["carriers"]["hole"][0]
    assert rk["sites"] == 2 * n_mol and rk["mu_inplane"] > 0
    run(g + ["--units", "mCP=" + spec, "--no-loc", "--out", "v"], d)
    s2 = list(csv.DictReader(open(os.path.join(d, "v_sites.csv"), encoding="utf-8")))
    assert any(abs(float(a["E_cation_eV"]) - float(b["E_cation_eV"])) > 1e-4 for a, b in zip(sites, s2))


def calib_advice():
    from mobility_tool import filmcoupling as FC
    rng = np.random.default_rng(1)
    x = rng.uniform(1, 10, 18) / 1000
    recs = [{"J_hole_eht": v, "J_hole": v, "J_electron_eht": v, "J_electron": v} for v in x]
    y_h = 1.6 * x * np.exp(rng.normal(0, 0.1, len(x)))
    y_e = 1.0 * x * np.exp(rng.normal(0, 0.1, len(x)))
    y_e[3] = x[3] * 25                                      # one pair dominates the electron fit
    ref = {k: (y_h[k], y_e[k]) for k in range(len(x))}
    cal = FC.calibrate([dict(r) for r in recs], ref, replace=False)
    ad = FC.calibration_advice(cal, recs, ref, 1)
    assert ad["hole"]["quality"] == "good" and not ad["hole"]["outliers"] and abs(ad["hole"]["k_median"] - 1.6) < 0.15
    e = ad["electron"]
    assert e["outliers"] and e["outliers"][0]["pair"] == 3 and "outliers" in e["advice"]
    assert e["R2_without_outliers"] > 0.9 and abs(e["k_without_outliers"] - 1.0) < 0.1
    few = {k: ref[k] for k in range(8)}
    y_bad = {k: (x[k] * rng.uniform(0.2, 5), x[k] * rng.uniform(0.2, 5)) for k in range(8)}
    cal2 = FC.calibrate([dict(r) for r in recs], y_bad, replace=False)
    ad2 = FC.calibration_advice(cal2, recs, y_bad, 1)
    assert "more" in ad2["hole"]["advice"]
    if ad2["hole"]["quality"] == "poor":
        assert "orbitals" in ad2["hole"]["advice"]
    assert few


def corr_tree():
    from mobility_tool import sitedisorder as SD
    rng = np.random.default_rng(0)
    n = 600
    L = 60.0
    recs = [{"frame": 0, "res": "A", "mol": i, "x": float(x), "y": float(y), "z": float(z), "cation": float(e)}
            for i, (x, y, z, e) in enumerate(zip(rng.uniform(0, L, n), rng.uniform(0, L, n), rng.uniform(0, 40, n),
                                                rng.normal(0, 0.05, n)))]
    box = [np.array([[L, 0, 0], [0, L, 0], [0, 0, 80.0]])]
    old = SD.TREE_MIN
    try:
        SD.TREE_MIN = 10 ** 9
        a = SD.spatial_correlation(recs, box, "cation", r_max=20.0, r_nn=6.0)
        SD.TREE_MIN = 10
        b = SD.spatial_correlation(recs, box, "cation", r_max=20.0, r_nn=6.0)
    finally:
        SD.TREE_MIN = old
    ca, cb = np.array(a["C"], float), np.array(b["C"], float)
    ok = np.isfinite(ca)
    assert np.allclose(ca[ok], cb[ok], atol=1e-10) and np.array_equal(np.array(a["counts"]), np.array(b["counts"]))


def main():
    units_auto()
    calib_advice()
    corr_tree()
    with tempfile.TemporaryDirectory() as d:
        mcp_units(d)
    print("test_v161 OK")


if __name__ == "__main__":
    main()
