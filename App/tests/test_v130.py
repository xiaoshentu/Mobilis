# -*- coding: utf-8 -*-
"""v1.82.0: torsion-gen / torsion-fit (relaxed scan input, scan reading, Fourier / RB fit, conformer statistics).

Independent checks: the dihedral of constructed geometries; a synthetic Gaussian scan log (orientation blocks, SCF
energies, 'Stationary point found') is read back with the right angles and energies; a known Fourier profile is
recovered exactly; the RB C0…C5 and function-9 terms reproduce the profile at random angles; QM − MM subtraction;
two equal minima share the population, an asymmetric pair follows the Boltzmann ratio; CLI in English and Chinese."""
import json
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
from mobility_tool import torsion as TO  # noqa: E402

D = tempfile.mkdtemp()


def geom(phi):
    """butane-like C4 with dihedral phi (deg)."""
    p = np.radians(phi)
    return np.array([[1.0, 0.0, -0.5], [0.0, 0.0, 0.0], [0.0, 0.0, 1.5], [np.cos(p), np.sin(p), 2.0]])


def test_dihedral():
    for phi in (-170, -60, 0, 45, 120, 179):
        assert abs(TO.dihedral(geom(phi), 0, 1, 2, 3) - phi) < 1e-9


def V_true(phi):
    x = np.radians(phi)
    return 6 + 4 * np.cos(x) - 3 * np.cos(2 * x) + 1.5 * np.cos(3 * x)


def write_log(path, angles, E_kj):
    L = [" Entering Gaussian System"]
    for phi, e in zip(angles, E_kj):
        X = geom(phi)
        for _ in range(2):          # intermediate optimization steps
            L += ["                          Input orientation:", " " + "-" * 60,
                  " Center     Atomic      Atomic             Coordinates (Angstroms)",
                  " Number     Number       Type             X           Y           Z", " " + "-" * 60]
            L += [f" {k + 1:6d} {6:10d} {0:11d} {x[0]:12.6f}{x[1]:12.6f}{x[2]:12.6f}" for k, x in enumerate(X)]
            L += [" " + "-" * 60, f" SCF Done:  E(RB3LYP) =  {-156.0 + e / TO.HARTREE_KJ:.10f}     A.U. after 10 cycles"]
        L += ["    -- Stationary point found."]
    open(path, "w").write("\n".join(L) + "\n")


def test_scan_and_fit():
    ang = np.arange(-180, 180, 15.0)
    p = os.path.join(D, "scan.log")
    write_log(p, ang, V_true(ang))
    phi, E = TO.read_gaussian_scan(p, (1, 2, 3, 4))
    assert np.allclose(TO.wrap(phi), TO.wrap(ang), atol=1e-6)
    Ek = (E - E.min()) * TO.HARTREE_KJ
    f = TO.fit(phi, Ek, 4)
    assert f["rms"] < 1e-5
    g = np.random.default_rng(2).uniform(-180, 180, 50)
    ref = V_true(g) - V_true(ang).min()
    assert np.allclose(TO.evaluate(f, g), ref, atol=1e-4)
    rb = TO.to_rb(f)
    psi = np.radians(g - 180)
    assert np.allclose(sum(c * np.cos(psi) ** m for m, c in enumerate(rb)), ref, atol=1e-4)
    pr = TO.to_proper(f)
    v9 = sum(k * (1 + np.cos(n * np.radians(g) - np.radians(d))) for n, d, k in pr)
    assert np.allclose(v9 - v9.mean(), ref - ref.mean(), atol=1e-4)


def test_conformers():
    f = {"c0": 0.0, "a": [0.0, -5.0], "b": [0.0, 0.0], "n_terms": 2, "asym": False}   # minima at 0 and ±180
    c = TO.conformers(f, 300.0)
    pops = sorted(m["population"] for m in c["minima"])
    assert len(c["minima"]) == 2 and abs(pops[0] - pops[1]) < 1e-6 and abs(c["barrier_kJ"] - 10.0) < 1e-3
    f2 = {"c0": 0.0, "a": [1.0, -6.0], "b": [0.0, 0.0], "n_terms": 2, "asym": False}  # 180 lower than 0 by 2 kJ
    c2 = TO.conformers(f2, 300.0)
    m = {round(abs(x["phi"])): x["population"] for x in c2["minima"]}
    assert m[180] > m[0] and 2.0 < m[180] / m[0] < 3.2      # ≈ exp(2/RT) = 2.23, basin widths differ slightly


def test_gen_and_cli():
    xyz = os.path.join(D, "m.xyz")
    X = geom(65.0)
    open(xyz, "w").write("4\nm\n" + "".join(f"C {x[0]:.6f} {x[1]:.6f} {x[2]:.6f}\n" for x in X))
    tab = os.path.join(D, "qm.csv"); mm = os.path.join(D, "mm.csv")
    ang = np.arange(-180, 180, 10.0)
    with open(tab, "w") as fh:
        fh.write("phi,E\n" + "".join(f"{a},{-156 + V_true(a) / TO.HARTREE_KJ:.10f}\n" for a in ang))
    with open(mm, "w") as fh:
        fh.write("phi,E\n" + "".join(f"{a},{2 * np.cos(np.radians(a)):.6f}\n" for a in ang))
    for lang in ("en", "zh"):
        env = {**os.environ, "MOBILIS_LANG": lang}
        out = os.path.join(D, f"s_{lang}.gjf")
        r = subprocess.run([sys.executable, "-m", "mobility_tool", "torsion-gen", xyz, "--atoms", "1,2,3,4", "--out", out],
                           cwd=ROOT, capture_output=True, text=True, encoding="utf-8", env=env, timeout=120)
        assert r.returncode == 0, r.stderr
        txt = open(out).read()
        assert "opt=modredundant" in txt and "D 1 2 3 4 S 35 10.0" in txt and "65.0" in r.stdout
        pre = os.path.join(D, f"f_{lang}")
        r = subprocess.run([sys.executable, "-m", "mobility_tool", "torsion-fit", "--qm", tab, "--mm", mm, "--atoms",
                            "1,2,3,4", "--out", pre], cwd=ROOT, capture_output=True, text=True, encoding="utf-8",
                           env=env, timeout=120)
        assert r.returncode == 0, r.stdout + r.stderr
        js = json.load(open(pre + ".json", encoding="utf-8"))
        assert abs(js["fit"]["a"][0] - 2.0) < 1e-4 and abs(js["fit"]["a"][1] + 3.0) < 1e-4    # 4 − 2 from the MM
        assert "     3  " in open(pre + ".itp").read() and os.path.exists(pre + ".png")
        if lang == "zh":
            assert "构象" in r.stdout, r.stdout


def main():
    test_dihedral(); test_scan_and_fit(); test_conformers(); test_gen_and_cli()
    print("test_v130 ok")


if __name__ == "__main__":
    main()
