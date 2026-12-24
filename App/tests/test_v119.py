# -*- coding: utf-8 -*-
"""v1.71.0: multipole (dipole / quadrupole in the molecular frame, Qπ) and film-dipoles.

Independent checks: the Buckingham quadrupole of a benzene-like Gaussian output (Cartesian second moments XX = YY
= −35, ZZ = −45 D·Å) is Θ_normal = −10 D·Å whatever the orientation of the molecule (the same output rotated so
that the ring lies in the xz plane gives the same value); Gaussian's traceless convention is 2/3 of it; the
quadrupole of point charges matches the analytic value of a linear quadrupole (+q, −2q, +q along the normal); the
origin shift removes the dependence on the origin for a polar molecule; molecular dipoles of a film of ±0.5 e pairs
1 Å apart are 2.4016 D with zero spread, and their mean z component follows the orientation."""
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

from mobility_tool import multipole as MP  # noqa: E402
from mobility_tool.morphology import write_gro  # noqa: E402


def benzene(plane="xy"):
    r, rh = 1.39, 2.47
    C = [[r * np.cos(t), r * np.sin(t), 0] for t in np.radians(range(0, 360, 60))]
    H = [[rh * np.cos(t), rh * np.sin(t), 0] for t in np.radians(range(0, 360, 60))]
    X = np.array(C + H)
    if plane == "xz":
        X = X[:, [0, 2, 1]]
    return ["C"] * 6 + ["H"] * 6, X


def gaussian_log(path, plane="xy", mu=(0, 0, 0)):
    sym, X = benzene(plane)
    Q = {"XX": -35.0, "YY": -35.0, "ZZ": -45.0}
    if plane == "xz":
        Q = {"XX": -35.0, "YY": -45.0, "ZZ": -35.0}
    z = {"C": 6, "H": 1}
    lines = [" Standard orientation:", " " + "-" * 60,
             " Center     Atomic      Atomic             Coordinates (Angstroms)",
             " Number     Number       Type             X           Y           Z", " " + "-" * 60]
    for k, (s, x) in enumerate(zip(sym, X)):
        lines.append(f" {k + 1:6d} {z[s]:10d} {0:11d} {x[0]:14.6f}{x[1]:12.6f}{x[2]:12.6f}")
    lines.append(" " + "-" * 60)
    tr = sum(Q.values()) / 3
    lines += [" Dipole moment (field-independent basis, Debye):",
              f"    X= {mu[0]:18.4f}    Y= {mu[1]:18.4f}    Z= {mu[2]:18.4f}  Tot= {np.linalg.norm(mu):18.4f}",
              " Quadrupole moment (field-independent basis, Debye-Ang):",
              f"   XX= {Q['XX']:18.4f}   YY= {Q['YY']:18.4f}   ZZ= {Q['ZZ']:18.4f}",
              f"   XY= {0:18.4f}   XZ= {0:18.4f}   YZ= {0:18.4f}",
              " Traceless Quadrupole moment (field-independent basis, Debye-Ang):",
              f"   XX= {Q['XX'] - tr:18.4f}   YY= {Q['YY'] - tr:18.4f}   ZZ= {Q['ZZ'] - tr:18.4f}",
              f"   XY= {0:18.4f}   XZ= {0:18.4f}   YZ= {0:18.4f}", " Normal termination of Gaussian 16"]
    Path(path).write_text("\n".join(lines) + "\n")
    return path


def test_quadrupole():
    a = MP.multipole_from_log(gaussian_log(TMP / "bz_xy.log"))
    b = MP.multipole_from_log(gaussian_log(TMP / "bz_xz.log", "xz"))
    for r in (a, b):
        assert abs(r["theta_normal_DA"] + 10) < 1e-6 and abs(r["theta_long_DA"] - 5) < 1e-6, r["theta_frame_DA"]
        assert abs(r["gaussian_traceless_normal_DA"] + 20 / 3) < 1e-6
        assert abs(r["theta_normal_au"] * MP.EA0_DA + 10) < 1e-9
    # linear quadrupole of point charges along the normal: Θ_zz = Σ q z² (1/2)(3 − 1)… = 2 q d² (e Å²)
    sym, X = benzene()
    q = np.zeros(12)
    Xq = np.vstack([X, [[0, 0, 1.0], [0, 0, 0], [0, 0, -1.0]]])
    sq = sym + ["X", "X", "X"]
    q = np.concatenate([q, [0.1, -0.2, 0.1]])
    mu, Qc, qt = MP.moments_from_charges(sq, Xq, q, origin=np.zeros(3))
    th = MP.buckingham(Qc)
    assert np.allclose(mu, 0) and abs(th[2, 2] - 2 * 0.1 * 1.0 * MP.E_A_TO_D) < 1e-9
    # polar molecule: shifting the origin of the second moment leaves the centre-of-mass quadrupole unchanged
    q2 = np.array([0.3, -0.3] + [0.0] * 10)
    mu0, Q0, _ = MP.moments_from_charges(sym, X, q2, origin=np.zeros(3))
    mu1, Q1, _ = MP.moments_from_charges(sym, X, q2, origin=np.array([2.0, -1.0, 0.5]))
    r0 = MP.analyse(sym, X, mu0, Q0, origin_used=np.zeros(3))
    r1 = MP.analyse(sym, X, mu1, Q1, origin_used=np.array([2.0, -1.0, 0.5]))
    assert np.allclose(r0["theta_DA"], r1["theta_DA"], atol=1e-9) and abs(r0["dipole_D"] - r1["dipole_D"]) < 1e-9
    print(f"multipole: Θ_normal {a['theta_normal_DA']:+.2f} D·Å ({a['theta_normal_au']:+.2f} e·a0²), rotated "
          f"{b['theta_normal_DA']:+.2f}")


def pair_film(path, n=40, up=True):
    frame = {"names": [], "resid": [], "resname": [], "X": [], "box": np.diag([40.0, 40.0, 40.0]), "title": "pairs"}
    rng = np.random.default_rng(2)
    for i in range(n):
        c = rng.uniform(5, 35, 3)
        d = np.array([0, 0, 0.5]) if up else rng.normal(size=3)
        d = 0.5 * d / np.linalg.norm(d)
        frame["names"] += ["NA", "CL"]
        frame["resid"] += [i + 1, i + 1]
        frame["resname"] += ["DIP", "DIP"]
        frame["X"].append(np.array([c + d, c - d]))
    frame["resid"] = np.array(frame["resid"])
    frame["X"] = np.vstack(frame["X"])
    write_gro(path, [frame])
    return path


def test_film_dipoles():
    ch = TMP / "q.txt"
    ch.write_text("0.5\n-0.5\n")
    r = MP.film_dipoles(pair_film(TMP / "up.gro"), ch)
    assert abs(r["mean_D"] - 0.5 * MP.E_A_TO_D) < 1e-3 and r["sd_D"] < 1e-3
    assert abs(r["net_dipole_per_molecule_z_D"] - 0.5 * MP.E_A_TO_D) < 1e-3
    r2 = MP.film_dipoles(pair_film(TMP / "rnd.gro", 200, up=False), ch)
    assert abs(r2["net_dipole_per_molecule_z_D"]) < 0.5
    bad = TMP / "q3.txt"
    bad.write_text("0.5\n-0.25\n-0.25\n")
    try:
        MP.film_dipoles(TMP / "up.gro", bad)
        raise AssertionError("charge count not checked")
    except ValueError:
        pass
    print(f"film-dipoles: {r['mean_D']:.4f} D, random film net z {r2['net_dipole_per_molecule_z_D']:+.3f} D")


def test_cli():
    p = _run(["multipole", str(TMP / "bz_xy.log"), "--out", str(TMP / "mp")])
    assert p.returncode == 0, p.stderr
    assert "Qπ" in p.stdout and json.load(open(TMP / "mp.json"))["theta_normal_DA"] < 0
    p = _run(["multipole", str(TMP / "bz_xy.log"), str(TMP / "bz_xz.log"), "--out", str(TMP / "mps")])
    assert p.returncode == 0, p.stderr
    assert len(list(csv.DictReader(open(TMP / "mps.csv")))) == 2 and (TMP / "bz_xz_multipole.json").exists()
    p = _run(["film-dipoles", str(TMP / "up.gro"), "--charges", str(TMP / "q.txt"), "--out", str(TMP / "fd")])
    assert p.returncode == 0, p.stderr
    assert (TMP / "fd.png").exists()
    z = _run(["--lang", "zh", "film-dipoles", str(TMP / "up.gro"), "--charges", str(TMP / "q.txt"),
              "--out", str(TMP / "fdz")])
    assert z.returncode == 0 and "偶极" in z.stdout, z.stdout + z.stderr
    print("multipole commands ok")


def main():
    test_quadrupole()
    test_film_dipoles()
    test_cli()


if __name__ == "__main__":
    main()
    print("test_v119 ok")
