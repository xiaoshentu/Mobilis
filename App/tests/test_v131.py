# -*- coding: utf-8 -*-
"""v1.85.0: ff-charges (QM charges into an itp: graph matching, symmetry averaging, scaling, integer total).

Independent checks on toluene: charges given in a shuffled atom order land on the right itp atoms; the three methyl
H, the ortho / meta ring H get one value each; the total is the nearest integer (or --total) with a uniform shift;
--scale multiplies; the written itp keeps every other line and comment; CM5 and ESP blocks of a Gaussian output are
read; CLI in English and Chinese."""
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
from mobility_tool import ffcharges as FC  # noqa: E402
from mobility_tool.mdsetup import read_itp  # noqa: E402

D = tempfile.mkdtemp()
# toluene: ring C1–C6, methyl C7 on C1, ring H8–H12 on C2..C6, methyl H13–H15
SYM = ["C"] * 7 + ["H"] * 8
ring = [(1.39 * np.cos(np.radians(60 * k)), 1.39 * np.sin(np.radians(60 * k)), 0.0) for k in range(6)]
X = list(ring) + [(2.90, 0.0, 0.0)]
for k in range(1, 6):
    X.append((2.47 * np.cos(np.radians(60 * k)), 2.47 * np.sin(np.radians(60 * k)), 0.0))
X += [(3.27, 1.03, 0.0), (3.27, -0.51, 0.89), (3.27, -0.51, -0.89)]
X = np.array(X)
BONDS = [(k, (k + 1) % 6) for k in range(6)] + [(0, 6)] + [(k, 6 + k) for k in range(1, 6)] + [(6, 12), (6, 13), (6, 14)]


def write_itp(path):
    L = ["; test toluene", "[ moleculetype ]", "TOL  3", "", "[ atoms ]"]
    for k, e in enumerate(SYM):
        L.append(f"{k + 1:6d}  {'ca' if e == 'C' else 'ha':>4s}  1  TOL  {e}{k + 1:<3d} {k + 1:4d}  0.000000  "
                 f"{12.011 if e == 'C' else 1.008:.3f}  ; atom {k + 1}")
    L += ["", "[ bonds ]"] + [f"{i + 1:5d} {j + 1:5d}  1" for i, j in BONDS] + ["", "; end"]
    open(path, "w").write("\n".join(L) + "\n")


def source(path, q):
    order = np.random.default_rng(4).permutation(len(SYM))
    with open(path, "w") as fh:
        fh.write(f"{len(SYM)}\ncharges\n")
        for k in order:
            fh.write(f"{SYM[k]} {X[k, 0]:.5f} {X[k, 1]:.5f} {X[k, 2]:.5f} {q[k]:.6f}\n")


def test_assign():
    itp = os.path.join(D, "tol.itp"); write_itp(itp)
    rng = np.random.default_rng(1)
    q = np.array([-0.05, -0.12, -0.11, -0.13, -0.11, -0.12, -0.20, 0.12, 0.13, 0.12, 0.13, 0.12, 0.07, 0.07, 0.07])
    qn = q + rng.normal(0, 0.01, len(q))                 # noise breaks the symmetry; total ≈ 0.08
    src = os.path.join(D, "q.xyz"); source(src, qn)
    sym, Xs, qs, lab, _ = FC.read_charge_source(src)
    assert lab == "table" and len(qs) == 15
    qi, info = FC.assign(read_itp(itp), sym, Xs, qs)
    for grp in ([12, 13, 14], [1, 5], [2, 4], [7, 11], [8, 10]):
        assert np.ptp(qi[grp]) < 1e-9, grp
    assert abs(qi.sum()) < 1e-9 and abs(qi[[12, 13, 14]].mean() - (qn[[12, 13, 14]].mean() + info["shift"])) < 1e-5
    q2, _ = FC.assign(read_itp(itp), sym, Xs, qs, symmetrize=False, scale=2.0, total=1.0)
    assert abs(q2.sum() - 1.0) < 1e-9
    assert abs((q2[0] - q2[3]) - 2 * (qn[0] - qn[3])) < 1e-5
    out = os.path.join(D, "tol_q.itp")
    FC.write_itp(itp, out, qi)
    new = read_itp(out)
    assert np.allclose([a["charge"] for a in new["atoms"]], qi, atol=1e-6)
    t_old, t_new = open(itp).read().splitlines(), open(out).read().splitlines()
    assert len(t_old) == len(t_new) and "; atom 7" in t_new[11] and t_new[-1] == "; end" and new["bonds"] == read_itp(itp)["bonds"]


def test_gaussian_blocks():
    txt = ("Entering Gaussian System\n SCF Done:  E(RB3LYP) = -1.0\n"
           " Hirshfeld charges, spin densities, dipoles, and CM5 charges using IRadAn=      4:\n"
           "              Q-H        S-H        Dx         Dy         Dz        Q-CM5\n"
           "     1  O   -0.300000   0.000000   0.0   0.0   0.0  -0.650000\n"
           "     2  H    0.150000   0.000000   0.0   0.0   0.0   0.325000\n"
           "     3  H    0.150000   0.000000   0.0   0.0   0.0   0.325000\n"
           "       Tot  0.0\n ESP charges:\n              1\n     1  O   -0.800000\n     2  H    0.400000\n"
           "     3  H    0.400000\n Sum of ESP charges =   0.00000\n")
    q, lab = FC._gaussian_charges(txt, "cm5")
    assert lab == "CM5" and np.allclose(q, [-0.65, 0.325, 0.325])
    q, lab = FC._gaussian_charges(txt, "auto")
    assert lab == "ESP" and np.allclose(q, [-0.8, 0.4, 0.4])


def test_cli():
    itp = os.path.join(D, "tol2.itp"); write_itp(itp)
    q = np.array([-0.05, -0.12, -0.11, -0.13, -0.11, -0.12, -0.20, 0.12, 0.13, 0.12, 0.13, 0.12, 0.07, 0.07, 0.07])
    src = os.path.join(D, "q2.xyz"); source(src, q)
    for lang in ("en", "zh"):
        out = os.path.join(D, f"o_{lang}.itp")
        r = subprocess.run([sys.executable, "-m", "mobility_tool", "ff-charges", "--itp", itp, "--charges", src,
                            "--scale", "1.1", "--out", out], cwd=ROOT, capture_output=True, text=True, encoding="utf-8",
                           env={**os.environ, "MOBILIS_LANG": lang}, timeout=120)
        assert r.returncode == 0, r.stdout + r.stderr
        assert abs(sum(a["charge"] for a in read_itp(out)["atoms"])) < 1e-6
        if lang == "zh":
            assert "等价原子" in r.stdout, r.stdout


def main():
    test_assign(); test_gaussian_blocks(); test_cli()
    print("test_v131 ok")


if __name__ == "__main__":
    main()
