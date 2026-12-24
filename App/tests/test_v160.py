# -*- coding: utf-8 -*-
"""v2.1.0 (1): distributed multipoles of the ions (site-disorder / film-sites --ion-multipoles RES:cation=FILE).
Energy of the ion's dipole and quadrupole changes in the permanent field (−Δμ·F − ⅓ΔΘ:∇F) against explicit point
charges that carry the same moments; an ion punch with the charges of the batch and no higher moments reproduces the
neutral-multipole result exactly; error messages (no neutral multipoles, wrong total charge, syntax)."""
import csv
import os
import subprocess
import sys
import tempfile

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
sys.path.insert(0, ROOT)
CASE = os.path.join(ROOT, "mobility_tool", "cases", "mcp")
BOHR = 0.52917721092
COUL = 14.399645


def physics():
    from mobility_tool import filmexc as FE
    rng = np.random.default_rng(3)
    src = rng.uniform(-12, 12, (300, 3))
    src = src[np.linalg.norm(src, axis=1) > 6]
    q = rng.normal(0, 0.3, len(src))
    x0 = np.zeros((1, 3))
    F, G = FE.env_field_and_gradient(x0, src, q)

    def phi(p):
        return float((q / np.linalg.norm(src - p, axis=1)).sum())
    # dipole μ as ±δ charges
    mu = np.array([0.03, -0.02, 0.05])
    d = 1e-3
    e_ch = (phi(mu / np.linalg.norm(mu) * d / 2) - phi(-mu / np.linalg.norm(mu) * d / 2)) * np.linalg.norm(mu) / d
    e_mp = -float(mu @ F[0])
    assert abs(e_ch - e_mp) < 1e-6 * max(1, abs(e_ch)), (e_ch, e_mp)
    # quadrupole of a neutral, dipole-free arrangement of charges
    pts = np.array([[0.05, 0, 0], [-0.05, 0, 0], [0, 0.04, 0.01], [0, -0.04, -0.01]])
    qq = np.array([0.4, 0.4, -0.4, -0.4])
    th = 0.5 * sum(c * (3 * np.outer(r, r) - r @ r * np.eye(3)) for c, r in zip(qq, pts))
    e_ch = sum(c * phi(r) for c, r in zip(qq, pts))
    e_mp = -float(np.einsum("ab,ab->", th, G[0])) / 3.0
    assert abs(e_ch - e_mp) < 2e-3 * abs(e_ch) + 1e-9, (e_ch, e_mp)


def write_punch(path, sym, X, q, mu=None):
    with open(path, "w") as fh:
        fh.write("! test\nUnits angstrom\n\n")
        for k, (s, x) in enumerate(zip(sym, X)):
            m = np.zeros(3) if mu is None else mu[k] / BOHR
            fh.write(f"{s}  {x[0]:.8f} {x[1]:.8f} {x[2]:.8f}  Rank 1\n  {q[k]:.8f}\n  {m[2]:.8f} {m[0]:.8f} {m[1]:.8f}\n\n")


def run(args, cwd, ok=True):
    r = subprocess.run([sys.executable, "-m", "mobility_tool"] + args, cwd=cwd, capture_output=True, text=True,
                       encoding="utf-8", env=dict(os.environ, MOBILIS_LANG="en", PYTHONPATH=ROOT,
                                                  PYTHONIOENCODING="utf-8", OPENBLAS_NUM_THREADS="1"), timeout=900)
    if ok:
        assert r.returncode == 0, r.stdout[-2000:] + r.stderr[-2000:]
    return r


def sites(path):
    return {(r["frame"], r["mol"]): (float(r["E_cation_eV"]), float(r["E_anion_eV"]))
            for r in csv.DictReader(open(path, encoding="utf-8-sig"))}


def cli(d):
    from mobility_tool import filmexc as FE
    sp = FE.load_species(os.path.join(CASE, "mCP"))
    sym, Y, q0 = sp["symbols"], np.asarray(sp["Y"]), np.asarray(sp["q0"])
    write_punch(os.path.join(d, "n.punch"), sym, Y, q0)
    write_punch(os.path.join(d, "c0.punch"), sym, Y, q0 + sp["dq"]["cation"])
    mu = np.zeros((len(sym), 3))
    mu[:6] = [0.0, 0.0, 0.08]                                  # a dipole change on the first ring atoms
    write_punch(os.path.join(d, "c1.punch"), sym, Y, q0 + sp["dq"]["cation"], mu)
    write_punch(os.path.join(d, "bad.punch"), sym, Y, q0)
    g = ["site-disorder", "--gro", os.path.join(CASE, "md", "mCP_bulk_frames.gro"), "--frames", "1", "--species",
         "mCP=" + os.path.join(CASE, "mCP"), "--mode", "static", "--radius", "15", "--quiet", "--multipoles",
         "mCP=n.punch"]
    run(g + ["--out", "a"], d)
    run(g + ["--ion-multipoles", "mCP:cation=c0.punch", "--out", "b"], d)
    out = run(g + ["--ion-multipoles", "mCP:cation=c1.punch", "--out", "c"], d).stdout
    A, B, C = sites(os.path.join(d, "a_sites.csv")), sites(os.path.join(d, "b_sites.csv")), sites(os.path.join(d, "c_sites.csv"))
    assert A.keys() == B.keys() == C.keys() and len(A) > 100
    assert max(abs(A[k][0] - B[k][0]) for k in A) < 2e-5
    dc = np.array([C[k][0] - A[k][0] for k in A])
    assert np.abs(dc).max() > 1e-3 and max(abs(A[k][1] - C[k][1]) for k in A) < 2e-5
    assert "cation multipoles" in out or "multipoles" in out
    r = run(g[:-2] + ["--ion-multipoles", "mCP:cation=c1.punch", "--out", "e"], d, ok=False)
    assert r.returncode != 0 and "neutral" in r.stdout + r.stderr and "Traceback" not in r.stderr
    r = run(g + ["--ion-multipoles", "mCP:cation=bad.punch", "--out", "e"], d, ok=False)
    assert r.returncode != 0 and "expected +1" in r.stdout + r.stderr
    r = run(g + ["--ion-multipoles", "mCP=c1.punch", "--out", "e"], d, ok=False)
    assert r.returncode != 0 and "RES:cation" in r.stdout + r.stderr


def main():
    physics()
    with tempfile.TemporaryDirectory() as d:
        cli(d)
    print("test_v160 OK")


if __name__ == "__main__":
    main()
