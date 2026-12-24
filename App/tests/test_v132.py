# -*- coding: utf-8 -*-
"""v1.85.0: cg-map / cg-bonded (CG mapping, mapped frames, Boltzmann-inversion bonded parameters).

Independent checks: biphenyl maps to one bead per ring (6 C + 5 H each) or three beads per ring; toluene's methyl
joins the ring bead; a mapping file must cover every atom once; mapped bead positions equal the ring centres of mass
of rotated, displaced copies; for synthetic CG frames with Gaussian bond lengths and angles of known width the
harmonic force constants are kT/var; the written itp has one [ bonds ] line per bead bond; CLI in English and
Chinese."""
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
from mobility_tool import cgmap as CG  # noqa: E402
from mobility_tool.mdsetup import MASS  # noqa: E402
from mobility_tool.morphology import read_gro, write_gro  # noqa: E402

D = tempfile.mkdtemp()


def biphenyl():
    """two coplanar rings, C1 and C7 bonded (1.49 Å), 10 H."""
    ring = np.array([[1.4 * np.cos(np.radians(60 * k)), 1.4 * np.sin(np.radians(60 * k)), 0.0] for k in range(6)])
    r1 = ring + [-1.4 - 0.745, 0, 0]          # atom 0 at x = −0.745
    r2 = -ring + [1.4 + 0.745, 0, 0]          # atom 6 at x = +0.745
    X = np.vstack([r1, r2])
    H = []
    for k in [1, 2, 3, 4, 5, 7, 8, 9, 10, 11]:
        c = X[:6].mean(0) if k < 6 else X[6:].mean(0)
        v = X[k] - c
        H.append(X[k] + 1.08 * v / np.linalg.norm(v))
    return ["C"] * 12 + ["H"] * 10, np.vstack([X, np.array(H)])


def test_auto_mapping():
    sym, X = biphenyl()
    b1 = CG.auto_mapping(sym, X, 1)
    assert len(b1) == 2 and all(sum(sym[i] == "C" for i in b) == 6 and sum(sym[i] == "H" for i in b) == 5 for b in b1)
    b3 = CG.auto_mapping(sym, X, 3)
    assert len(b3) == 6 and all(sum(sym[i] == "C" for i in b) == 2 for b in b3)
    mp = CG.describe(sym, X, b1)
    assert mp["bonds"] == [[0, 1]] and len(mp["types"]) == 1
    tol = ["C"] * 7 + ["H"] * 8
    T = [(1.39 * np.cos(np.radians(60 * k)), 1.39 * np.sin(np.radians(60 * k)), 0) for k in range(6)] + [(2.9, 0, 0)]
    T += [(2.47 * np.cos(np.radians(60 * k)), 2.47 * np.sin(np.radians(60 * k)), 0) for k in range(1, 6)]
    T += [(3.27, 1.03, 0), (3.27, -0.51, 0.89), (3.27, -0.51, -0.89)]
    bt = CG.auto_mapping(tol, np.array(T, float), 1)
    assert len(bt) == 1 and len(bt[0]) == 15
    p = os.path.join(D, "bad.map"); open(p, "w").write("A: 1-6\nB: 6-11\n")
    try:
        CG.read_mapping_file(p, 22)
        raise AssertionError
    except ValueError as e:
        assert "missing" in str(e)


def aa_frames(sym, X, n=27, seed=0):
    from scipy.spatial.transform import Rotation
    rng = np.random.default_rng(seed)
    Xs, names, resid, resn, centres = [], [], [], [], []
    rots = Rotation.random(n, random_state=seed).as_matrix()
    for k in range(n):
        c = np.array([k % 3, (k // 3) % 3, k // 9]) * 9.0 + 5
        Y = (X - X.mean(0)) @ rots[k].T + c
        Xs.append(Y); names += [f"{s}{i + 1}" for i, s in enumerate(sym)]
        resid += [k + 1] * len(sym); resn += ["BPH"] * len(sym)
    return [{"names": names, "resid": np.array(resid), "resname": resn, "X": np.vstack(Xs),
             "box": np.diag([27.0, 27.0, 27.0]), "title": "aa"}], Xs


def test_map_frames():
    sym, X = biphenyl()
    mp = CG.describe(sym, X, CG.auto_mapping(sym, X, 1))
    fr, Xs = aa_frames(sym, X)
    cg = CG.map_frames(fr, mp)
    m = np.array([MASS[s] for s in sym])
    for k in (0, 13, 26):
        for bi, b in enumerate(mp["beads"]):
            ref = (m[b["atoms"]][:, None] * Xs[k][b["atoms"]]).sum(0) / m[b["atoms"]].sum()
            assert np.allclose(cg[0]["X"][2 * k + bi], ref, atol=1e-6)


def synthetic_cg(path, n=400, r0=4.2, sd=0.15, th0=150.0, sdt=8.0, seed=3):
    rng = np.random.default_rng(seed)
    names, resid, resn, Xs = [], [], [], []
    for k in range(n):
        r1, r2 = rng.normal(r0, sd, 2)
        th = np.radians(rng.normal(th0, sdt))
        c = rng.uniform(5, 95, 3)
        A = c; B = c + [r1, 0, 0]; C = B + r2 * np.array([-np.cos(th), np.sin(th), 0])
        Xs += [A, B, C]; names += ["B1", "B2", "B3"]; resid += [k + 1] * 3; resn += ["CGM"] * 3
    write_gro(path, [{"names": names, "resid": np.array(resid), "resname": resn, "X": np.array(Xs),
                      "box": np.diag([100.0, 100.0, 100.0]), "title": "cg"}])
    mp = {"n_atoms": 3, "symbols": ["C"] * 3, "beads": [{"name": f"B{i + 1}", "atoms": [i], "mass": 72.0, "type": "T1",
                                                          "sigma_nm": 0.47} for i in range(3)],
          "bonds": [[0, 1], [1, 2]], "types": {"T1": "C1"}}
    return mp


def test_boltzmann_inversion():
    p = os.path.join(D, "syn.gro")
    mp = synthetic_cg(p)
    R, A = CG.bonded_distributions(read_gro(p), mp)
    bonds, angles = CG.boltzmann_inversion(R, A, 300.0)
    kT = CG.KB * 300.0
    for b in bonds:
        assert abs(b["r0_nm"] - 0.42) < 0.003 and abs(b["k_kJ_nm2"] / (kT / 0.015 ** 2) - 1) < 0.15
        assert not b["bimodal"]
    a = angles[0]
    assert abs(a["theta0_deg"] - 150) < 1.5 and abs(a["k_kJ_rad2"] / (kT / np.radians(8.0) ** 2) - 1) < 0.2
    itp = os.path.join(D, "syn.itp")
    CG.write_cg_itp(itp, mp, bonds, angles)
    txt = open(itp).read()
    sec = txt.split("[ bonds ]")[1].split("[ angles ]")[0]
    assert len([ln for ln in sec.splitlines() if ln.strip() and not ln.startswith(";")]) == 2


def test_cli():
    sym, X = biphenyl()
    xyz = os.path.join(D, "bph.xyz")
    open(xyz, "w").write(f"{len(sym)}\nbph\n" + "".join(f"{s} {x[0]:.5f} {x[1]:.5f} {x[2]:.5f}\n" for s, x in zip(sym, X)))
    fr, _ = aa_frames(sym, X, seed=5)
    g = os.path.join(D, "aa.gro"); write_gro(g, fr * 3)
    for lang in ("en", "zh"):
        env = {**os.environ, "MOBILIS_LANG": lang}
        pre = os.path.join(D, f"cg_{lang}")
        r = subprocess.run([sys.executable, "-m", "mobility_tool", "cg-map", xyz, "--gro", g, "--out", pre], cwd=ROOT,
                           capture_output=True, text=True, encoding="utf-8", env=env, timeout=300)
        assert r.returncode == 0, r.stdout + r.stderr
        r = subprocess.run([sys.executable, "-m", "mobility_tool", "cg-bonded", "--mapping", pre + "_mapping.json",
                            "--gro", pre + ".gro", "--out", pre], cwd=ROOT, capture_output=True, text=True,
                           encoding="utf-8", env=env, timeout=300)
        assert r.returncode == 0, r.stdout + r.stderr
        assert os.path.exists(pre + ".itp") and os.path.exists(pre + "_bonded.png")
        if lang == "zh":
            assert "珠子" in r.stdout or "玻尔兹曼" in r.stdout, r.stdout


def main():
    test_auto_mapping(); test_map_frames(); test_boltzmann_inversion(); test_cli()
    print("test_v132 ok")


if __name__ == "__main__":
    main()
