# -*- coding: utf-8 -*-
"""v2.6.0: isostructural substitution (cif-substitute, cifsubst.py). Only the new parts are tested.
(1) group library: formulas, bond lengths, number of torsions, xyz fragment with a dummy atom;
(2) molecule graph: acyclic cuts, ring systems, auto cut of the side group on the ring;
(3) cell parameters kept free by the space group (P-1: all six, P2₁/c: a, b, c, β);
(4) X–H normalization to neutron lengths;
(5) substitution in a P-1 crystal: Et → Et round trip keeps the volume (baseline correction), Et → Pr grows the
    cell by about the added volume, Et → C1 shrinks it; CIF written and read back with the new formula;
(6) molecule on an inversion centre: the symmetric group is replaced by symmetry, rigid motion frozen;
(7) command line end to end (--list, --groups, --group with two groups, JSON + CSV, Chinese messages)."""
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
TMP = Path(tempfile.mkdtemp())


def benzene():
    el, X = [], []
    for k in range(6):
        a = math.radians(60 * k)
        el.append("C"); X.append([1.39 * math.cos(a), 1.39 * math.sin(a), 0.0])
    for k in range(6):
        a = math.radians(60 * k)
        el.append("H"); X.append([2.47 * math.cos(a), 2.47 * math.sin(a), 0.0])
    return el, np.array(X)


def ethylbenzene(both=False):
    from mobility_tool import cifsubst as C
    el, X = benzene()
    g = C.build_group("C2")
    A, P1, P2 = X[0], X[1], X[2]
    ge, gx, _, _ = C.realize(g, A, P1, P2, C._unit(X[6] - X[0]), "C", [90.0])
    keep = [i for i in range(12) if i != 6 and not (both and i == 9)]
    el2 = [el[i] for i in keep] + ge
    X2 = np.vstack([X[keep], gx])
    if both:                                            # para ethyl by inversion through the ring centre
        el2 += ge
        X2 = np.vstack([X2, -gx])
    return el2, X2


def write_cif(path, el, X, cell, ops, centre):
    from mobility_tool.crystal import cell_matrix
    L = cell_matrix(*cell)
    F = (X - X.mean(0)) @ np.linalg.inv(L) + centre
    lines = ["data_test", *(f"_cell_length_{k} {v}" for k, v in zip("abc", cell[:3])),
             *(f"_cell_angle_{k} {v}" for k, v in zip(("alpha", "beta", "gamma"), cell[3:])),
             "loop_", "_symmetry_equiv_pos_as_xyz", *(f"'{o}'" for o in ops),
             "loop_", "_atom_site_label", "_atom_site_type_symbol", "_atom_site_fract_x", "_atom_site_fract_y",
             "_atom_site_fract_z"]
    for i, (e, f) in enumerate(zip(el, F)):
        lines.append(f"{e}{i + 1} {e} {f[0]:.6f} {f[1]:.6f} {f[2]:.6f}")
    Path(path).write_text("\n".join(lines) + "\n")


def packed_crystal(el, X):
    """loose P-1 cell relaxed with the same force field → a packed 'measured' parent (two molecules, one independent)."""
    from mobility_tool import cifsubst as C
    from mobility_tool.crystal import find_molecules, read_cif
    loose = TMP / "loose.cif"
    write_cif(loose, el, X, [9.0, 8.0, 13.0, 90.0, 100.0, 90.0], ["x,y,z", "-x,-y,-z"], np.array([0.27, 0.31, 0.24]))
    crys = read_cif(loose)
    mols = find_molecules(crys)
    C.normalize_h(mols)
    pm = C.ParentModel(crys, mols, 0)
    assert pm.energy(pm._vars0()) < 0                  # no clashes in the loose cell
    x = pm._vars0()
    for _ in range(3):
        x, e, _ = C.relax(pm, x, maxiter=150)
        crys = dict(crys)
        L, cell, ms, _ = pm.structure(x)
        crys2 = {**crys, "cell": cell, "lattice": L}
        mols = [{"symbols": list(s_), "cart": np.asarray(X_), "centroid": np.asarray(X_).mean(0)} for s_, X_ in ms]
        pm = C.ParentModel(crys2, mols, 0)
        x = pm._vars0()
    out = TMP / "etb.cif"
    ref = mols[0]
    write_cif(out, ref["symbols"], np.asarray(ref["cart"]), cell, ["x,y,z", "-x,-y,-z"],
              np.asarray(ref["cart"]).mean(0) @ np.linalg.inv(L))
    return out


def main():
    from mobility_tool import cifsubst as C
    from mobility_tool.crystal import find_molecules, read_cif
    # (1) groups
    A, P1, P2 = np.zeros(3), np.array([-1.4, 0, 0]), np.array([-2.1, 1.2, 0])
    Bd = C._unit(np.array([0.7, -1.2, 0.0]))
    for spec, f, nv in [("C1", "CH3", 1), ("C8", "C8H17", 7), ("4-Hep", "C7H15", 5), ("2EH", "C8H17", 6),
                        ("tBu", "C4H9", 1), ("Ph", "C6H5", 1), ("Cy6", "C6H11", 1), ("PhC2", "C8H9", 3),
                        ("ChxC2", "C8H15", 3)]:
        g = C.build_group(spec)
        el, X, bonds, nh = C.realize(g, A, P1, P2, Bd, "N", g.var_default)
        assert C.formula(el) == f and g.nvar == nv, (spec, C.formula(el), g.nvar)
        for i, j in bonds:
            d = np.linalg.norm((A if i < 0 else X[i]) - X[j])
            assert 1.0 < d < 1.6, (spec, i, j, d)
        assert abs(np.linalg.norm(X[0] - A) - (1.47 if "Ph" != spec else 1.44)) < 0.02, spec
        assert abs(C._unit(X[0] - A) @ Bd - 1) < 1e-9
    xyz = TMP / "frag.xyz"
    xyz.write_text("3\nCN fragment\nX 0 0 0\nC 1.47 0 0\nN 2.63 0 0\n")
    g = C.build_group(str(xyz))
    el, X, _, _ = C.realize(g, A, P1, P2, Bd, "C", [0.0])
    assert el == ["C", "N"] and abs(np.linalg.norm(X[0] - A) - 1.52) < 0.02
    try:
        C.build_group("C99")
        raise AssertionError("C99 accepted")
    except ValueError:
        pass
    # (2) graph
    el, X = ethylbenzene()
    cuts = C.candidate_cuts(el, X)
    auto = C.auto_cuts(el, X)
    assert len(auto) == 1 and el[auto[0][0]] == "C" and el[auto[0][1]] == "C", auto
    rings = C.ring_systems(C.bond_graph(el, X))
    assert len(rings) == 1 and len(rings[0]) == 6
    assert any(c[3] == 1 for c in cuts)               # methyl of the ethyl group also listed
    # (3) cell groups
    from mobility_tool.crystal import read_cif as _rc  # noqa: F401
    ops_p1 = [(np.eye(3).tolist(), [0, 0, 0]), ((-np.eye(3)).tolist(), [0, 0, 0])]
    assert C.free_cell_groups([10, 11, 12, 80, 95, 100], ops_p1) == [[0], [1], [2], [3], [4], [5]]
    R2 = np.diag([-1.0, 1.0, -1.0])
    ops_mono = ops_p1 + [(R2.tolist(), [0, 0.5, 0.5]), ((-R2).tolist(), [0, 0.5, 0.5])]
    assert C.free_cell_groups([10, 11, 12, 90, 105, 90], ops_mono) == [[0], [1], [2], [4]]
    # (4)+(5) P-1 crystal of ethylbenzene
    cif = packed_crystal(el, X)
    crys = read_cif(cif)
    mols = find_molecules(crys)
    assert len(mols) == 2
    short = [m for m in mols]
    hx = [i for i, e in enumerate(short[0]["symbols"]) if e == "H"]
    Xs = np.asarray(short[0]["cart"]).copy()
    j0 = [k for k in range(len(Xs)) if short[0]["symbols"][k] == "C" and np.linalg.norm(Xs[k] - Xs[hx[0]]) < 1.2][0]
    short[0]["cart"] = Xs.copy()
    short[0]["cart"][hx[0]] = Xs[j0] + (Xs[hx[0]] - Xs[j0]) * 0.95 / np.linalg.norm(Xs[hx[0]] - Xs[j0])
    assert C.normalize_h(short) >= 1
    assert abs(np.linalg.norm(short[0]["cart"][hx[0]] - Xs[j0]) - 1.083) < 1e-6
    logs = []
    rep = C.run(cif, "auto", ["C2", "C3", "C1"], outdir=TMP / "out", n_random=6, n_relax=3, keep=1, maxiter=60,
                log=logs.append)
    res = {r["group"]: r for r in rep["results"]}
    assert set(res) == {"C2", "C3", "C1"}
    assert "parent_model_dV_pct" in rep and rep["cell_groups"] == ["a", "b", "c", "α", "β", "γ"]
    assert abs(res["C2"]["dV_pct"]) < 6.0, res["C2"]["dV_pct"]
    assert res["C3"]["dV_pct"] > res["C2"]["dV_pct"] + 3, (res["C3"]["dV_pct"], res["C2"]["dV_pct"])
    assert res["C1"]["dV_pct"] < res["C2"]["dV_pct"] - 3, (res["C1"]["dV_pct"], res["C2"]["dV_pct"])
    assert res["C3"]["formula"] == "C9H12" and res["C1"]["formula"] == "C7H8"
    for r in res.values():
        assert r["confidence"] in ("high", "medium", "low") and Path(r["cif"]).exists() and Path(r["cif_model"]).exists()
    back = read_cif(res["C3"]["cif"])
    mb = find_molecules(back)
    assert len(mb) == 2 and all(C.formula(m["symbols"]) == "C9H12" for m in mb)
    # (6) molecule on an inversion centre
    el2, X2 = ethylbenzene(both=True)
    cif2 = TMP / "detb.cif"
    write_cif(cif2, el2, X2, [10.0, 8.0, 14.0, 90.0, 98.0, 90.0], ["x,y,z", "-x,-y,-z"], np.array([0.5, 0.5, 0.5]))
    crys2 = read_cif(cif2)
    mols2 = find_molecules(crys2)
    assert len(mols2) == 1
    sym2, Xm2 = mols2[0]["symbols"], np.asarray(mols2[0]["cart"])
    au = C.auto_cuts(sym2, Xm2)
    assert len(au) == 2
    m = C.SubstModel(crys2, mols2, 0, au[:1], C.build_group("C3"))
    assert len(m.prim) == 1 and len(m.images) == 1 and not m.relax_rigid
    assert C.formula(m.el) == "C12H18"
    el_m, Xm, _ = m._molecule(m._vars0())
    c = Xm.mean(0)
    d, _ = __import__("scipy.spatial", fromlist=["cKDTree"]).cKDTree(Xm).query(2 * c - Xm)
    assert d.max() < 1e-6                              # still centrosymmetric
    # (7) command line
    env = dict(os.environ, PYTHONPATH=ROOT)
    run = lambda *a: subprocess.run([sys.executable, "-m", "mobility_tool", *a], cwd=TMP, env=env,  # noqa: E731
                                    capture_output=True, text=True, timeout=600)
    p = run("cif-substitute", str(cif), "--list")
    assert p.returncode == 0 and "side groups that can be cut" in p.stdout and "--cut auto takes" in p.stdout, p.stderr
    p = run("cif-substitute", str(cif), "--groups")
    assert "4-Hep = sec:3,3" in p.stdout
    p = run("--lang", "zh", "cif-substitute", str(cif), "--group", "C2,Ph", "--seeds", "4", "--relax-seeds", "2",
            "--keep", "1", "--max-iter", "40", "--out", "cli", "--name", "etb")
    assert p.returncode == 0, p.stderr
    assert "母体晶体力场弛豫" in p.stdout and "可信度" in p.stdout and "下一步" in p.stdout, p.stdout
    j = json.loads((TMP / "cli" / "etb_cifsubst.json").read_text(encoding="utf-8"))
    assert [r["group"] for r in j["results"]] == ["C2", "Ph"]
    rows = (TMP / "cli" / "etb_cifsubst.csv").read_text(encoding="utf-8").strip().split("\n")
    assert len(rows) == 3 and rows[0].startswith("group,formula")
    assert (TMP / "cli" / "etb_Ph.cif").exists()
    print("test_v166 ok")


if __name__ == "__main__":
    main()
