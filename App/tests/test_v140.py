# -*- coding: utf-8 -*-
"""v1.96.0: ff-build (force field of one molecule from its optimized structure) and the quick species route
(batch folder with an optimized xyz and 'element x y z q' charge tables).

Independent checks on molecules with known chemistry built here (no external files):
benzene → 6 ca + 6 ha, 12 bonds with r0 equal to the geometry, 6 impropers, ring torsions n = 2 and the total ring
barrier shared over the paths; triphenylamine-like N(Ph)3 → nh with three soft N–aryl torsions reported; ethane →
c3/hc with three-fold torsions; charges neutral and symmetry-equivalent atoms equal; ESP table charges replace the
fast ones, matched by geometry; the itp is read back by the topology reader (elements from masses), and
load_species reads xyz + .chg tables (charge differences of the cation sum to +1); the monomer EHT cache keeps
translated copies and evicts least recently used entries within its byte limit."""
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
from mobility_tool import ffbuild as FB  # noqa: E402
from mobility_tool.mdsetup import read_itp  # noqa: E402

D = tempfile.mkdtemp()


def ring(center, normal_axis=2, r=1.39, rh=2.47, phase=0.0):
    c = np.asarray(center, float)
    C, H = [], []
    for k in range(6):
        t = phase + k * np.pi / 3
        v = np.array([np.cos(t), np.sin(t), 0.0])
        C.append(c + r * v)
        H.append(c + rh * v)
    return np.array(C), np.array(H)


def write_xyz(path, sym, X):
    with open(path, "w") as fh:
        fh.write(f"{len(sym)}\n\n" + "".join(f"{s} {x:.6f} {y:.6f} {z:.6f}\n" for s, (x, y, z) in zip(sym, X)))


def benzene():
    C, H = ring((0, 0, 0))
    return ["C"] * 6 + ["H"] * 6, np.vstack([C, H])


def ethane():
    X = [[0, 0, 0.765], [0, 0, -0.765]]
    sym = ["C", "C"]
    for z, s in ((0.765, 1), (-0.765, -1)):
        for k in range(3):
            t = k * 2 * np.pi / 3 + (0 if s > 0 else np.pi / 3)
            X.append([1.02 * np.cos(t), 1.02 * np.sin(t), z + s * 0.36])
            sym.append("H")
    return sym, np.array(X, float)


def triphenylamine():
    sym, X = ["N"], [[0.0, 0.0, 0.0]]
    for k in range(3):
        t = k * 2 * np.pi / 3
        u = np.array([np.cos(t), np.sin(t), 0.0])
        cen = u * (1.42 + 1.39)
        # ring in a plane containing u, twisted 40° about u
        w = np.cross(u, [0, 0, 1.0])
        tw = np.radians(40)
        e2 = np.cos(tw) * w + np.sin(tw) * np.array([0, 0, 1.0])
        for m in range(6):
            a = np.pi + m * np.pi / 3
            p = cen + 1.39 * (np.cos(a) * u + np.sin(a) * e2)
            sym.append("C")
            X.append(p)
        for m in range(1, 6):
            a = np.pi + m * np.pi / 3
            sym.append("H")
            X.append(cen + 2.47 * (np.cos(a) * u + np.sin(a) * e2))
    return sym, np.array(X, float)


def check_benzene():
    sym, X = benzene()
    per = FB.perceive(sym, X)
    assert per["types"] == ["ca"] * 6 + ["ha"] * 6, per["types"]
    t = FB.build_terms(sym, X, per)
    assert len(t["bonds"]) == 12 and len(t["impropers"]) == 6, (len(t["bonds"]), len(t["impropers"]))
    for i, j, b0, kb, c in t["bonds"]:
        assert abs(b0 * 10 - np.linalg.norm(X[i] - X[j])) < 1e-6
    cc = [d for d in t["dihedrals"] if sym[d[1]] == sym[d[2]] == "C"]
    assert all(d[6] == 2 and d[4] == 180.0 for d in cc)
    per_bond = {}
    for d in cc:
        key = tuple(sorted(d[1:3]))
        per_bond[key] = per_bond.get(key, 0.0) + d[5]
    assert all(abs(v - 14.5 * FB.KCAL) < 1e-6 for v in per_bond.values()), per_bond
    q = FB.gasteiger(sym, per)
    q = FB.symmetrize(sym, per, q)
    assert abs(q.sum()) < 1e-9 and np.ptp(q[:6]) < 1e-12 and q[6] > 0 > q[0]
    print("benzene: types, r0 from geometry, ring torsions and charges OK")


def check_ethane():
    sym, X = ethane()
    per = FB.perceive(sym, X)
    assert per["types"][:2] == ["c3", "c3"] and set(per["types"][2:]) == {"hc"}
    t = FB.build_terms(sym, X, per)
    assert len(t["dihedrals"]) == 9 and all(d[6] == 3 and d[4] == 0.0 for d in t["dihedrals"])
    assert not t["impropers"]
    print("ethane: sp3 types, nine three-fold torsions, no impropers OK")


def check_tpa_and_cli():
    sym, X = triphenylamine()
    xyz = os.path.join(D, "tpa.xyz")
    write_xyz(xyz, sym, X)
    r = subprocess.run([sys.executable, "-m", "mobility_tool", "ff-build", xyz, "--name", "TPA", "--out",
                        os.path.join(D, "ff")], cwd=ROOT, capture_output=True, text=True)
    assert r.returncode == 0, r.stderr
    assert "nh ×1" in r.stdout and "soft torsions" in r.stdout, r.stdout
    itp = read_itp(os.path.join(D, "ff", "TPA.itp"))
    assert itp["elements"] == sym and abs(itp["charge"]) < 1e-4 and len(itp["bonds"]) == 3 * 6 + 3 + 15
    import json
    info = json.load(open(os.path.join(D, "ff", "TPA_ffbuild.json")))
    assert sum(1 for t in info["torsions_to_fit"] if "nh" in t["types"]) == 3
    # ESP table replaces the fast charges (matched by geometry: written in reversed order)
    rng = np.random.default_rng(1)
    qt = rng.normal(0, 0.1, len(sym))
    qt -= qt.mean()
    chg = os.path.join(D, "tpa.chg")
    with open(chg, "w") as fh:
        for k in reversed(range(len(sym))):
            fh.write(f"{sym[k]} {X[k][0]:.6f} {X[k][1]:.6f} {X[k][2]:.6f} {qt[k]:.6f}\n")
    info2 = FB.build(xyz, "TPA2", chg, outdir=os.path.join(D, "ff2"), symmetrize_q=False)
    q2 = np.array([a["charge"] for a in read_itp(info2["itp"])["atoms"]])
    assert np.abs(q2 - qt).max() < 2e-6, np.abs(q2 - qt).max()
    print("N(Ph)3: nh type, 3 soft N–aryl torsions, itp read back, ESP table charges matched OK")
    return sym, X


def check_species(sym, X):
    from mobility_tool.filmexc import load_species
    folder = os.path.join(D, "TPA")
    os.makedirs(folder)
    write_xyz(os.path.join(folder, "TPA_01_S0_optfreq.xyz"), sym, X)
    rng = np.random.default_rng(2)
    q0 = rng.normal(0, 0.1, len(sym))
    q0 -= q0.mean()
    dq = np.zeros(len(sym))
    dq[0], dq[1:] = 0.4, 0.6 / (len(sym) - 1)
    for tag, q in (("17_S0_chelpg", q0), ("20_cation_chelpg", q0 + dq)):
        with open(os.path.join(folder, f"TPA_{tag}.chg"), "w") as fh:
            for s, x, v in zip(sym, X, q):
                fh.write(f"{s} {x[0]:.6f} {x[1]:.6f} {x[2]:.6f} {v:.6f}\n")
    sp = load_species(folder)
    assert np.abs(sp["q0"] - q0).max() < 2e-6
    assert abs(sp["dq"]["cation"].sum() - 1.0) < 1e-5 and abs(sp["dq"]["cation"][0] - 0.4) < 1e-5
    assert any("anion" in n for n in sp["notes"])           # anion falls back to the frontier-orbital Δq
    print("load_species: xyz reference + .chg tables (neutral and cation) OK")


def check_mono_cache():
    """Monomer EHT cache: translated copies hit, the byte limit evicts the least recently used entry only."""
    from mobility_tool import eht as E
    sym, X = benzene()
    E.clear_cache()
    old = E.MONO_CACHE_LIMIT
    try:
        a = E.monomer(sym, X)
        one = E._MONO_CACHE_BYTES[0]
        E.MONO_CACHE_LIMIT = int(2.5 * one)
        b = E.monomer(sym, X + 7.0)                      # translation: same entry
        assert len(E._MONO_CACHE) == 1 and np.allclose(a["C"], b["C"])
        Y = X.copy(); Y[0, 2] += 0.2
        Z = X.copy(); Z[1, 2] += 0.2
        E.monomer(sym, Y)
        E.monomer(sym, X)                                # X becomes most recent
        E.monomer(sym, Z)                                # evicts Y, keeps X
        keys = list(E._MONO_CACHE)
        assert len(keys) == 2 and E._MONO_CACHE_BYTES[0] <= E.MONO_CACHE_LIMIT
        assert E._geom_key(sym, X, 0) + ((),) in E._MONO_CACHE
    finally:
        E.MONO_CACHE_LIMIT = old
        E.clear_cache()
    print("EHT monomer cache: translation hit, LRU eviction within the byte limit OK")


def check_film_order(sym, X):
    """A film whose atom order differs from the reference (another input order for the DFT jobs): the film
    molecule is put into the reference order by the bond graph, so its coordinates match the reference atoms."""
    from mobility_tool.filmexc import map_film
    rng = np.random.default_rng(3)
    order = rng.permutation(len(sym))                    # film atom k = reference atom order[k]
    Xf = X[order] + 20.0
    names = [f"{sym[i]}{k + 1}" for k, i in enumerate(order)]
    frame = {"X": Xf, "names": names, "resname": ["TPA"] * len(sym), "resid": [1] * len(sym),
             "box": np.diag([60.0, 60.0, 60.0])}
    sp = {"name": "TPA", "symbols": list(sym), "Y": X}
    m = map_film(frame, {"TPA": sp})[0]
    # same geometry up to a graph automorphism: interatomic distance matrices agree
    D1 = np.linalg.norm(m["X"][:, None] - m["X"][None], axis=-1)
    D0 = np.linalg.norm(X[:, None] - X[None], axis=-1)
    assert np.abs(D1 - D0).max() < 1e-6 and any("bond graph" in n for n in sp["notes"])
    print("map_film: film atom order matched to the reference by the bond graph OK")


if __name__ == "__main__":
    check_mono_cache()
    check_benzene()
    check_ethane()
    s, x = check_tpa_and_cli()
    check_species(s, x)
    check_film_order(s, x)
    print("test_v140 OK")
