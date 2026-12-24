# -*- coding: utf-8 -*-
"""v1.87.0: coarse-grained deposition (film-setup --cg), Tg-matched temperatures, cg-speedup, cg-backmap.

Independent checks: a CG film directory has the [ nonbond_params ] before the molecule includes, a charge-free mdp
with the CG time step, and film-run (dry) inserts whole CG molecules; T/Tg matching is a ratio; random walks with
known diffusion coefficients give the right D and their ratio; back-mapping CG beads made from known all-atom
conformers (random rotations and torsions) recovers the conformer and every atom position; the back-map directory
has a consistent topology; CLI in English and Chinese."""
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
from mobility_tool import cgfilm as CF  # noqa: E402
from mobility_tool import cgmap as CG  # noqa: E402
from mobility_tool import film as FM  # noqa: E402
from mobility_tool.morphology import read_gro, write_gro  # noqa: E402

D = tempfile.mkdtemp()


def biphenyl(phi_deg=40.0):
    """Biphenyl with torsion phi (atoms: ring 1 C1–C6, ring 2 C7–C12, then 10 H)."""
    ang = np.deg2rad(np.arange(6) * 60.0)
    ring = np.c_[1.40 * np.cos(ang), 1.40 * np.sin(ang), np.zeros(6)]
    r1 = ring.copy(); r1[:, 0] -= 1.40 + 0.74             # ring centred at x = −2.14, C1 at x = −0.74
    r2 = -ring.copy(); r2[:, 0] += 1.40 + 0.74            # ring centred at +2.14, C7 at x = +0.74
    p = np.deg2rad(phi_deg)
    Rx = np.array([[1, 0, 0], [0, np.cos(p), -np.sin(p)], [0, np.sin(p), np.cos(p)]])
    r2 = r2 @ Rx.T
    C = np.r_[r1, r2]
    H = []
    for ringX, centre, skip in ((r1, np.array([-2.14, 0, 0]), 0), (r2, np.array([2.14, 0, 0]), 0)):
        for k in range(6):
            if k == skip:
                continue
            v = ringX[k] - centre
            H.append(ringX[k] + 1.08 * v / np.linalg.norm(v))
    X = np.r_[C, np.array(H)]
    return ["C"] * 12 + ["H"] * 10, X


def aa_itp(path, name="BPH"):
    sym, _ = biphenyl()
    L = ["[ moleculetype ]", f"{name} 3", "", "[ atoms ]"]
    for k, s in enumerate(sym):
        L.append(f"{k + 1:5d} {'ca' if s == 'C' else 'ha'} 1 {name} {s}{k + 1} {k + 1} 0.0 "
                 f"{12.011 if s == 'C' else 1.008}")
    open(path, "w").write("[ atomtypes ]\nca 6 12.011 0.0 A 0.34 0.36\nha 1 1.008 0.0 A 0.26 0.07\n\n"
                          + "\n".join(L) + "\n")


def mapping():
    sym, X = biphenyl()
    beads = CG.auto_mapping(sym, X, 3)
    return CG.describe(sym, X, beads)


def test_cg_film():
    mp = mapping()
    assert len(mp["beads"]) == 6, len(mp["beads"])
    mpf = os.path.join(D, "bph_mapping.json"); CG.save_mapping(mpf, mp)
    bonds = [{"i": i, "j": j, "r0_nm": 0.3, "k_kJ_nm2": 5000.0, "bimodal": False} for i, j in mp["bonds"]]
    itp = os.path.join(D, "bph_cg.itp")
    CG.write_cg_itp(itp, mp, bonds, [], "BPHCG", 2.0)
    assert "BPHCG  3" in open(itp).read()
    nb = os.path.join(D, "nonbond_params.itp")
    open(nb, "w").write("[ nonbond_params ]\nT1 T1 1 0.45 2.5\n")
    out = os.path.join(D, "cgfilm")
    rec = FM.setup(out, (itp, mpf), [], n_total=12, box_xy=(4.0, 4.0), per_cycle=4, cycle_ps=200.0, T_sub=350.0,
                   cg=True, nonbond=nb, speedup=4.0)
    assert rec["cg"] and abs(rec["dt"] - 0.01) < 1e-12 and rec["speedup"] == 4.0
    top = open(os.path.join(out, "topol.top")).read()
    assert top.index("[ nonbond_params ]") < top.index("#include") and top.index("[ atomtypes ]") < top.index(
        "[ nonbond_params ]")
    dep = open(os.path.join(out, "deposit.mdp")).read()
    assert "dt = 0.01" in dep and "PME" not in dep and "constraints = none" in dep and "nsteps = 20000" in dep
    rec = FM.run(out, dry=True, max_cycles=2, echo=lambda *x: None)
    st = FM.read_state(os.path.join(out, "film_current.gro"))
    mols = [(rn, idx) for rn, idx in FM.molecules_of(st) if rn != "SUB"]
    assert len(mols) == 8 and all(len(idx) == 6 for _, idx in mols)
    assert FM.molecule_counts(st)[-1] == ["BPHCG", 8]
    # all-atom film directories are unchanged by the CG option
    aa = FM.setup(os.path.join(D, "aafilm"), (os.path.join(D, "bph_aa.itp"), os.path.join(D, "bph.xyz")), [],
                  n_total=4, box_xy=(4.0, 4.0))
    assert not aa["cg"] and aa["dt"] == 0.002
    assert "PME" in open(os.path.join(D, "aafilm", "deposit.mdp")).read()


def test_matched_T():
    assert abs(CF.matched_T(300, 400, 480) - 360) < 1e-9
    try:
        CF.matched_T(300, 0, 480)
        raise AssertionError
    except ValueError:
        pass


def walk_frames(path, Dif, n_mol=40, nf=60, dt=2.0, L=60.0, seed=0, nb=6):
    rng = np.random.default_rng(seed)
    C = rng.uniform(0, L, (n_mol, 3))
    offs = rng.normal(scale=1.5, size=(nb, 3))
    frames = []
    for k in range(nf):
        X = (C[:, None, :] + offs[None]) % L                 # wrapped like a gro (molecules may be split)
        frames.append({"names": [f"B{i + 1}" for i in range(nb)] * n_mol,
                       "resid": np.repeat(np.arange(1, n_mol + 1), nb), "resname": ["MOL"] * (n_mol * nb),
                       "X": X.reshape(-1, 3), "box": np.diag([L, L, L]), "title": f"walk t= {k * dt:.3f}"})
        C = C + rng.normal(scale=np.sqrt(2 * Dif * dt), size=C.shape)
    write_gro(path, frames)


def test_speedup():
    pa, pc = os.path.join(D, "aa_walk.gro"), os.path.join(D, "cg_walk.gro")
    walk_frames(pa, 0.02, seed=1)
    walk_frames(pc, 0.10, seed=2)
    res = CF.speedup(read_gro(pa), read_gro(pc), 6)
    assert abs(res["D_aa_A2_ps"] / 0.02 - 1) < 0.25, res["D_aa_A2_ps"]
    assert abs(res["D_cg_A2_ps"] / 0.10 - 1) < 0.25, res["D_cg_A2_ps"]
    assert 3.5 < res["speedup"] < 6.5, res["speedup"]


def rot(rng):
    q = rng.normal(size=4); q /= np.linalg.norm(q)
    a, b, c, d = q
    return np.array([[a * a + b * b - c * c - d * d, 2 * (b * c - a * d), 2 * (b * d + a * c)],
                     [2 * (b * c + a * d), a * a - b * b + c * c - d * d, 2 * (c * d - a * b)],
                     [2 * (b * d - a * c), 2 * (c * d + a * b), a * a - b * b - c * c + d * d]])


def test_backmap():
    mp = mapping()
    mpf = os.path.join(D, "bph_mapping.json"); CG.save_mapping(mpf, mp)
    itp = os.path.join(D, "bph_aa.itp")
    beads = [b["atoms"] for b in mp["beads"]]
    masses = CF._masses(mp)
    phis = [0.0, 40.0, 90.0]
    # library: one frame per conformer
    lib_p = os.path.join(D, "lib.gro")
    frames = []
    for phi in phis:
        sym, X = biphenyl(phi)
        frames.append({"names": [f"{s}{k + 1}" for k, s in enumerate(sym)], "resid": np.ones(22, int),
                       "resname": ["BPH"] * 22, "X": X + 20.0, "box": np.diag([40.0] * 3), "title": "lib"})
    write_gro(lib_p, frames)
    # CG film: substrate + 6 molecules with random conformers and orientations, spaced on a grid
    rng = np.random.default_rng(3)
    S = FM.substrate((4.0, 4.0))
    truth, Xcg, names, resid, resn = [], [S], ["C1"] * len(S), [1] * len(S), ["SUB"] * len(S)
    for m in range(6):
        k = int(rng.integers(3))
        _, X = biphenyl(phis[k])
        Y = (X - X.mean(0)) @ rot(rng).T + [8 + 12 * (m % 3), 10 + 18 * (m // 3), 12.0]
        truth.append((k, Y))
        Xcg.append(CG.cg_positions(Y[None], beads, masses)[0])
        names += [b["name"] for b in mp["beads"]]; resid += [m + 2] * 6; resn += ["BPHCG"] * 6
    cg = {"names": names, "resid": np.array(resid), "resname": resn, "X": np.concatenate(Xcg),
          "box": np.diag([40.0, 40.0, 80.0]), "title": "CG film"}
    sp = {"BPHCG": CF.species_entry("BPHCG", mpf, itp, None, [lib_p])}
    assert len(sp["BPHCG"]["lib"]) == 3
    # library frames are only approximately the beads (gro precision 0.01 Å): positions to 0.05 Å
    aa, rep = CF.backmap(cg, sp)
    assert rep["molecules"] == 6 and rep["rmsd_max_A"] < 0.05, rep
    from mobility_tool.morphology import split_residues
    mols = [idx for rn, idx in split_residues(aa) if rn == "BPHCG"]
    for (k, Y), idx in zip(truth, mols):
        assert np.abs(aa["X"][idx] - Y).max() < 0.08
    assert rep["clashing_molecules"] == 0
    # one geometry only (planar): a twisted molecule fits worse
    sp1 = {"BPHCG": CF.species_entry("BPHCG", mpf, itp, os.path.join(D, "bph.xyz"))}
    _, rep1 = CF.backmap(cg, sp1)
    assert rep1["rmsd_max_A"] > rep["rmsd_max_A"]
    out = os.path.join(D, "bm")
    CF.write_backmap_dir(out, aa, {"BPHCG": itp})
    top = open(os.path.join(out, "topol.top")).read()
    assert "BPH" in top.split("[ molecules ]")[1] and "SUB" in top.split("[ molecules ]")[1]
    assert "6" in top.split("[ molecules ]")[1].split("BPH")[1].split("\n")[0]
    g = read_gro(os.path.join(out, "backmap.gro"))[0]
    assert len(g["X"]) == len(S) + 6 * 22
    bm_itp = open(os.path.join(out, "BPH.itp")).read()
    assert " BPHCG " in bm_itp                     # residue names follow the film (film-run, theta use them)
    assert os.path.exists(os.path.join(out, "run_backmap.sh")) and "integrator = steep" in open(
        os.path.join(out, "em.mdp")).read()
    return mpf, itp, lib_p, cg


def test_cli():
    mpf, itp, lib_p, cg = test_backmap()
    film = os.path.join(D, "cg_film.gro"); write_gro(film, [cg])
    for lang in ("en", "zh"):
        env = {**os.environ, "MOBILIS_LANG": lang}
        out = os.path.join(D, f"bm_{lang}")
        r = subprocess.run([sys.executable, "-m", "mobility_tool", "cg-backmap", film, "--species",
                            f"BPHCG={mpf},{itp}", "--library", lib_p, "--out", out], cwd=ROOT, capture_output=True,
                           text=True, encoding="utf-8", env=env, timeout=300)
        assert r.returncode == 0, r.stdout + r.stderr
        rep = json.load(open(os.path.join(out, "backmap.json")))
        assert rep["molecules"] == 6
        r = subprocess.run([sys.executable, "-m", "mobility_tool", "cg-speedup", "--aa", os.path.join(D, "aa_walk.gro"),
                            "--cg", os.path.join(D, "cg_walk.gro"), "--mapping", mpf, "--out",
                            os.path.join(D, f"sp_{lang}")], cwd=ROOT, capture_output=True, text=True,
                           encoding="utf-8", env=env, timeout=300)
        assert r.returncode == 0, r.stdout + r.stderr
        assert json.load(open(os.path.join(D, f"sp_{lang}.json")))["speedup"] > 3
        r = subprocess.run([sys.executable, "-m", "mobility_tool", "film-setup", "--guest-itp", itp, "--guest-geom",
                            os.path.join(D, "bph.xyz"), "--n", "8", "--T-sub", "300", "--tg-exp", "400", "--tg-model",
                            "480", "--outdir", os.path.join(D, f"fs_{lang}")], cwd=ROOT, capture_output=True,
                           text=True, encoding="utf-8", env=env, timeout=300)
        assert r.returncode == 0, r.stdout + r.stderr
        assert abs(json.load(open(os.path.join(D, f"fs_{lang}", "film.json")))["T_sub"] - 360) < 1e-6
        if lang == "zh":
            assert "回映射" in r.stdout or "Tg" in r.stdout, r.stdout


def main():
    sym, X = biphenyl()
    with open(os.path.join(D, "bph.xyz"), "w") as fh:
        fh.write(f"{len(sym)}\nbiphenyl\n" + "".join(f"{s} {x:.6f} {y:.6f} {z:.6f}\n" for s, (x, y, z) in zip(sym, X)))
    aa_itp(os.path.join(D, "bph_aa.itp"))
    test_cg_film(); test_matched_T(); test_speedup(); test_cli()
    print("test_v134 ok")


if __name__ == "__main__":
    main()
