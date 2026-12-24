# -*- coding: utf-8 -*-
"""v1.90.0: back-mapping with real force-field files, film drift in gsp.

Independent checks: [ defaults ] / [ atomtypes ] are taken from a top file without its #include lines; an itp
without atom types is refused unless --ff-top gives them; expand_frame scales the box and the film above the
substrate only; the directory has the soft-core start (intramolecular pairs kept), and the relaxation removes the
centre-of-mass motion of the film group (index FILM); gsp gives the same thickness and polarization for a film that
moves as a whole between frames as for the film at rest; gsp --charges takes RES=file.itp."""
import os
import subprocess
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
sys.path.insert(0, ROOT)
sys.path.insert(0, HERE)
os.environ["PYTHONIOENCODING"] = "utf-8"
os.environ.setdefault("MOBILIS_LANG", "en")
os.environ.setdefault("MPLBACKEND", "Agg")
import test_v134 as T  # noqa: E402
import test_v136 as T6  # noqa: E402
from mobility_tool import cgfilm as CF  # noqa: E402
from mobility_tool import surfpot as SP  # noqa: E402
from mobility_tool.morphology import write_gro  # noqa: E402

D = T.D


def test_ff_top_and_dirs():
    sym, X = T.biphenyl()
    with open(os.path.join(D, "bph.xyz"), "w") as fh:
        fh.write(f"{len(sym)}\nbiphenyl\n" + "".join(f"{s} {x:.6f} {y:.6f} {z:.6f}\n" for s, (x, y, z) in zip(sym, X)))
    T.aa_itp(os.path.join(D, "bph_aa.itp"))
    mpf, itp, lib_p, cg = T.test_backmap()
    # itp without [ atomtypes ] + a top that has them (and an #include line inside the section)
    txt = open(itp).read()
    bare = os.path.join(D, "bph_bare.itp")
    open(bare, "w").write(txt[txt.index("[ moleculetype ]"):])
    top = os.path.join(D, "topol_aa.top")
    open(top, "w").write("[ defaults ]\n1 2 yes 0.5 0.8333\n\n[ atomtypes ]\n#include \"x.itp\"\n"
                         "ca 6 12.011 0.0 A 0.34 0.36\nha 1 1.008 0.0 A 0.26 0.07\n\n#include \"bph.itp\"\n")
    ff = CF.ff_sections(top)
    assert "#include" not in ff and "[ defaults ]" in ff and "ca 6" in ff and "ha 1" in ff
    nodef = os.path.join(D, "nodef.top")
    open(nodef, "w").write("[ defaults ]\n1 2 yes 0.5 0.8333\n")
    try:
        CF.ff_sections(nodef)
        raise AssertionError("top without atomtypes accepted")
    except ValueError:
        pass
    sp = {"BPHCG": CF.species_entry("BPHCG", mpf, bare, None, [lib_p])}
    aa, rep = CF.backmap(cg, sp)
    try:
        CF.write_backmap_dir(os.path.join(D, "bm_noff"), aa, {"BPHCG": bare})
        raise AssertionError("undefined atom types accepted")
    except ValueError as e:
        assert "ff-top" in str(e)
    out = os.path.join(D, "bm_ff")
    CF.write_backmap_dir(out, aa, {"BPHCG": bare}, ff_top=top)
    topol = open(os.path.join(out, "topol.top")).read() + "".join(
        open(os.path.join(out, f)).read() for f in os.listdir(out) if f.endswith(".itp"))
    assert "ca 6" in topol and "[ defaults ]" in topol
    soft = open(os.path.join(out, "em_soft.mdp")).read()
    assert "couple-intramol = yes" in soft and "vdw-lambdas = 0.5" in soft and "coul-lambdas = 0.0" in soft
    relax = open(os.path.join(out, "relax.mdp")).read()
    assert "comm-mode = Linear" in relax and "comm-grps = FILM" in relax
    assert "comm-mode = None" in open(os.path.join(out, "em.mdp")).read()
    ndx = open(os.path.join(out, "index.ndx")).read()
    film_ids = [int(x) for x in ndx.split("[ FILM ]")[1].split()]
    sub_ids = [int(x) for x in ndx.split("[ SUB ]")[1].split("[")[0].split()]
    assert len(film_ids) == 6 * 22 and not set(film_ids) & set(sub_ids)
    sh = open(os.path.join(out, "run_backmap.sh")).read()
    assert sh.index("em_soft") < sh.index("em.mdp") < sh.index("relax.mdp")
    # expand_frame: lateral and z scaling above the substrate top, substrate z unchanged
    f = 1.05
    g = CF.expand_frame(aa, f)
    sub = np.array([r == "SUB" for r in aa["resname"]])
    z0 = aa["X"][sub, 2].max()
    assert np.allclose(g["X"][sub, 2], aa["X"][sub, 2])
    assert np.allclose(g["X"][~sub, 2] - z0, (aa["X"][~sub, 2] - z0) * f)
    assert np.allclose(g["X"][:, :2], aa["X"][:, :2] * f)
    assert abs(g["box"][0, 0] - aa["box"][0, 0] * f) < 1e-9 and g["box"][2, 2] >= g["X"][:, 2].max() + 20 - 1e-9
    return out


def test_gsp_drift():
    ch = {"DIP": np.array([-T6.Q, T6.Q])}
    rest = T6.film("up", nfr=3)
    moving = [dict(fr) for fr in rest]
    for k, fr in enumerate(moving):
        X = fr["X"].copy()
        X[np.array([r == "DIP" for r in fr["resname"]]), 2] += 25.0 * k        # the film moves up as a whole
        fr["X"] = X
    a = SP.analyse(rest, ch, dz=0.1, trim=8.0)
    b = SP.analyse(moving, ch, dz=0.1, trim=8.0)
    assert abs(a["thickness_nm"] - b["thickness_nm"]) < 1e-9, (a["thickness_nm"], b["thickness_nm"])
    assert abs(a["P_z_mC_m2"] / b["P_z_mC_m2"] - 1) < 1e-9
    assert abs(a["V_profile_bare_V"] / b["V_profile_bare_V"] - 1) < 1e-6
    assert a["interior_molecules_per_frame"] == b["interior_molecules_per_frame"]


def test_gsp_itp():
    itp = os.path.join(D, "dip.itp")
    open(itp, "w").write("[ moleculetype ]\nDIP 3\n\n[ atoms ]\n"
                         f"1 n1 1 DIP N1 1 {-T6.Q:.4f} 14.0\n2 p1 1 DIP P1 1 {T6.Q:.4f} 14.0\n")
    film = os.path.join(D, "dip_film.gro")
    write_gro(film, T6.film("up"))
    out = os.path.join(D, "gsp_itp")
    r = subprocess.run([sys.executable, "-m", "mobility_tool", "gsp", film, "--charges", f"DIP={itp}", "--trim", "8",
                        "--out", out], cwd=ROOT, capture_output=True, text=True, encoding="utf-8")
    assert r.returncode == 0, r.stdout + r.stderr
    import json
    res = json.load(open(out + ".json"))
    assert abs(res["dipole_order"] - 1) < 1e-6


def test_fit_atoms():
    from mobility_tool import orientation as OR
    from mobility_tool import refractive as RF
    rng = np.random.default_rng(5)
    core = np.array([[1.4 * np.cos(t), 1.4 * np.sin(t), 0.0] for t in np.arange(6) * np.pi / 3])
    ref = np.vstack([core, [[3.0, 0, 0], [4.4, 0.5, 0]]])               # a flexible tail of two atoms
    sym = ["C"] * 8
    alpha = np.diag([100.0, 200.0, 300.0])
    X, names, resid, resn, Rs = [], [], [], [], []
    for m in range(12):
        q = rng.normal(size=4); q /= np.linalg.norm(q)
        a, b, c, d = q
        R = np.array([[a*a+b*b-c*c-d*d, 2*(b*c-a*d), 2*(b*d+a*c)], [2*(b*c+a*d), a*a-b*b+c*c-d*d, 2*(c*d-a*b)],
                      [2*(b*d-a*c), 2*(c*d+a*b), a*a-b*b-c*c+d*d]])
        Y = ref.copy()
        Y[6:] += rng.normal(scale=2.5, size=(2, 3))                    # tail conformations differ strongly
        X.append(Y @ R.T + [10 + 15 * (m % 4), 10 + 15 * (m // 4), 20.0])
        Rs.append(R); names += [f"C{k + 1}" for k in range(8)]; resid += [m + 1] * 8; resn += ["FLX"] * 8
    film = os.path.join(D, "flex.gro")
    write_gro(film, [{"names": names, "resid": np.array(resid), "resname": resn, "X": np.concatenate(X),
                      "box": np.diag([70.0, 70.0, 60.0]), "title": "flexible"}])
    try:
        RF.film_tensor(film, sym, ref, alpha, "FLX")
        raise AssertionError("flexible tail fitted with all atoms")
    except ValueError as e:
        assert "--fit-atoms" in str(e)
    T, S, rmax, n = RF.film_tensor(film, sym, ref, alpha, "FLX", fit_atoms=list(range(6)))
    exact = np.mean([R @ alpha @ R.T for R in Rs], axis=0)
    assert rmax < 0.01 and np.abs(T - exact).max() < 0.3, (rmax, np.abs(T - exact).max())
    T2, _, _, _ = RF.film_tensor(film, sym, ref, alpha, "FLX", max_rmsd=50.0)    # accepted, but rotations are off
    assert np.abs(T2 - exact).max() > 1.0
    mu = np.array([0.0, 0.0, 1.0])
    r = OR.film_theta(film, sym, ref, mu, "FLX", fit_atoms=list(range(6)))
    cz2 = np.mean([(R @ mu)[2] ** 2 for R in Rs])
    assert abs(r["theta"] - (1 - cz2)) < 1e-3, (r["theta"], 1 - cz2)


def main():
    test_ff_top_and_dirs(); test_gsp_drift(); test_gsp_itp(); test_fit_atoms()
    print("test_v139 ok")


if __name__ == "__main__":
    main()
