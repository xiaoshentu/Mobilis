# -*- coding: utf-8 -*-
"""v2.10.0: deposition protocol (grid insertion, two thermostats, seeds), per-molecule Thole refractive indices with
the tensor Clausius–Mossotti relation, mean ± standard deviation over seeds (order, gsp, refractive) and the
substrate-temperature scan dep-scan. Only the new parts are tested.

Independent checks: the grid sends new molecules to the emptiest columns; the two-thermostat mdp has OLD/NEW groups
and an annealed first cycle, and the index of a cycle marks exactly the new batch (grompp accepts both when GROMACS
is installed); per-molecule Thole tensors equal the existing Thole solver; the full calibration reproduces all three
principal values; Clausius–Mossotti gives the textbook n for an isotropic film and the right sign of Δn for films
of flat-lying and standing rods; the film density from the interior slab equals the constructed one; seeds give the
sample mean and standard deviation; dep-scan scales T by Tg, writes one job per film and array scripts, analyses
finished films and fits the rate model."""
import csv
import json
import math
import os
import shutil
import subprocess
import sys
import tempfile

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
sys.path.insert(0, ROOT)
sys.path.insert(0, HERE)
os.environ["PYTHONIOENCODING"] = "utf-8"
os.environ.setdefault("MOBILIS_LANG", "en")
os.environ.setdefault("MPLBACKEND", "Agg")
from mobility_tool import film as FM  # noqa: E402
from mobility_tool import filmoptics as FT  # noqa: E402
from mobility_tool import seedagg as SA  # noqa: E402
from mobility_tool import depscan as DS  # noqa: E402
from mobility_tool.morphology import write_gro  # noqa: E402
from test_v134 import aa_itp, biphenyl, mapping  # noqa: E402

D = tempfile.mkdtemp()


def cg_inputs():
    from mobility_tool import cgmap as CG
    mp = mapping()
    mpf = os.path.join(D, "bph_mapping.json")
    CG.save_mapping(mpf, mp)
    bonds = [{"i": i, "j": j, "r0_nm": 0.3, "k_kJ_nm2": 5000.0, "bimodal": False} for i, j in mp["bonds"]]
    itp = os.path.join(D, "bph_cg.itp")
    CG.write_cg_itp(itp, mp, bonds, [], "BPHCG", 2.0)
    nb = os.path.join(D, "nonbond_params.itp")
    open(nb, "w").write("[ nonbond_params ]\nT1 T1 1 0.45 2.5\n")
    return itp, mpf, nb


def run_cli(args, lang="en"):
    env = dict(os.environ, MOBILIS_LANG=lang, PYTHONPATH=ROOT)
    r = subprocess.run([sys.executable, "-m", "mobility_tool"] + [str(x) for x in args], cwd=D, env=env,
                       capture_output=True, text=True, encoding="utf-8")
    assert r.returncode == 0, r.stdout[-2000:] + r.stderr[-2000:]
    return r.stdout


# ------------------------------------------------------------------------------------------------ deposition
def test_protocol():
    itp, mpf, nb = cg_inputs()
    out = os.path.join(D, "seeds")
    recs, info = FM.setup_seeds(out, 3, seed=7, guest=(itp, mpf), hosts=[], n_total=12, box_xy=(4.0, 4.0),
                                per_cycle=4, cycle_ps=100.0, T_sub=250.0, T_mol=400.0, cg=True, nonbond=nb,
                                insert_mode="grid", grid=3, thermostats=2, new_cool_ps=60.0)
    assert info["seeds"] == [7, 8, 9] and info["dirs"] == ["seed_01", "seed_02", "seed_03"]
    assert [r["seed"] for r in recs] == [7, 8, 9] and all(r["insert"] == "grid" and r["thermostats"] == 2 for r in recs)
    dep = open(os.path.join(out, "seed_01", "deposit.mdp")).read()
    for ln in ("tc-grps = OLD NEW", "ref-t = 250 250", "annealing = no single", "annealing-npoints = 0 2",
               "annealing-time = 0 60", "annealing-temp = 400 250"):
        assert ln in dep, (ln, dep)
    first = open(os.path.join(out, "seed_01", "deposit_first.mdp")).read()
    assert "tc-grps = System" in first and "annealing = single" in first and "OLD" not in first
    assert "film-run seed_03" in open(os.path.join(out, "run_seeds.sh")).read()
    # one thermostat: unchanged single group
    r1 = FM.setup(os.path.join(D, "one"), (itp, mpf), [], n_total=8, cg=True, nonbond=nb)
    assert "tc-grps = System" in open(os.path.join(D, "one", "deposit.mdp")).read() and r1["insert"] == "random"
    assert not os.path.exists(os.path.join(D, "one", "deposit_first.mdp"))
    # dry cycles: index groups NEW = last batch, first cycle uses deposit_first.mdp
    d = os.path.join(out, "seed_01")
    FM.run(d, dry=True, max_cycles=2, echo=lambda *a: None)
    idx = open(os.path.join(d, "index.ndx")).read()
    grp = {}
    for blk in idx.split("[ ")[1:]:
        name, body = blk.split(" ]", 1)
        grp[name] = [int(x) for x in body.split()]
    nb_mol = 6                                                 # beads per CG biphenyl
    assert len(grp["NEW"]) == 4 * nb_mol and grp["NEW"][-1] == len(grp["System"])
    assert sorted(grp["OLD"] + grp["NEW"]) == grp["System"]
    gmx = shutil.which("gmx")
    if gmx:                                                    # GROMACS accepts the two-group thermostat + index
        for mdp, gro in (("deposit.mdp", "cyc0001_in.gro"), ("deposit_first.mdp", "cyc0000_in.gro")):
            st = FM.read_state(os.path.join(d, gro))
            rec = json.load(open(os.path.join(d, "film.json")))
            FM.write_top(d, st, {**dict(zip(rec["names"], rec["moltypes"])), "SUB": "SUB"})
            FM.write_index(d, st, 4 * nb_mol if mdp == "deposit.mdp" else 0)
            r = subprocess.run([gmx, "grompp", "-f", mdp, "-c", gro, "-p", "topol.top", "-n", "index.ndx", "-o",
                                "t.tpr", "-maxwarn", "5"], cwd=d, capture_output=True, text=True)
            assert r.returncode == 0, r.stderr[-1500:]
    print("protocol ok" + (" (grompp checked)" if gmx else ""))


def test_grid():
    rng = np.random.default_rng(3)
    sub = FM.substrate((3.0, 3.0))
    zs = float(sub[:, 2].max())
    X = [sub]
    names = ["SUB"] * len(sub)
    resid = [1] * len(sub)
    # a pile of molecules in column (0, 0) of a 3 × 3 grid, one in (1, 1)
    k = 1
    for cx, cy, n in ((5.0, 5.0, 6), (15.0, 15.0, 1)):
        for j in range(n):
            k += 1
            pts = np.array([[cx, cy, zs + 4 + 3 * j], [cx + 1, cy, zs + 4 + 3 * j]])
            X.append(pts)
            names += ["MOL", "MOL"]
            resid += [k, k]
    st = {"resname": names, "resid": resid, "names": ["A"] * len(names), "X": np.concatenate(X),
          "V": np.zeros((len(names), 3)), "box": np.diag([30.0, 30.0, 100.0])}
    cells, count = FM.grid_cells(st, 3, 9, rng)
    assert count[0, 0] == 12 and count[1, 1] == 2
    assert cells[-1] == (0, 0) and cells[-2] == (1, 1) and len(set(cells[:7])) == 7
    # insert puts each molecule above its column
    mol = {"name": "MOL", "X": np.array([[0.0, 0, 0], [1.0, 0, 0]]), "mass": np.array([1.0, 1.0]), "M": 2.0,
           "itp": {"atoms": [{"name": "A"}, {"name": "B"}]}}
    rec = {"insert": "grid", "grid": 3, "T_mol": 300.0, "v_dep_nm_ps": 0.1, "cg": True}
    n0 = len(st["X"])
    FM.insert(st, rec, [mol], [0, 0, 0], np.random.default_rng(3))
    new = st["X"][n0:].reshape(3, 2, 3).mean(1)
    cols = {(int(x // 10), int(y // 10)) for x, y in new[:, :2]}
    assert (0, 0) not in cols and (1, 1) not in cols, cols
    print("grid ok")


# ------------------------------------------------------------------------------------------------ Thole optics
def rod(n=6, d=1.4):
    """Linear chain of n carbons (strongly anisotropic, long axis x)."""
    return ["C"] * n, np.c_[np.arange(n) * d, np.zeros(n), np.zeros(n)]


def test_thole():
    from mobility_tool import polar as P
    sym, X = biphenyl()
    a = FT.atomic_alpha(sym)
    T1 = FT.molecular_tensors(X, a)[0]
    T2 = P.molecular_polarizability(sym, X)
    assert np.allclose(T1, T2, atol=1e-6 * np.abs(T2).max()), (T1, T2)
    target = FT.molecular_tensors(X, a * 1.3, 2.2)[0]          # a reference the model can reach: s 1.3, a 2.2
    w = np.linalg.eigvalsh(target)
    cal = FT.calibrate(sym, X, target, "full")
    assert np.allclose(cal["principal_model"], w, rtol=2e-3) and abs(cal["a"] - 2.2) < 0.02, cal
    cal_iso = FT.calibrate(sym, X, target, "iso")
    assert abs(cal_iso["iso_model"] - w.mean()) < 0.01
    err = lambda c: np.abs(np.array(c["principal_model"]) - w).max()  # noqa: E731
    assert err(cal) < 0.3 * err(cal_iso), (err(cal), err(cal_iso))
    # Clausius–Mossotti textbook value for an isotropic tensor
    N, al = 1.0e21, 60.0
    r = FT.indices_cm(np.eye(3) * al, N)
    K = 4 * math.pi / 3 * N * al * 1e-24
    assert abs(r["n_o"] - math.sqrt((1 + 2 * K) / (1 - K))) < 1e-12 and abs(r["birefringence"]) < 1e-12
    # dispersion factor of one oscillator
    f = FT.dispersion_factor(620.0, e0=4.0)
    assert abs(f - 1 / (1 - (1239.841984 / 620 / 4.0) ** 2)) < 1e-12
    print("thole ok")


def rod_film(path, orient, nx=5, nz=6, a=9.0, c=9.0, jitter=0.0, seed=0, zrand=False):
    """Film of rods on a grid: orient 'flat' (long axis in-plane) or 'up' (along z); molecule density 1/(a² c)."""
    rng = np.random.default_rng(seed)
    sym, Y = rod()
    Y = Y - Y.mean(0)
    names, resid, rn, Xs = [], [], [], []
    k = 0
    for i in range(nx):
        for j in range(nx):
            for l in range(nz):
                k += 1
                if orient == "flat":
                    phi = rng.uniform(0, 2 * np.pi)
                    R = np.array([[np.cos(phi), -np.sin(phi), 0], [np.sin(phi), np.cos(phi), 0], [0, 0, 1]])
                else:
                    R = np.array([[0, 0, 1], [0, 1, 0], [1, 0, 0]], float)
                z = 5 + (rng.uniform(0, nz * c) if zrand else (l + 0.5) * c)
                Z = Y @ R.T + [(i + 0.5) * a, (j + 0.5) * a, z] + rng.normal(0, jitter, 3)
                Xs.append(Z)
                names += [f"C{q + 1}" for q in range(len(sym))]
                resid += [k] * len(sym)
                rn += ["ROD"] * len(sym)
    write_gro(path, [{"names": names, "resid": resid, "resname": rn, "X": np.concatenate(Xs),
                      "box": np.diag([nx * a, nx * a, 5 + nz * c + 30])}])
    return 1.0 / (a * a * c * 1e-24)


def fake_polar(path, sym, X, alpha_bohr3):
    L = ["The raw cartesian tensor (atomic units):"] + [" ".join(f"{v:.6f}" for v in row) for row in alpha_bohr3]
    L += ["", "CARTESIAN COORDINATES (ANGSTROEM)", "---------------------------------"]
    L += [f"  {s}  {x:.6f}  {y:.6f}  {z:.6f}" for s, (x, y, z) in zip(sym, X)] + [""]
    open(path, "w").write("\n".join(L))


def test_refractive_thole():
    sym, X = rod()
    a0 = FT.molecular_tensors(X, FT.atomic_alpha(sym))[0] / FT.BOHR3_A3
    pol = os.path.join(D, "rod_polar.out")
    fake_polar(pol, sym, X, a0)
    N = rod_film(os.path.join(D, "flat.gro"), "flat")
    rod_film(os.path.join(D, "up.gro"), "up")
    res = {}
    for o in ("flat", "up"):
        run_cli(["refractive", "--polar", pol, "--film", os.path.join(D, f"{o}.gro"), "--thole", "--thole-fit", "iso",
                 "--trim", "1.0", "--out", os.path.join(D, f"r_{o}")])
        res[o] = json.load(open(os.path.join(D, f"r_{o}.json")))
    f, u = res["flat"], res["up"]
    assert f["birefringence"] < -0.01 and u["birefringence"] > 0.03, (f["birefringence"], u["birefringence"])
    # uniaxial rods: Δn ∝ S of the long axis, S = −1/2 (flat) and 1 (standing) → ratio −2
    assert abs(u["birefringence"] / f["birefringence"] + 2) < 0.2, (f["birefringence"], u["birefringence"])
    # number density of the interior slab: molecules at random heights (amorphous film)
    Nr = rod_film(os.path.join(D, "dens.gro"), "flat", nx=8, nz=12, zrand=True, seed=5)
    ft = FT.film_tensors(os.path.join(D, "dens.gro"), sym, FT.atomic_alpha(sym), trim_bottom=10, trim_top=10)
    assert abs(ft["N_cm-3"] / Nr - 1) < 0.1, (ft["N_cm-3"], Nr)
    assert abs(f["S_long_alpha"] + 0.5) < 1e-6 and abs(u["S_long_alpha"] - 1.0) < 1e-6
    assert np.sign(f["vuks_birefringence"]) == np.sign(f["birefringence"])
    # several films: mean ± sample standard deviation
    paths = []
    for s in range(3):
        p = os.path.join(D, f"flat_s{s}.gro")
        rod_film(p, "flat", jitter=0.4, seed=s)
        paths.append(p)
    run_cli(["refractive", "--polar", pol, "--film"] + paths + ["--thole", "--out", os.path.join(D, "r_multi")])
    m = json.load(open(os.path.join(D, "r_multi.json")))
    v = [x["birefringence"] for x in m["films"]]
    assert m["n_seeds"] == 3 and abs(m["birefringence"] - np.mean(v)) < 1e-12
    assert abs(m["birefringence_sd"] - np.std(v, ddof=1)) < 1e-12
    print("refractive --thole ok")


# ------------------------------------------------------------------------------------------------ seeds
def test_seeds():
    root = os.path.join(D, "agg")
    for k, o in enumerate(("flat", "flat", "up")):
        d = os.path.join(root, f"seed_{k + 1:02d}")
        os.makedirs(os.path.join(d, "backmap"))
        rod_film(os.path.join(d, "backmap", "relax.gro"), o)
    json.dump({"dirs": ["seed_01", "seed_02", "seed_03"]}, open(os.path.join(root, "seeds.json"), "w"))
    films, missing = SA.expand([root])
    assert len(films) == 3 and not missing and films[0][1].endswith(os.path.join("backmap", "relax.gro"))
    s = SA.stats([1.0, 2.0, 4.0])
    assert abs(s["mean"] - 7 / 3) < 1e-12 and abs(s["sd"] - np.std([1, 2, 4], ddof=1)) < 1e-12 and s["n"] == 3
    run_cli(["order", root, "--resname", "ROD"])
    r = json.load(open(os.path.join(root, "order.json")))
    assert r["n_seeds"] == 3
    vals = [x["S_normal"] for x in r["seeds"]]
    assert abs(r["S_normal"] - np.mean(vals)) < 1e-12 and r["S_normal_sd"] > 0.1
    out = run_cli(["order", root, "--resname", "ROD"], "zh")
    assert "均值 ± 标准差" in out, out
    print("seeds ok")


# ------------------------------------------------------------------------------------------------ dep-scan
def test_dep_scan():
    itp, mpf, nb = cg_inputs()
    aa = os.path.join(D, "BPH.itp")
    aa_itp(aa)
    sym, X = biphenyl()
    geo = os.path.join(D, "bph.xyz")
    open(geo, "w").write(f"{len(sym)}\n\n" + "".join(f"{s} {x:.5f} {y:.5f} {z:.5f}\n" for s, (x, y, z) in
                                                     zip(sym, X)))
    assert abs(DS.read_tg("100C") - 373.15) < 1e-9 and DS.read_tg("351") == 351.0
    tgj = os.path.join(D, "cg_tg.json")
    json.dump({"preferred": "r2", "methods": {"r2": {"Tg_K": 250.0}}}, open(tgj, "w"))
    cal = os.path.join(D, "cal.json")
    json.dump({"a": 10.0, "b": 0.8}, open(cal, "w"))
    assert DS.read_tg(tgj) == 250.0 and abs(DS.read_tg("400", cal) - 330.0) < 1e-9
    assert DS.temperatures("", 400.0) == [300.0, 320.0, 340.0, 360.0, 380.0]
    root = os.path.join(D, "scan")
    out = run_cli(["dep-scan", "setup", root, "--cg-itp", itp, "--mapping", mpf, "--nonbond", nb, "--aa-itp", aa,
                   "--aa-geom", geo, "--tg-aa", "400", "--tg-calib", cal, "--tg-cg", tgj, "--T-sub", "264,297,0.95Tg",
                   "--seeds", "2", "--n", "8", "--box", "4"])
    cfg = json.load(open(os.path.join(root, "scan.json")))
    assert cfg["tg_exp"] == 330.0 and [j["T_sub"] for j in cfg["jobs"]] == [264.0, 297.0, 314.0]
    assert all(abs(j["T_cg"] - round(j["T_sub"] * 250 / 330, 1)) < 1e-9 for j in cfg["jobs"])
    rec = json.load(open(os.path.join(root, "T264", "seed_02", "film.json")))
    assert rec["T_sub"] == 200.0 and rec["insert"] == "grid" and rec["thermostats"] == 2 and rec["cg"]
    jl = open(os.path.join(root, "jobs", "joblist.txt")).read().split()
    assert len(jl) == 6 and "#SBATCH --array=1-6" in open(os.path.join(root, "jobs", "submit_slurm.sh")).read()
    assert "--only T297/seed_01" in open(os.path.join(root, "jobs", "T297_seed_01.sh")).read()
    assert "6 coarse-grained films" in out
    # pretend the films are finished: flat at low T, standing at high T
    for j, o in zip(cfg["jobs"], ("flat", "flat", "up")):
        for s in ("seed_01", "seed_02"):
            d = os.path.join(root, j["tag"], s)
            r = json.load(open(os.path.join(d, "film.json")))
            r["status"] = "finished"
            json.dump(r, open(os.path.join(d, "film.json"), "w"))
            os.makedirs(os.path.join(d, "backmap"), exist_ok=True)
            write_flat = rod_film(os.path.join(d, "backmap", "relax.gro"), o, jitter=0.3,
                                  seed=hash((j["tag"], s)) % 1000)
            assert write_flat > 0
    cfg["name"] = "ROD"                                         # the synthetic films hold ROD residues
    cfg["aa_itp"] = ""
    json.dump(cfg, open(os.path.join(root, "scan.json"), "w"))
    run_cli(["dep-scan", "run", root, "--stages", "analyse"])
    st = run_cli(["dep-scan", "status", root], "zh")
    assert "已回映射" in st and "order" in st, st
    expf = os.path.join(D, "exp.csv")
    with open(expf, "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["T_sub_K", "S_z", "source"])
        w.writerow([280, 0.2, "test"])
    out = run_cli(["dep-scan", "report", root, "--exp", expf])
    rep = json.load(open(os.path.join(root, "depscan_report.json")))
    sz = [r["S_z"] for r in rep["rows"]]
    assert sz[0] > 0.3 and sz[1] > 0.3 and sz[2] < -0.3, sz
    assert all(r["S_z_sd"] is not None for r in rep["rows"])
    assert "rate_model" in rep or "rate_model_error" in rep
    c = rep["comparison"][0]
    assert c["quantity"] == "S_z" and abs(c["calc"] - np.interp(280, [264, 297], sz[:2])) < 1e-9
    assert os.path.isfile(os.path.join(root, "depscan_report.png")) and "Written:" in out
    print("dep-scan ok")


if __name__ == "__main__":
    test_protocol()
    test_grid()
    test_thole()
    test_refractive_thole()
    test_seeds()
    test_dep_scan()
    print("test_v169 ok")
