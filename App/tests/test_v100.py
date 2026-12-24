"""v1.62.0: amorphous bulk reference (bulk-setup, bulk-run), film-density, mdrun retry with fewer ranks when GROMACS
finds no domain decomposition (film-run and bulk-run)."""
import json
import os
import subprocess
import sys
import tempfile

import numpy as np

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, ROOT)
sys.path.insert(0, os.path.join(ROOT, "tests"))

from mobility_tool import bulk as BK  # noqa: E402
from mobility_tool import film as FM  # noqa: E402
from test_v65 import make_itp  # noqa: E402
from test_v67 import CIF  # noqa: E402

FAKE = [sys.executable, os.path.join(ROOT, "tests", "fake_gmx.py")]
ENV = dict(os.environ, PYTHONIOENCODING="utf-8", MOBILIS_LANG="en")


def cli(*a, env=ENV):
    return subprocess.run([sys.executable, "-m", "mobility_tool", *a], cwd=ROOT, env=env, capture_output=True, text=True)


def synthetic_film(path, a=0.25, z0=0.5, z1=5.5, hole=None):
    """SUB layer at z = 0.2 nm, then a simple cubic lattice of C (spacing a nm) from z0 to z1 in a 3 × 3 nm box."""
    L = 3.0
    rows = []
    for i, (x, y) in enumerate([(x, y) for x in np.arange(0, L, 0.3) for y in np.arange(0, L, 0.3)]):
        rows.append(("SUB", 1, "C1", x, y, 0.2))
    zs = 0.2
    k = 0
    for x in np.arange(0, L - 1e-9, a):
        for y in np.arange(0, L - 1e-9, a):
            for z in np.arange(zs + z0 + a / 2, zs + z1, a):
                if hole is not None and np.linalg.norm(np.array([x, y, z]) - hole[0]) < hole[1]:
                    continue
                rows.append(("FIL", 2 + k // 50, "C", x, y, z))
                k += 1
    with open(path, "w") as fh:
        fh.write(f"synthetic\n{len(rows)}\n")
        for n, (rn, rid, an, x, y, z) in enumerate(rows):
            fh.write(f"{rid % 100000:5d}{rn:<5s}{an:>5s}{(n + 1) % 100000:5d}{x:8.3f}{y:8.3f}{z:8.3f}\n")
        fh.write(f"{L:10.5f}{L:10.5f}{12.0:10.5f}\n")
    return 12.011 / BK.NA / (a * 1e-7) ** 3


def main():
    from mobility_tool.crystal import find_molecules, read_cif
    m0 = find_molecules(read_cif(CIF))[0]
    with tempfile.TemporaryDirectory() as d:
        itp = os.path.join(d, "PEN.itp")
        make_itp(itp, m0["symbols"], m0["cart"], np.arange(len(m0["symbols"])), name="PEN")
        xyz = os.path.join(d, "pen.xyz")
        open(xyz, "w").write(f"{len(m0['symbols'])}\npen\n" + "".join(
            f"{s} {x:.6f} {y:.6f} {z:.6f}\n" for s, (x, y, z) in zip(m0["symbols"], m0["cart"])))
        bd = os.path.join(d, "bulk")
        r = cli("bulk-setup", "--itp", itp, "--geom", xyz, "--n", "20", "--outdir", bd, "--seed", "3")
        assert r.returncode == 0, r.stderr
        for f in ("bulk_init.gro", "topol.top", "PEN.itp", "bulk.json", "run_bulk.bat", "run_bulk.sh") + tuple(
                f"{s}.mdp" for s in BK.STAGES):
            assert os.path.exists(os.path.join(bd, f)), f
        st = FM.read_state(os.path.join(bd, "bulk_init.gro"))
        assert len(st["X"]) == 20 * len(m0["symbols"]) and len(FM.molecules_of(st)) == 20
        L = st["box"][0, 0]
        rec = json.load(open(os.path.join(bd, "bulk.json")))
        mass = 20 * rec["M"][0]
        rho = mass / BK.NA / (L * 1e-8) ** 3
        grown = 1.05 ** round(np.log(0.3 / rho) / 3 / np.log(1.05)) if rho < 0.3 else 1.0
        assert 0.3 / 1.05 ** 3 * 0.999 <= rho <= 0.3 + 1e-3 or abs(rho * grown ** 3 - 0.3) < 1e-3, rho
        assert abs(rec["box0_nm"] * 10 - L) < 1e-3
        # no two molecules closer than 2 Å (periodic)
        from scipy.spatial import cKDTree
        mol = np.repeat(np.arange(20), len(m0["symbols"]))
        T = cKDTree(st["X"] % L, boxsize=L)
        for i, j in T.query_pairs(2.0):
            assert mol[i] == mol[j]
        top = open(os.path.join(bd, "topol.top")).read()
        assert "PEN" in top.split("[ molecules ]")[1] and " 20" in top.split("[ molecules ]")[1]
        comp = open(os.path.join(bd, "npt_comp.mdp")).read()
        ann = open(os.path.join(bd, "anneal.mdp")).read()
        assert "ref-p = 1000" in comp and "C-rescale" in comp and "DispCorr = EnerPres" in comp
        assert "annealing-temp = 600 300" in ann and "annealing-time = 0 3000" in ann
        assert open(os.path.join(bd, "run_bulk.bat"), "rb").read().count(b"\r\n") > 3
        # run with the fake gmx; domain decomposition fails above 4 ranks
        msgs = []
        os.environ["FAKE_GMX_DD"] = "4"
        try:
            rec = BK.run(bd, FAKE, nt=32, echo=msgs.append)
        finally:
            os.environ.pop("FAKE_GMX_DD", None)
        assert rec["status"] == "finished" and rec["done"] == list(BK.STAGES), rec["done"]
        assert abs(rec["density_g_cm3"] - 1.050) < 0.01 and rec["density_err_g_cm3"] < 0.01
        assert any("-ntmpi 4" in m for m in msgs) and not any("-ntmpi 2" in m for m in msgs), msgs
        assert sum("domain decomposition failed" in m for m in msgs) == 3, msgs        # 16, 8 fail once, then kept
        tab = rec["rho_T_cooling"]
        assert tab[0][0] < tab[-1][0] and tab[0][1] > tab[-1][1]
        # resumable: only the missing stage runs again
        os.remove(os.path.join(bd, "prod.gro"))
        msgs = []
        BK.run(bd, FAKE, nt=4, echo=msgs.append)
        assert [m for m in msgs if m.startswith("bulk-run:")] == ["bulk-run: prod"], msgs
        # film-density on a lattice of known density, with and without a hole
        f1 = os.path.join(d, "film.gro")
        ref = synthetic_film(f1)
        res = BK.film_density(f1)
        lo, hi = res["interior_nm"]
        tol = 0.25 / (hi - lo) + 0.01                         # one lattice plane more or less in the window
        assert abs(res["density_interior_g_cm3"] / ref - 1) < tol, (res["density_interior_g_cm3"], ref)
        assert res["void_fraction_0.4nm"] == 0.0 and abs(res["film_top_nm"] - 5.3) < 0.2
        mid = [p for p in res["profile"] if 1.5 < p[0] < 4.5]
        assert all(abs(p[1] / ref - 1) < 0.02 for p in mid), mid
        f2 = os.path.join(d, "film_hole.gro")
        synthetic_film(f2, hole=(np.array([1.5, 1.5, 3.2]), 1.0))
        res2 = BK.film_density(f2)
        assert res2["void_fraction_0.6nm"] > 0.0 and res2["density_interior_g_cm3"] < res["density_interior_g_cm3"]
        # v1.66.2: largest connected void (hole of radius 1 nm: (4/3)π(1 − 0.6 + grid)³ … (4/3)π·1³ nm³)
        assert res["largest_void_nm3"] == 0.0 and res["empty_columns_fraction"] == 0.0
        assert 0.1 < res2["largest_void_nm3"] < 4.2 and 0.3 < res2["largest_void_height_nm"] < 2.2, res2
        r2 = cli("film-density", f2)
        assert r2.returncode == 0 and ("1 nm³" in r2.stdout or "connected void" in r2.stdout), r2.stdout
        r = cli("film-density", f1, "--bulk", os.path.join(bd, "bulk.json"), "--out", os.path.join(d, "fd.json"))
        assert r.returncode == 0, r.stderr
        fd = json.load(open(os.path.join(d, "fd.json")))
        assert abs(fd["ratio_to_bulk"] - fd["density_interior_g_cm3"] / json.load(open(os.path.join(bd, "bulk.json")))[
            "density_g_cm3"]) < 1e-9
        # film-run keeps the rank count that worked
        fdir = os.path.join(d, "film_dd")
        FM.setup(fdir, (itp, xyz), [], 1.0, 8, (3.0, 3.0), 4, 10.0, final_ps=10.0)
        msgs = []
        os.environ["FAKE_GMX_DD"] = "8"
        try:
            FM.run(fdir, FAKE, nt=32, echo=msgs.append)
        finally:
            os.environ.pop("FAKE_GMX_DD", None)
        assert json.load(open(os.path.join(fdir, "film.json")))["status"] == "finished"
        assert sum("domain decomposition failed" in m for m in msgs) == 2, msgs          # 16 fails, 8 kept
    print("test_v100 ok")


if __name__ == "__main__":
    main()
