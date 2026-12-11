"""v1.64.2–1.64.3: film geometry "auto"; v1.64.3: stacking period from interface contacts (z-period auto) — the rigid reference is superposed only onto residues whose MD molecules match it
(flexible molecules such as TAPC clash with their neighbours otherwise); λ_out sanity warning; film-workflow uses auto."""
import os
import sys
import tempfile

import numpy as np

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, ROOT)
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from test_v74 import cli, film, write_xyz  # noqa: E402

from mobility_tool import cli as C  # noqa: E402
from mobility_tool import filmcoupling as FC  # noqa: E402
from mobility_tool import filmexc as FE  # noqa: E402
from mobility_tool import sitedisorder as SD  # noqa: E402
from mobility_tool.bench import acene  # noqa: E402
from mobility_tool.morphology import read_gro, write_gro  # noqa: E402


def test_choose_geometry():
    rep_in = {"A": [0.05, 0.1, 0.2], "B": [0.1, 2.0, 3.0, 4.0], "C": [0.1] * 19 + [0.9]}
    use, rep = FC.choose_geometry(rep_in, "auto")
    assert use == {"A", "C"} and rep["B"]["geometry"] == "md" and abs(rep["B"]["frac_above"] - 0.75) < 1e-12
    assert FC.choose_geometry(rep_in, "qm")[0] == {"A", "B", "C"}
    assert FC.choose_geometry(rep_in, "md")[0] == set()
    try:
        FC.choose_geometry(rep_in, "xyz")
        raise AssertionError("bad geometry accepted")
    except ValueError:
        pass


def test_film_auto():
    with tempfile.TemporaryDirectory() as d:
        hsym, hY = acene(2)
        gsym, gY = acene(3)
        hsym, hY, gsym, gY = list(hsym), np.asarray(hY, float), list(gsym), np.asarray(gY, float)
        write_xyz(os.path.join(d, "host.xyz"), hsym, hY)
        write_xyz(os.path.join(d, "guest.xyz"), gsym, gY)
        g = os.path.join(d, "f.gro")
        film(g, (hsym, hY), (gsym, gY), n=(4, 4, 3), a=9.0, guests=((0, 0, 0), (2, 2, 1), (1, 3, 2)), seed=3)
        frs = []
        rng = np.random.default_rng(1)
        for s in range(3):                         # guests distorted (flexible), hosts nearly rigid
            fr = read_gro(g)[0]
            X = fr["X"].copy()
            gst = np.array([r == "GST" for r in fr["resname"]])
            X[gst] += rng.normal(0, 0.8, (gst.sum(), 3))
            X[~gst] += rng.normal(0, 0.02, ((~gst).sum(), 3))
            fr["X"] = X
            frs.append(fr)
        write_gro(os.path.join(d, "traj.gro"), frs)
        sp = {"HST": FE.load_species(os.path.join(d, "host.xyz")), "GST": FE.load_species(os.path.join(d, "guest.xyz"))}
        info = {}
        recs, _ = SD.film_all_sites(frs, sp, None, 12.0, ("cation",), "static", geometry="auto", info=info)
        rep = info["geometry_report"]
        assert rep["HST"]["geometry"] == "qm" and rep["GST"]["geometry"] == "md", rep
        assert rep["GST"]["rmsd_median_A"] > 0.5 > rep["HST"]["rmsd_max_A"]
        # md for GST: its MD coordinates are used, so the auto result equals md for the guests' own geometry
        recs_md, _ = SD.film_all_sites(frs, sp, {"GST"}, 12.0, ("cation",), "static", geometry="md")
        assert len(recs_md) == 9
        cr, ci = FC.film_couplings(frs, sp, None, 4.0, "auto")
        assert ci["geometry_report"]["GST"]["geometry"] == "md" and cr
        assert all(np.isfinite(r["J_hole"]) for r in cr)
        # command line (both languages): report printed, defaults are auto
        sps = ["--species", f"HST={d}/host.xyz", f"GST={d}/guest.xyz"]
        t = os.path.join(d, "traj.gro")
        out = cli("site-disorder", "--gro", t, *sps, "--mode", "static", "--radius", "12", "--quiet", "--out",
                  os.path.join(d, "sd"))
        assert ("→ geometry md" in out or "→ 几何 md" in out) and ("→ geometry qm" in out or "→ 几何 qm" in out), out
        out = cli("film-couplings", "--gro", t, *sps, "--quiet", "--out", os.path.join(d, "fc"))
        assert "→ geometry md" in out or "→ 几何 md" in out, out
        # λ_out sanity warning in film-kmc
        out = cli("film-kmc", "--sites", os.path.join(d, "sd_sites.csv"), "--pairs", os.path.join(d, "fc_pairs.csv"),
                  "--lam", "0.2", "--lam-out", "5", "--carriers", "hole", "--gas", "HST:IP=6.0,EA=1.0", "GST:IP=5.8,EA=1.2",
                  "--out", os.path.join(d, "km"))
        assert "λ_out" in out and ("σ_dyn" in out), out
        assert "unreasonable" in out or "不合理" in out, out
        # film-workflow writes --geometry auto
        cli("film-workflow", "--gro", t, *sps, "--outdir", d)
        bat = open(os.path.join(d, "run_film.bat"), encoding="gbk").read()
        assert "--geometry auto" in bat and "--geometry qm" not in bat


def test_auto_z_period():
    """Stacking period from interface contacts: a lattice slab of n_z layers stacks at n_z·a without clashes;
    the report gives the contacts across the interface and across a plane inside."""
    import io
    from contextlib import redirect_stdout
    with tempfile.TemporaryDirectory() as d:
        s, Y = acene(2)
        s, Y = list(s), np.asarray(Y, float)
        write_xyz(os.path.join(d, "nap.xyz"), s, Y)
        film(os.path.join(d, "lat.gro"), (s, Y), (s, Y), n=(4, 4, 6), a=7.5, guests=(), seed=2)
        fr = read_gro(os.path.join(d, "lat.gro"))[0]
        mols = FE.map_film(fr, {"HST": FE.load_species(os.path.join(d, "nap.xyz"))})
        rep = {}
        keep, box = FE.z_setup(mols, fr["box"], "auto", 0.0, rep)
        assert rep["method"] == "contacts" and abs(rep["L_A"] - 45.0) < 1.0, rep
        assert rep["dmin_interface_A"] >= FE.Z_CLASH and rep["n_interface"] >= rep["n_bulk_plane"], rep
        assert abs(box[3][2] - rep["L_A"]) < 1e-12 and len(keep) == 96
    buf = io.StringIO()
    with redirect_stdout(buf):
        C._print_z_auto([{"method": "contacts", "L_A": 50.0, "n_interface": 2, "n_bulk_plane": 85,
                          "dmin_interface_A": 2.9}])
    o = buf.getvalue()
    assert ("2.0 / 85.0" in o) and ("70%" in o), o


def test_texts():
    assert C.LAMBDA_OUT_MAX == 1.0 and C.TOF_FAIL and C.GEOM_MEDIAN


if __name__ == "__main__":
    test_choose_geometry()
    test_film_auto()
    test_auto_z_period()
    test_texts()
    print("test_v105 ok")
