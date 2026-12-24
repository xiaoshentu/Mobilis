"""v1.48.0: energetic disorder of films (site-disorder): polarizable site energies of all molecules, σ static /
dynamic, spatial correlation C(r), σ of neighbour energy differences."""
import json
import os
import sys
import tempfile

import numpy as np

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, ROOT)
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from test_v74 import cli, film, write_xyz  # noqa: E402

from mobility_tool import filmexc as FE  # noqa: E402
from mobility_tool import sitedisorder as SD  # noqa: E402
from mobility_tool.bench import acene  # noqa: E402
from mobility_tool.morphology import read_gro, write_gro  # noqa: E402


def lattice(n=10, a=8.0):
    P = a * np.array([[i, j, k] for i in range(n) for j in range(n) for k in range(4)], float)
    return P, np.diag([n * a, n * a, 4 * a + 30.0])


def main():
    rng = np.random.default_rng(3)
    P, box = lattice()
    # ---- uncorrelated sites: C(r > 0) ≈ 0, σ_ΔE ≈ √2 σ
    v = rng.normal(0, 0.08, len(P))
    recs = [{"frame": 0, "res": "A", "mol": i, "x": p[0], "y": p[1], "z": p[2], "cation": float(e)}
            for i, (p, e) in enumerate(zip(P, v))]
    c = SD.spatial_correlation(recs, [box], "cation", r_max=30, dr=1.0, r_nn=8.5)
    assert abs(c["C_nn"]) < 0.1, c["C_nn"]
    assert abs(c["sigma_dE_nn_eV"] / c["sigma_dE_uncorrelated_eV"] - 1) < 0.1
    # ---- smooth field (correlated): high C_nn, σ_ΔE well below √2 σ, finite ξ
    L = box[0, 0]
    f = np.cos(2 * np.pi * P[:, 0] / L) + np.sin(2 * np.pi * P[:, 1] / L) + 0.2 * rng.normal(size=len(P))
    for r, e in zip(recs, 0.05 * f):
        r["cation"] = float(e)
    c2 = SD.spatial_correlation(recs, [box], "cation", r_max=30, dr=1.0, r_nn=8.5)
    assert c2["C_nn"] > 0.7 and c2["sigma_dE_nn_eV"] < 0.6 * c2["sigma_dE_uncorrelated_eV"], c2
    # minimum image: molecules at x = 0 and x = L − a are neighbours
    assert c2["nearest_neighbour_A"] == 8.0
    # ---- static vs dynamic: E = a_i (σ 60 meV) + noise per frame (σ 40 meV)
    nf = 6
    a_i = rng.normal(0, 0.06, len(P))
    recs = [{"frame": f_, "res": "A", "mol": i, "x": p[0], "y": p[1], "z": p[2],
             "anion": float(a_i[i] + rng.normal(0, 0.04))} for f_ in range(nf) for i, p in enumerate(P)]
    d = SD.disorder_stats(recs, "anion")
    assert abs(d["sigma_dyn_eV"] - 0.04) < 0.004, d
    # frame averaging leaves σ_a² + σ_n²/nf
    assert abs(d["sigma_static_eV"] - np.sqrt(0.06 ** 2 + 0.04 ** 2 / nf)) < 0.006, d
    assert abs(d["sigma_total_eV"] - np.hypot(0.06, 0.04)) < 0.006
    # deviations remove the offset between species
    for r in recs[: len(P)]:
        r["res"], r["anion"] = "B", r["anion"] + 0.5
    dev, means = SD.deviations(recs, "anion")
    assert abs(means["B"] - means["A"] - 0.5) < 0.02 and abs(np.mean(list(dev.values()))) < 1e-9
    g = SD.gdm_ratio(0.1, 300)
    assert abs(g["sigma_over_kT"] - 0.1 / (SD.KB_EV * 300)) < 1e-9

    # ---- film: static mode = the static term of the polarizable model
    hs = open(os.path.join(ROOT, "examples", "benzene.xyz")).read().split("\n")
    hsym = [l.split()[0] for l in hs[2:2 + int(hs[0])]]
    hY = np.array([[float(x) for x in l.split()[1:4]] for l in hs[2:2 + int(hs[0])]])
    gsym, gY = acene(3)
    gsym, gY = list(gsym), np.asarray(gY, float)
    with tempfile.TemporaryDirectory() as d:
        write_xyz(os.path.join(d, "host.xyz"), hsym, hY)
        write_xyz(os.path.join(d, "guest.xyz"), gsym, gY)
        film(os.path.join(d, "f0.gro"), (hsym, hY), (gsym, gY), n=(5, 5, 3), seed=1)
        sp = {"HST": FE.load_species(os.path.join(d, "host.xyz")), "GST": FE.load_species(os.path.join(d, "guest.xyz"))}
        fr = read_gro(os.path.join(d, "f0.gro"))
        mols = FE.map_film(fr[0], sp)
        e_full, _ = FE.site_energies(mols, sp, 7, np.asarray(fr[0]["box"]), 12.0, ("cation", "anion"))
        e_st = SD._static_energy(mols, sp, 7, np.asarray(fr[0]["box"]), 12.0, ("cation", "anion"))
        for st in ("cation", "anion"):
            assert abs(e_full[st]["static"] - e_st[st]["static"]) < 1e-9
            assert e_full[st]["pol"] < 0  # induction stabilises a charge
        # three frames (different orientations) in one multi-frame .gro
        frs = []
        for s in (1, 2, 3):
            film(os.path.join(d, f"f{s}.gro"), (hsym, hY), (gsym, gY), n=(5, 5, 3), seed=s)
            frs += read_gro(os.path.join(d, f"f{s}.gro"))
        write_gro(os.path.join(d, "traj.gro"), frs)
        out = os.path.join(d, "sd")
        txt = cli("site-disorder", "--gro", os.path.join(d, "traj.gro"), "--species", f"HST={d}/host.xyz",
                  f"GST={d}/guest.xyz", "--mode", "static", "--radius", "14", "--r-max", "20", "--quiet",
                  "--out", out)
        assert "σ_ΔE" in txt and "GDM" in txt, txt
        js = json.load(open(out + ".json", encoding="utf-8"))
        st = [x for x in js["stats"] if x["res"] == "all"]
        assert {x["state"] for x in st} == {"cation", "anion"} and st[0]["frames"] == 3
        assert st[0]["n"] == 3 * 75 and st[0]["sigma_static_eV"] > 0 and st[0]["sigma_dyn_eV"] > 0
        assert os.path.getsize(out + ".png") > 10000
        rows = open(out + "_sites.csv", encoding="utf-8").read().splitlines()
        assert rows[0].startswith("frame,res,mol,x_A") and len(rows) == 1 + 3 * 75
        # polarizable model on a few molecules, emitter only
        txt = cli("site-disorder", "--gro", os.path.join(d, "f1.gro"), "--species", f"HST={d}/host.xyz",
                  f"GST={d}/guest.xyz", "--res", "HST", "--max-sites", "12", "--radius", "10", "--quiet",
                  "--out", out + "2")
        js = json.load(open(out + "2.json", encoding="utf-8"))
        s0 = js["stats"][0]
        assert s0["n"] == 12 and "sigma_part_pol_eV" in s0 and "sigma_part_cross_eV" in s0 and "sigma_static_eV" not in s0, s0
    print("test_v81 ok")


if __name__ == "__main__":
    main()
