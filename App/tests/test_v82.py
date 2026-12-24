"""v1.49.0: transfer integrals of all neighbour pairs of a film over several frames (film-couplings): mixed species,
periodic images, pair identity across frames, J statistics, off-diagonal and dynamic disorder, calibration."""
import json
import os
import sys
import tempfile

import numpy as np

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, ROOT)
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from test_v74 import cli, film, write_xyz  # noqa: E402

from mobility_tool import filmcoupling as FC  # noqa: E402
from mobility_tool import filmexc as FE  # noqa: E402
from mobility_tool.bench import acene  # noqa: E402
from mobility_tool.eht import eht_transfer_integrals_full  # noqa: E402
from mobility_tool.morphology import read_gro, write_gro  # noqa: E402


def main():
    rng = np.random.default_rng(2)
    # ---- statistics on synthetic records
    n = 400
    lnJ = rng.normal(np.log(5e-3), 1.0, n)
    recs = [{"frame": 0, "i": k, "j": k + 1, "res_i": "A", "res_j": "A", "key": (k, k + 1, 0, 0),
             "d_min": 3.5, "J_hole": float(np.exp(x)), "J_electron": float(-np.exp(x))} for k, x in enumerate(lnJ)]
    st = FC.coupling_stats(recs, "hole")["all"]
    assert abs(st["std_lnJ2"] - 2.0) < 0.2 and abs(st["Sigma_GDM"] - 2.0 / np.sqrt(2)) < 0.15, st
    # distance decay: |J| = 10 meV e^(−1.5 (d − 3.5))
    d = rng.uniform(3.0, 4.5, n)
    for r, x in zip(recs, d):
        r["d_min"], r["J_hole"] = float(x), float(1e-2 * np.exp(-1.5 * (x - 3.5)))
    st = FC.coupling_stats(recs, "hole")["all"]
    assert abs(st["beta_per_A"] - 1.5) < 1e-6 and abs(st["J_at_3p5A_meV"] - 10) < 1e-6
    # dynamic disorder: J = 10 meV + N(0, 5 meV) per frame → σ/⟨J⟩ ≈ 0.5, ⟨J⟩²/⟨J²⟩ ≈ 0.8
    nf = 40
    dyn = [{"frame": f, "i": k, "j": k + 1, "res_i": "A", "res_j": "A", "key": (k, k + 1, 0, 0), "d_min": 3.5,
            "J_hole": float(0.01 + rng.normal(0, 0.005)), "J_electron": 0.0} for f in range(nf) for k in range(50)]
    dd = FC.dynamic_disorder(dyn, "hole")
    assert dd["n_pairs"] == 50 and abs(dd["median_sigma_over_mean"] - 0.5) < 0.06, dd
    assert abs(dd["coherence_J2_weighted"] - 0.8) < 0.05, dd
    assert FC.dynamic_disorder([r for r in dyn if r["frame"] == 0], "hole") is None
    # calibration: J_ref = 2 J_EHT → k = 2, all pairs scaled, reference pairs replaced
    ref = {k: (2 * recs[k]["J_hole"], 2 * recs[k]["J_electron"]) for k in (3, 50, 120, 200)}
    c = FC.calibrate(recs, ref, replace=True)
    assert abs(c["hole"]["k"] - 2) < 1e-9 and abs(c["electron"]["k"] - 2) < 1e-9
    assert abs(recs[10]["J_hole"] - 2 * recs[10]["J_hole_eht"]) < 1e-15 and recs[50]["J_hole"] == ref[50][0]

    # ---- film: naphthalene hosts (non-degenerate frontier orbitals) with two anthracene guests
    hsym, hY = acene(2)
    hsym, hY = list(hsym), np.asarray(hY, float)
    gsym, gY = acene(3)
    gsym, gY = list(gsym), np.asarray(gY, float)
    with tempfile.TemporaryDirectory() as tdir:
        write_xyz(os.path.join(tdir, "host.xyz"), hsym, hY)
        write_xyz(os.path.join(tdir, "guest.xyz"), gsym, gY)
        frs = []
        for s in (1, 2, 3):
            film(os.path.join(tdir, f"f{s}.gro"), (hsym, hY), (gsym, gY), n=(4, 4, 3), a=7.0, seed=s,
                 guests=((1, 1, 1), (3, 3, 1)))
            frs += read_gro(os.path.join(tdir, f"f{s}.gro"))
        sp = {"HST": FE.load_species(os.path.join(tdir, "host.xyz")),
              "GST": FE.load_species(os.path.join(tdir, "guest.xyz"))}
        mols = FE.map_film(frs[0], sp)
        FC.superpose(mols, sp)
        assert max(m["rmsd"] for m in mols) < 0.02          # .gro rounds to 0.01 Å
        box = np.asarray(frs[0]["box"], float)
        prs = FC.neighbour_pairs(mols, sp, box, 4.0)
        assert prs and any(p[2] != (0, 0) for p in prs), "no pair across the periodic boundary"
        mixed = [p for p in prs if {mols[p[0]]["res"], mols[p[1]]["res"]} == {"HST", "GST"}]
        assert mixed
        cq, cm = FC.EHTCoupler(sp, "qm"), FC.EHTCoupler(sp, "md")
        assert not cq.warnings
        at = lambda sym, X: [(s_, *x) for s_, x in zip(sym, X)]  # noqa: E731
        J = lambda r: (r["results"]["HOMO"]["J_eff_meV"] / 1000, r["results"]["LUMO"]["J_eff_meV"] / 1000)  # noqa
        for i, j, img, sh, _ in (mixed[0], prs[0], next(p for p in prs if p[2] != (0, 0))):
            si, sj = sp[mols[i]["res"]]["symbols"], sp[mols[j]["res"]]["symbols"]
            # qm (rotated reference orbitals) = full EHT of the superposed reference dimer, in the frame of i
            Yi = sp[mols[i]["res"]]["Y"] - sp[mols[i]["res"]]["Y"].mean(0)
            Yj = sp[mols[j]["res"]]["Y"] - sp[mols[j]["res"]]["Y"].mean(0)
            Rrel = mols[i]["R"].T @ mols[j]["R"]
            Yb = Yj @ Rrel.T + (mols[j]["t"] + sh - mols[i]["t"]) @ mols[i]["R"]
            for x, z in zip(cq(mols, i, j, sh), J(eht_transfer_integrals_full(at(si, Yi), at(sj, Yb)))):
                assert abs(abs(x) - abs(z)) < 1e-7, (x, z)
            # md = full EHT of the MD coordinates
            ref = J(eht_transfer_integrals_full(at(si, mols[i]["X"]), at(sj, mols[j]["X"] + sh)))
            for y, z in zip(cm(mols, i, j, sh), ref):
                assert abs(abs(y) - abs(z)) < 1e-7, (y, z)
        # the two geometries differ only by the 0.01 Å rounding of the .gro: same distribution
        q = np.array([cq(mols, i, j, sh) for i, j, _, sh, _ in prs])
        m_ = np.array([cm(mols, i, j, sh) for i, j, _, sh, _ in prs])
        assert abs(np.sqrt((q ** 2).mean()) / np.sqrt((m_ ** 2).mean()) - 1) < 0.05
        # degenerate HOMO of benzene is reported
        hs = open(os.path.join(ROOT, "examples", "benzene.xyz")).read().split("\n")
        bsym = [l.split()[0] for l in hs[2:2 + int(hs[0])]]
        bY = np.array([[float(x) for x in l.split()[1:4]] for l in hs[2:2 + int(hs[0])]])
        write_xyz(os.path.join(tdir, "bz.xyz"), bsym, bY)
        w = FC.EHTCoupler({"BZ": FE.load_species(os.path.join(tdir, "bz.xyz"))}).warnings
        assert any("简并" in x for x in w), w
        # pair identity survives a molecule crossing the boundary (shifted by one box vector in x)
        fr2 = {k: (v.copy() if isinstance(v, np.ndarray) else v) for k, v in frs[0].items()}
        i0 = prs[0][0]
        idx = [k for k, r in enumerate(fr2["resid"]) if r == sorted(set(fr2["resid"]))[i0]]
        fr2["X"][idx] += box[0]
        r_a, _ = FC.film_couplings([frs[0]], sp, cutoff=4.0)
        r_b, _ = FC.film_couplings([fr2], sp, cutoff=4.0)
        ka = {r["key"]: abs(r["J_hole"]) for r in r_a}
        kb = {r["key"]: abs(r["J_hole"]) for r in r_b}
        assert set(ka) == set(kb) and all(abs(ka[k] - kb[k]) < 1e-9 for k in ka)

        # ---- command line: three frames, mixed species, dimer export, re-read and scale
        write_gro(os.path.join(tdir, "traj.gro"), frs)
        out = os.path.join(tdir, "fc")
        dim = os.path.join(tdir, "dimers")
        txt = cli("film-couplings", "--gro", os.path.join(tdir, "traj.gro"), "--species", f"HST={tdir}/host.xyz",
                  f"GST={tdir}/guest.xyz", "--quiet", "--out", out, "--export-dimers", dim, "--calib-pairs", "4")
        assert "GDM Σ" in txt and "GST–HST" in txt, txt
        js = json.load(open(out + ".json", encoding="utf-8"))
        assert js["info"]["frames"] == 3 and js["stats"][0]["all"]["n"] > 50
        assert js["coordination"]["mean"] > 2
        rows = open(out + "_pairs.csv", encoding="utf-8").read().splitlines()
        assert rows[0].startswith("frame,i,j,res_i,res_j,na,nb") and len(rows) - 1 == js["stats"][0]["n_pairs"]
        assert len([x for x in os.listdir(dim) if x.startswith("pair_")]) == 4
        assert any(f.endswith(".gjf") for f in os.listdir(os.path.join(dim, sorted(os.listdir(dim))[0])))
        assert os.path.getsize(out + ".png") > 10000
        txt = cli("film-couplings", "--gro", os.path.join(tdir, "traj.gro"), "--species", f"HST={tdir}/host.xyz",
                  f"GST={tdir}/guest.xyz", "--pairs", out + "_pairs.csv", "--scale-h", "2", "--quiet", "--out", out)
        js2 = json.load(open(out + ".json", encoding="utf-8"))
        assert abs(js2["stats"][0]["all"]["rms_meV"] / js["stats"][0]["all"]["rms_meV"] - 2) < 1e-3
        assert abs(js2["stats"][1]["all"]["rms_meV"] / js["stats"][1]["all"]["rms_meV"] - 1) < 1e-3
        assert os.path.exists(out + "_calib_pairs.csv")           # input CSV not overwritten
    print("test_v82 ok")


if __name__ == "__main__":
    main()
