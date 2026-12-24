# -*- coding: utf-8 -*-
"""v1.70.0: μ(n) export of the SCLC calculation (film-kmc --sclc-fracs, <out>_mu_n.csv and the device profile) and the
singlet fraction of the exciton formation (outcouple / eqe-series --singlet-fraction).

Independent checks: the CSV reproduces the μ(F, n) table of the JSON with n = (n/N)·N, user occupation fractions are
used; the device profile is consistent with the current (J = q n μ F + diffusion, checked through the drift part in the
middle of the device where diffusion is small) and has positive densities; η_exc of a TADF emitter is linear in the
singlet fraction between the pure-triplet and pure-singlet yields; the default 0.25 reproduces the former result; a
fluorescent emitter gives EQE ∝ singlet fraction; eqe-series recomputes η_exc with another singlet fraction."""
import csv
import json
import os
import subprocess
import sys
import tempfile

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
sys.path.insert(0, ROOT)
sys.path.insert(0, HERE)
os.environ["PYTHONIOENCODING"] = "utf-8"  # _WINENV
os.environ.setdefault("MOBILIS_LANG", "en")
os.environ.setdefault("MPLBACKEND", "Agg")

from mobility_tool import outcoupling as OC  # noqa: E402

STACK = "glass / ITO 100 / NPB 40 / EML 20 / TPBi 40 / LiF 1 / Al"


def run(args, cwd=ROOT):
    r = subprocess.run([sys.executable, "-m", "mobility_tool", *args], cwd=cwd, capture_output=True, text=True,
                       encoding="utf-8", errors="replace")
    assert r.returncode == 0, r.stdout + r.stderr
    return r.stdout


def test_mu_n():
    from mobility_tool.bench import acene
    from test_v74 import cli, write_xyz
    from test_v86 import ordered_film
    sym, Y = acene(2)
    sym = list(sym)
    with tempfile.TemporaryDirectory() as d:
        write_xyz(os.path.join(d, "m.xyz"), sym, Y)
        g_ = os.path.join(d, "f.gro")
        ordered_film(g_, sym, Y, n=(4, 4, 6), sp=(9.0, 7.0, 3.7), nframes=1, noise=0.04)
        common = ["--gro", g_, "--species", f"HST={d}/m.xyz", "--z-period", "22.2", "--quiet"]
        sd, fc, km = (os.path.join(d, x) for x in ("sd", "fc", "km"))
        cli("site-disorder", *common, "--mode", "static", "--radius", "14", "--out", sd)
        cli("film-couplings", *common, "--out", fc)
        fr = ["1e-5", "1e-3", "1e-2", "0.1"]
        txt = cli("film-kmc", "--sites", sd + "_sites.csv", "--pairs", fc + "_pairs.csv", "--lam", "0.2",
                  "--lam-out", "0.05", "--carriers", "hole", "--sclc-thickness", "80", "--sclc-voltages", "1", "4", "10",
                  "--sclc-fracs", *fr, "--out", km)
        assert "_mu_n.csv" in txt and "_mu_n_profile.csv" in txt, txt
        sc = json.load(open(km + ".json", encoding="utf-8"))["carriers"]["hole"][0]["sclc"][0]
        assert sc["fracs"] == [float(x) for x in fr]
        rows = list(csv.DictReader(open(km + "_mu_n.csv", encoding="utf-8-sig")))
        tab = np.array(sc["mu_table"])
        assert len(rows) == tab.size
        N = sc["site_density_cm3"]
        for r in rows:
            i = sc["fracs"].index(float(r["n_over_N"]))
            j = sc["fields_V_cm"].index(float(r["F_V_cm"]))
            assert abs(float(r["mu_cm2_Vs"]) / tab[i, j] - 1) < 1e-9
            assert abs(float(r["n_cm3"]) / (float(r["n_over_N"]) * N) - 1) < 1e-9
            assert float(r["einstein_g"]) >= 0.99
        prof = list(csv.DictReader(open(km + "_mu_n_profile.csv", encoding="utf-8-sig")))
        x = np.array([float(p["x_nm"]) for p in prof])
        n = np.array([float(p["n_cm3"]) for p in prof])
        F = np.array([float(p["F_V_cm"]) for p in prof])
        mu = np.array([float(p["mu_cm2_Vs"]) for p in prof])
        assert float(prof[0]["V"]) == 10.0 and np.all(n > 0) and np.all(np.diff(x) > 0) and 79 < x[-1] < 80
        # middle of the device: drift current q n μ F close to J
        mid = np.abs(x - 40) < 8
        Jd = 1.602176634e-19 * n[mid] * mu[mid] * F[mid]
        J = sc["J_A_cm2"][sc["voltages"].index(10.0)]
        assert np.all(np.abs(Jd / J - 1) < 0.3), Jd / J
        print(f"μ(n): {len(rows)} rows, n/N {fr[0]}–{fr[-1]}, μ {tab.min():.2e}–{tab.max():.2e} cm²/Vs; profile "
              f"drift/J in the middle {np.median(Jd / J):.3f}")


def test_singlet_fraction():
    rates = {"k_r": 2e7, "k_nrS": 1e6, "k_isc": 5e7, "k_risc": 2e5, "k_nrT": 5e3}
    args = (rates["k_r"], rates["k_nrS"], rates["k_isc"], rates["k_risc"], rates["k_nrT"], 1.3)
    e0, yS, _ = OC.eta_exc(*args, singlet_fraction=0.0)       # pure triplets → yT
    e1, _, _ = OC.eta_exc(*args, singlet_fraction=1.0)
    assert abs(e1 - yS) < 1e-12
    for s in (0.25, 0.4):
        assert abs(OC.eta_exc(*args, singlet_fraction=s)[0] - ((1 - s) * e0 + s * e1)) < 1e-12
    assert OC.eta_exc(*args)[0] == OC.eta_exc(*args, singlet_fraction=0.25)[0]
    with tempfile.TemporaryDirectory() as d:
        tj = os.path.join(d, "tadf.json")
        json.dump({"results": [{"T": 300, "k_r_S1": rates["k_r"], "k_IC_S1": rates["k_nrS"], "k_ISC": rates["k_isc"],
                                "k_RISC": rates["k_risc"], "k_nr_T1": rates["k_nrT"]}]}, open(tj, "w"))
        base = ["outcouple", "--stack", STACK, "--lam", "470"]
        j0, j1, jf = (os.path.join(d, x) for x in ("t0.json", "t1.json", "fl.json"))
        run(base + ["--tadf", tj, "--out", j0, "--name", "A", "--exp-eqe", "15"])
        out = run(base + ["--tadf", tj, "--singlet-fraction", "0.2,0.25,0.3", "--out", j1, "--name", "A"])
        r0, r1 = (json.load(open(p, encoding="utf-8")) for p in (j0, j1))
        assert r1["eqe"]["singlet_fraction"] == 0.2 and r0["eqe"]["singlet_fraction"] == 0.25
        sc = r1["scan_singlet_fraction"]
        assert [x["singlet_fraction"] for x in sc] == [0.2, 0.25, 0.3]
        assert abs(sc[1]["EQE"] - r0["eqe"]["EQE"]) < 1e-12
        assert sc[0]["EQE"] < sc[1]["EQE"] < sc[2]["EQE"]             # S1 emits better than T1 (k_RISC slow)
        assert "0.25" in out
        # fluorescent emitter: EQE ∝ singlet fraction
        run(base + ["--plqy", "0.8", "--singlet-fraction", "0.25,0.5", "--out", jf, "--name", "F"])
        rf = json.load(open(jf, encoding="utf-8"))
        assert rf["emitter"] == "fluorescent" and abs(rf["eqe"]["chi"] - 0.25) < 1e-12
        e = [x["EQE"] for x in rf["scan_singlet_fraction"]]
        assert abs(e[1] / e[0] - 2) < 1e-9
        # eqe-series: recompute with another singlet fraction
        o = run(["eqe-series", j0, jf, "--singlet-fraction", "0.3", "--out", os.path.join(d, "ser")])
        rows = {r["name"]: r for r in csv.DictReader(open(os.path.join(d, "ser.csv"), encoding="utf-8-sig"))}
        tadf03 = next(x["EQE"] for x in sc if x["singlet_fraction"] == 0.3)
        assert abs(float(rows["A"]["EQE"]) / tadf03 - 1) < 1e-3
        assert abs(float(rows["F"]["EQE"]) / (e[0] * 0.3 / 0.25) - 1) < 1e-3
        assert float(rows["A"]["singlet_fraction"]) == 0.3 and "2 / 2" in o
    print(f"singlet fraction: η_exc linear between {e0:.3f} (T1 only) and {e1:.3f} (S1 only); scan "
          + ", ".join(f"{x['singlet_fraction']:g}→{100 * x['EQE']:.1f}%" for x in sc))


def main():
    test_singlet_fraction()
    test_mu_n()


if __name__ == "__main__":
    main()
    print("test_v115 ok")
