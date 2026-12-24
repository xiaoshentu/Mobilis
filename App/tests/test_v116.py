# -*- coding: utf-8 -*-
"""v1.70.1: thermal mean shift of the site energies (site-disorder --reference), two-ensemble outer reorganization
energy with first-shell distances (film-lambda --charged-sites), experimental-condition presets of film-workflow
(--preset) and the hopping–delocalized interval of the method comparison (compare.interval_estimate).

Independent checks: the mean shift of synthetic records equals the difference of the means; on a film, a reference
identical to the MD frame gives zero shift; synthetic Gaussian ensembles with a known stabilization λ and width σ give
λ_2ens = λ and λ_LR = σ_gap²/2kT, a contraction of the first shell by 0.1 Å is measured, molecules outside the shell
are ignored and the nonlinear flag follows the ratio; presets fill only options not given; the interval uses the
first available hopping / delocalized representatives and the diagnose probabilities as weights."""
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

from mobility_tool import compare as CMP  # noqa: E402
from mobility_tool import filmlambda as FL  # noqa: E402
from mobility_tool import sitedisorder as SD  # noqa: E402
from mobility_tool.mobility import KB_EV  # noqa: E402


def run(args, cwd=ROOT):
    env = dict(os.environ, PYTHONPATH=ROOT + os.pathsep + os.environ.get("PYTHONPATH", ""))
    r = subprocess.run([sys.executable, "-m", "mobility_tool", *args], cwd=cwd, capture_output=True, text=True,
                       encoding="utf-8", errors="replace", env=env)
    assert r.returncode == 0, r.stdout + r.stderr
    return r.stdout


def test_mean_shift():
    rng = np.random.default_rng(1)
    md = [{"res": "HST", "cation": e} for e in rng.normal(0.30, 0.08, 400)] + \
         [{"res": "GST", "cation": e} for e in rng.normal(-0.2, 0.05, 50)]
    ref = [{"res": "HST", "cation": 0.12}, {"res": "HST", "cation": 0.14}, {"res": "GST", "cation": -0.25}]
    d = {x["res"]: x for x in SD.mean_shift(md, ref, "cation")}
    e_h = np.mean([r["cation"] for r in md if r["res"] == "HST"])
    assert abs(d["HST"]["shift_eV"] - (e_h - 0.13)) < 1e-12 and d["HST"]["n_ref"] == 2
    assert abs(d["HST"]["sigma_md_eV"] - 0.08) < 0.01 and d["GST"]["n_md"] == 50
    assert SD.mean_shift(md, ref, "anion") == []
    # film: the reference is the MD frame itself → zero shift
    from mobility_tool.bench import acene
    from test_v74 import write_xyz
    from test_v86 import ordered_film
    sym, Y = acene(2)
    with tempfile.TemporaryDirectory() as dd:
        write_xyz(os.path.join(dd, "m.xyz"), list(sym), Y)
        g_ = os.path.join(dd, "f.gro")
        ordered_film(g_, list(sym), Y, n=(3, 3, 2), sp=(9.0, 7.0, 3.7), nframes=1, noise=0.05)
        out = os.path.join(dd, "sd")
        txt = run(["site-disorder", "--gro", g_, "--species", f"HST={dd}/m.xyz", "--mode", "static", "--radius", "12",
                   "--states", "cation", "--quiet", "--reference", g_, "--out", out])
        js = json.load(open(out + ".json", encoding="utf-8"))
        sh = js["reference"]["mean_shift"][0]
        assert abs(sh["shift_eV"]) < 1e-9 and "Shift of the mean site energy" in txt, (sh, txt)
    print(f"mean shift: synthetic {1000 * d['HST']['shift_eV']:.0f} meV; identical reference 0")


def synthetic_ensembles(lam=0.12, sig=0.05, nf=400, dshell=0.10, seed=2):
    """Molecule 0 charged; 1–4 neighbours at 6 Å, 5 far away at 15 Å. Neutral: independent Gaussian site energies;
    charged: E_0 lowered by lam (stabilization of the ion), neighbours dshell Å closer."""
    rng = np.random.default_rng(seed)
    dirs = np.array([[1, 0, 0], [-1, 0, 0], [0, 1, 0], [0, -1, 0]], float)
    rows_n, rows_c = [], []
    for f in range(nf):
        for ens, rows in (("n", rows_n), ("c", rows_c)):
            e = rng.normal(0.0, sig, 6)
            if ens == "c":
                e[0] -= lam
            d = 6.0 - (dshell if ens == "c" else 0.0)
            pos = [np.zeros(3)] + [d * v for v in dirs] + [np.array([15.0, 0, 0])]
            for m in range(6):
                rows.append({"frame": f, "res": "HST", "mol": m, "pos": pos[m] + rng.normal(0, 0.02, 3),
                             "cation": float(e[m])})
    return rows_n, rows_c


def write_sites(path, rows):
    with open(path, "w", newline="", encoding="utf-8") as fh:
        w = csv.writer(fh)
        w.writerow(["frame", "res", "mol", "x_A", "y_A", "z_A", "E_cation_eV"])
        for r in rows:
            w.writerow([r["frame"], r["res"], r["mol"], *(f"{x:.4f}" for x in r["pos"]), f"{r['cation']:.6f}"])


def test_two_ensembles():
    T = 300.0
    lam, sig = 0.12, 0.05
    sn, sc = synthetic_ensembles(lam, sig)
    o, rows = FL.lambda_out_two_ensembles(sn, sc, 0, "hole", T, shell=8.0)
    lr_exact = 2 * sig ** 2 / (2 * KB_EV * T)                # var(E_j − E_i) = 2σ²
    assert o["n_pairs"] == 4 and {r["j"] for r in rows} == {1, 2, 3, 4}
    assert abs(o["lambda_2ens_median_eV"] / lam - 1) < 0.1, o
    assert abs(o["lambda_LR_median_eV"] / lr_exact - 1) < 0.15, (o, lr_exact)
    assert abs(o["shell_distance_change_A"] + 0.10) < 0.01, o
    assert o["nonlinear"] == (abs(o["ratio_2ens_over_LR"] - 1) > 0.2)
    # linear case: λ equal to σ_gap²/2kT → not flagged
    sig_lin = np.sqrt(lam * KB_EV * T)
    sn2, sc2 = synthetic_ensembles(lam, sig_lin, nf=2000, dshell=0.0, seed=5)
    o2, _ = FL.lambda_out_two_ensembles(sn2, sc2, 0, "hole", T)
    assert not o2["nonlinear"] and abs(o2["ratio_2ens_over_LR"] - 1) < 0.2, o2
    try:
        FL.lambda_out_two_ensembles(sn, sc, 99, "hole", T)
        raise AssertionError("accepted a missing molecule")
    except ValueError:
        pass
    with tempfile.TemporaryDirectory() as d:
        os.makedirs(os.path.join(d, "HST"))
        write_sites(os.path.join(d, "n.csv"), sn)
        write_sites(os.path.join(d, "c.csv"), sc)
        txt = run(["film-lambda", "--species", "HST=HST", "--sites", "n.csv", "--charged-sites", "c.csv",
                   "--charged-mol", "0", "--out", "fl"], cwd=d)
        js = json.load(open(os.path.join(d, "fl.json"), encoding="utf-8"))
        assert js["two_ensemble"]["n_pairs"] == 4 and "Two-ensemble" in txt
        assert abs(js["two_ensemble"]["lambda_2ens_median_eV"] / lam - 1) < 0.1
    print(f"two ensembles: λ_2ens {o['lambda_2ens_median_eV']:.3f} eV (set {lam}), λ_LR {o['lambda_LR_median_eV']:.3f} "
          f"(exact {lr_exact:.3f}), shell {o['shell_distance_change_A']:+.3f} Å; linear case ratio "
          f"{o2['ratio_2ens_over_LR']:.2f}")


def test_presets():
    with tempfile.TemporaryDirectory() as d:
        base = ["film-workflow", "--gro", "a.gro", "--species", "HST=HST", "--outdir", d, "--nopause"]
        run(base + ["--preset", "tof-typical", "sclc-oled", "--sclc-thickness", "150"])
        bat = open(os.path.join(d, "run_film.bat"), "rb").read().decode("gbk")
        assert "--tof-thickness 1000 3000" in bat and "--tof-fields 100000 300000 1e+06" in bat
        assert "--sclc-thickness 150 --eps-r 3 --sclc-barrier 0.2" in bat and "--z-period auto" in bat
        # without preset: the former defaults
        run(base + ["--z-period", "box", "--sclc-thickness", "80"])
        bat = open(os.path.join(d, "run_film.bat"), "rb").read().decode("gbk")
        assert "--sclc-thickness 80 --eps-r 3 --sclc-barrier 0.2" in bat and "--tof-thickness" not in bat
        run(base + ["--preset", "sclc-oled", "--eps-r", "3.5"])
        bat = open(os.path.join(d, "run_film.bat"), "rb").read().decode("gbk")
        assert "--sclc-thickness 100 200 --eps-r 3.5" in bat
    print("presets ok")


def test_interval():
    def row(k, mu, valid="适用"):
        return {"key": k, "name": k, "family": "", "mu": mu, "mu2": float("nan"), "err": float("nan"), "note": "",
                "valid": valid, "why": "", "seconds": 0.0}
    reg = {"ratio_2J_lam": 0.9, "lam_eV": 0.1, "J_max_meV": 45, "sigma_kT": 0.0}
    rows = [row("marcus_tensor", 0.8), row("kmc_mlj", 1.2), row("tlt", 12.0), row("band", float("nan"))]
    iv = CMP.interval_estimate(rows, reg)
    assert iv["hop_method"] == "kmc_mlj" and iv["deloc_method"] == "tlt" and iv["intermediate"]
    assert abs(iv["mu_weighted_logmean"] - np.sqrt(1.2 * 12.0)) < 1e-9 and abs(iv["ratio_high_low"] - 10) < 1e-9
    p = {"hopping": 0.8, "transient localization": 0.15, "band-like": 0.05}
    iv2 = CMP.interval_estimate(rows + [row("fgr_tensor", 2.0)], reg, p)
    assert iv2["hop_method"] == "fgr_tensor" and abs(iv2["weight_hop"] - 0.8) < 1e-12
    assert abs(iv2["mu_weighted_logmean"] - np.exp(0.8 * np.log(2.0) + 0.2 * np.log(12.0))) < 1e-9
    assert CMP.interval_estimate([row("tlt", 3.0)], reg) is None
    res = {"hole": {"rows": rows, "regime": reg, "interval": iv2, "inputs": {"T": 300.0}}}
    txt = CMP.table_text(res)
    assert "跳跃—离域区间" in txt and "diagnose --uq" in txt
    with tempfile.TemporaryDirectory() as d:
        CMP.export_csv(res, os.path.join(d, "c.csv"))
        assert "mu_weighted_logmean" in open(os.path.join(d, "c.csv"), encoding="utf-8-sig").read()
    print(f"interval: {iv['mu_low']:.2g}–{iv['mu_high']:.2g}, weighted {iv2['mu_weighted_logmean']:.3g}")


def main():
    test_mean_shift()
    test_two_ensembles()
    test_presets()
    test_interval()


if __name__ == "__main__":
    main()
    print("test_v116 ok")
