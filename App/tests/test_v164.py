# -*- coding: utf-8 -*-
"""v2.4.0: measured optical data against the predictions (exp-compare, expspec.py).
(1) instrument exports: header lines, semicolon + decimal comma, several columns (by number or name), x in nm / eV /
    cm⁻¹, transmittance turned into absorbance;
(2) band metrics: the lowest absorption band is found under a stronger UV band, Gaussian FWHM recovered, emission
    per nm converted to per eV; shifted copies overlap after alignment;
(3) decays: tail fit of prompt + delayed fluorescence (15 ns / 2 µs, time in µs) and reconvolution of a 4 ns decay
    with the instrument response; BIC picks 2 and 1 exponentials; rate constants from the PLQY;
(4) excited-state outputs (Gaussian lines, ORCA 6 table) broadened into absorption;
(5) n, k against a refractive JSON (n_o, k_o, n_e, k_e); exp-compare end to end writes JSON, CSV and figures."""
import csv
import json
import math
import os
import subprocess
import sys
import tempfile

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
sys.path.insert(0, ROOT)
HC = 1239.841984


def make_data(d):
    rng = np.random.default_rng(1)
    lam = np.arange(380, 700, 0.5)
    E = HC / lam
    pl = np.exp(-0.5 * ((E - 2.60) / 0.09) ** 2)
    with open(os.path.join(d, "pl.csv"), "w", encoding="utf-8") as f:
        f.write("Instrument: fluorimeter\nDate;2026-12-12\n\nWavelength (nm);Sample1;Sample2\n")
        for L, v in zip(lam, pl):
            f.write(f"{L:.1f};{1000 * v + 5 + rng.normal(0, 2):.2f};{0.5 * v:.4f}".replace(".", ",") + "\n")
    lam2 = np.arange(250, 500, 1.0)
    E2 = HC / lam2
    A = 0.3 * np.exp(-0.5 * ((E2 - 3.40) / 0.12) ** 2) + 1.0 * np.exp(-0.5 * ((E2 - 4.5) / 0.3) ** 2)
    with open(os.path.join(d, "abs.txt"), "w", encoding="utf-8") as f:
        f.write('"nm"\t"%T"\n')
        for L, a in zip(lam2, A):
            f.write(f"{L}\t{100 * 10 ** (-a):.4f}\n")
    g = np.linspace(1.8, 4.5, 1500)
    fl = np.exp(-0.5 * ((g - 2.75) / 0.09 * (2.60 / 2.60)) ** 2)
    ab = np.exp(-0.5 * ((g - 3.55) / 0.12) ** 2)
    with open(os.path.join(d, "calc_300K.csv"), "w", encoding="utf-8") as f:
        f.write("E_eV,absorption,fluorescence\n")
        for e, a, b in zip(g, ab, fl):
            f.write(f"{e:.5f},{a:.6e},{b:.6e}\n")
    t = np.linspace(-0.05, 10, 4000)
    y = rng.poisson(np.where(t < 0, 0, 5000 * np.exp(-t / 0.015) + 300 * np.exp(-t / 2.0)) + 20)
    with open(os.path.join(d, "decay.dat"), "w", encoding="utf-8") as f:
        f.write("Time[us]\tCounts\n")
        for a, b in zip(t, y):
            f.write(f"{a:.5f}\t{b}\n")
    t = np.arange(0, 50, 0.02)
    irf = np.exp(-0.5 * ((t - 3) / 0.15) ** 2)
    L2 = 1 << 14
    m = np.fft.irfft(np.fft.rfft(irf, L2) * np.fft.rfft(np.exp(-t / 4.0), L2), L2)[:len(t)]
    y = rng.poisson(m / m.max() * 10000 + 10)
    with open(os.path.join(d, "dec2.txt"), "w", encoding="utf-8") as f:
        f.write("ps,Counts\n" + "".join(f"{a * 1000:.1f},{b}\n" for a, b in zip(t, y)))
    with open(os.path.join(d, "irf.txt"), "w", encoding="utf-8") as f:
        f.write("ps,Counts\n" + "".join(f"{a * 1000:.1f},{int(b * 5000)}\n" for a, b in zip(t, irf)))
    L = np.arange(300, 1000, 5.0)
    with open(os.path.join(d, "nk.txt"), "w", encoding="utf-8") as f:
        f.write("Wavelength (nm)  n_o  k_o  n_e  k_e\n")
        for x in L:
            f.write(f"{x} {1.72 + 0.02 * (500 / x) ** 2:.4f} {0.4 * math.exp(-0.5 * ((x - 350) / 20) ** 2):.4f} "
                    f"{1.66:.4f} {0.05 * math.exp(-0.5 * ((x - 350) / 20) ** 2):.4f}\n")
    rows = [{"lambda_nm": float(x), "n_o": 1.75, "k_o": 0.3 * math.exp(-0.5 * ((x - 360) / 20) ** 2), "n_e": 1.68,
             "k_e": 0.04} for x in range(300, 820, 10)]
    json.dump({"dispersion": rows, "n_o": 1.75, "n_e": 1.68}, open(os.path.join(d, "refr.json"), "w"))
    with open(os.path.join(d, "td.log"), "w", encoding="utf-8") as f:
        f.write(" Excited State   1:      Singlet-A      3.5000 eV  354.24 nm  f=0.2000  <S**2>=0.000\n")
        f.write(" Excited State   2:      Singlet-A      4.6000 eV  269.53 nm  f=0.8000  <S**2>=0.000\n")
    json.dump({"results": [{"T_K": 200, "k_r_S1": 1e7, "tau_prompt_s": 2e-8},
                           {"T_K": 300, "k_r_S1": 2.0e7, "k_ISC": 5e7, "k_RISC": 8e5, "tau_prompt_s": 1.2e-8,
                            "tau_delayed_s": 3e-6, "PLQY_total": 0.8}]}, open(os.path.join(d, "tadf.json"), "w"))


def main():
    from mobility_tool import expspec as X
    d = tempfile.mkdtemp()
    make_data(d)
    p = lambda n: os.path.join(d, n)  # noqa: E731
    # (1) readers
    tab = X.read_table(p("pl.csv"))
    assert tab["columns"] == ["Wavelength (nm)", "Sample1", "Sample2"] and tab["decimal_comma"], tab["columns"]
    assert tab["data"].shape == (640, 3)
    s2 = X.load_spectrum(p("pl.csv") + "@Sample2", "emission")
    assert s2["column"] == "Sample2" and s2["unit"] == "nm" and abs(s2["I"].max() - 1) < 1e-9
    assert X.load_spectrum(p("pl.csv") + "@3", "emission")["column"] == "Sample2"
    ab = X.load_spectrum(p("abs.txt"), "absorption")
    assert any("absorbance" in n for n in ab["notes"])
    assert X.x_unit("Energy (eV)", np.array([500.0])) == "eV" and X.x_unit("x", np.array([20000.0])) == "cm-1"
    assert X.x_unit("x", np.array([2.5, 3.0])) == "eV" and X.x_unit("x", np.array([400.0])) == "nm"
    # (2) band metrics
    m = X.band_metrics(ab["E"], ab["I"], "absorption", "lowest")
    assert abs(m["peak_eV"] - 3.40) < 0.01, m
    assert abs(m["fwhm_meV"] - 2.3548 * 120) < 15, m
    assert X.band_metrics(ab["E"], ab["I"], "absorption", "max")["peak_eV"] > 4.3
    pl = X.load_spectrum(p("pl.csv"), "emission")
    mp = X.band_metrics(pl["E"], pl["I"], "emission")
    assert abs(mp["peak_eV"] - 2.60) < 0.01 and abs(mp["fwhm_meV"] - 2.3548 * 90) < 12, mp
    calc = X.load_calc_spectra(p("calc_300K.csv"))
    assert set(calc) == {"absorption", "emission"}
    c = X.compare_band(calc["emission"], pl, "emission")
    assert abs(c["d_peak_meV"] - 150) < 8 and c["overlap_shifted"] > 0.98 and c["overlap"] < c["overlap_shifted"], c
    ca = X.compare_band(calc["absorption"], ab, "absorption")
    assert abs(ca["d_peak_meV"] - 150) < 12 and ca["overlap_shifted"] > 0.9, ca
    # (3) decays
    dec = X.load_decay(p("decay.dat"))
    assert dec["unit"] == "us" and abs(dec["t"].max() - 10000) < 1
    r = X.fit_decay(dec["t"], dec["y"], 2)
    f2 = r["fits"][1]
    assert r["preferred"] == 2 and r["poisson"]
    assert abs(f2["tau_ns"][0] / 15 - 1) < 0.08 and abs(f2["tau_ns"][1] / 2000 - 1) < 0.05, f2["tau_ns"]
    assert abs(f2["fraction"][0] - 5000 * 15 / (5000 * 15 + 300 * 2000)) < 0.02
    kin = X.kinetics(f2, 0.8)
    tp, td = f2["tau_ns"][0] * 1e-9, f2["tau_ns"][1] * 1e-9
    phip = 0.8 * f2["fraction"][0]
    kisc = (1 - phip) / tp
    assert abs(kin["k_RISC"] - (1 / tp) * (1 / td) * (0.8 - phip) / (kisc * phip)) < 1e-6 * kin["k_RISC"]
    assert 1e6 < kin["k_RISC"] < 1e7 and abs(kin["k_r_S1"] - phip / tp) < 1
    d2, ir = X.load_decay(p("dec2.txt")), X.load_decay(p("irf.txt"))
    assert d2["unit"] == "ps"
    rr = X.fit_decay(d2["t"], d2["y"], 2, np.interp(d2["t"], ir["t"], ir["y"]))
    assert rr["mode"] == "reconvolution" and rr["preferred"] == 1, rr["preferred"]
    assert abs(rr["fits"][0]["tau_ns"][0] - 4.0) < 0.1, rr["fits"][0]["tau_ns"]
    k1 = X.kinetics(rr["fits"][0], 0.5)
    assert abs(k1["k_r_S1"] - 0.5 / (rr["fits"][0]["tau_ns"][0] * 1e-9)) < 1
    rates = X.find_rates(json.load(open(p("tadf.json"))), 300)
    assert rates["T_K"] == 300 and rates["PLQY"] == 0.8
    # (4) excited-state outputs
    E0, f = X.read_td_sticks(p("td.log"))
    assert np.allclose(E0, [3.5, 4.6]) and np.allclose(f, [0.2, 0.8])
    E0, f = X.read_td_sticks(os.path.join(HERE, "data", "orca6_tddft_dvb_excerpt.out"))
    k = int(np.argmax(f))
    assert abs(E0[k] - 5.7313) < 2e-3 and abs(f[k] - 1.1709) < 1e-3, (E0[k], f[k])
    sp = X.sticks_to_spectrum([3.5, 4.6], [0.2, 0.8], 0.3)
    assert abs(X.band_metrics(sp["E"], sp["I"], "absorption")["peak_eV"] - 3.5) < 0.01
    # (5) n, k and the command
    ce, xe = X.load_calc_nk(p("refr.json")), X.load_nk(p("nk.txt"))
    assert {"n_o", "k_o", "n_e", "k_e"} <= set(xe)
    q = X.compare_nk(ce, xe)
    assert abs(q["o"]["probe"]["633"]["exp"] - (1.72 + 0.02 * (500 / 633) ** 2)) < 1e-3
    assert abs(q["o"]["d_lam_kmax_nm"] - 10) < 3 and abs(q["birefringence"]["exp"] + 0.06 + 0.02 * (500 / 633) ** 2) < 2e-3
    env = dict(os.environ, MOBILIS_LANG="en", PYTHONPATH=ROOT, PYTHONIOENCODING="utf-8", MPLBACKEND="Agg")
    out = subprocess.run([sys.executable, "-m", "mobility_tool", "exp-compare", "--pl", "pl.csv", "--abs", "abs.txt",
                          "--calc-spectrum", "calc_300K.csv", "--decay", "decay.dat", "--plqy", "0.8", "--calc-rates",
                          "tadf.json", "--nk", "nk.txt", "--calc-nk", "refr.json", "--out", "cmp"], cwd=d,
                         capture_output=True, text=True, encoding="utf-8", env=env, timeout=600)
    assert out.returncode == 0, out.stdout + out.stderr
    for n in ("cmp.json", "cmp_metrics.csv", "cmp_spectra.png", "cmp_decay.png", "cmp_decay_fit.csv", "cmp_nk.png"):
        assert os.path.getsize(p(n)) > 100, n
    J = json.load(open(p("cmp.json"), encoding="utf-8"))
    assert {"absorption", "emission"} <= set(J["bands"]) and J["decay"]["preferred"] == 2 and "k_RISC" in J["rates"]
    assert "stokes_absorption" in J and "o" in J["nk"] and "e" in J["nk"]
    rows = list(csv.DictReader(open(p("cmp_metrics.csv"), encoding="utf-8")))
    assert any(r["group"] == "emission" and r["quantity"] == "peak_eV" and r["calc"] and r["exp"] for r in rows)
    assert "spectrum --broaden" not in out.stdout and "too high" in out.stdout
    bad = subprocess.run([sys.executable, "-m", "mobility_tool", "exp-compare"], cwd=d, capture_output=True,
                         text=True, encoding="utf-8", env=env, timeout=120)
    assert bad.returncode == 2 and "nothing to compare" in bad.stderr
    zh = subprocess.run([sys.executable, "-m", "mobility_tool", "exp-compare", "--pl", "pl.csv", "--calc-spectrum",
                         "calc_300K.csv", "--out", "zh"], cwd=d, capture_output=True, text=True, encoding="utf-8",
                        env=dict(env, MOBILIS_LANG="zh"), timeout=300)
    assert zh.returncode == 0 and "发射谱带 (计算)" in zh.stdout and "偏高" in zh.stdout, zh.stdout
    print("test_v164 ok")


if __name__ == "__main__":
    main()
