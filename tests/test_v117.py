# -*- coding: utf-8 -*-
"""v1.71.0: tg-fit (two-line, R²–T hill tops of Lin 2021, Patrone hyperbola, bootstrap) and tg-calib.

Independent checks: a synthetic ρ(T) with known glass and melt slopes crossing at 400 K and a smooth transition
(hyperbola of width 20 K) plus noise: every method finds Tg within 12 K, the hyperbola within 6 K and its slopes
within 10 %; the R²–T windows lie on the two sides of 400 K; the bootstrap error is positive and small; a pure
straight line gives no R²–T fit. tg-calib reproduces numpy's least squares and an exact shift, and its
leave-one-out error is larger than the in-sample error. The commands write JSON / PNG in English and Chinese."""
import csv
import json
import os
import subprocess
import sys
import tempfile
from pathlib import Path

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
sys.path.insert(0, ROOT)
sys.path.insert(0, HERE)
os.environ["PYTHONIOENCODING"] = "utf-8"  # _WINENV
os.environ.setdefault("MOBILIS_LANG", "en")
os.environ.setdefault("MPLBACKEND", "Agg")
TMP = Path(tempfile.mkdtemp())


def _run(args, lang="en", cwd=None):
    env = dict(os.environ, MOBILIS_LANG=lang, PYTHONIOENCODING="utf-8", MPLBACKEND="Agg")
    p = subprocess.run([sys.executable, "-m", "mobility_tool"] + args, cwd=cwd or ROOT, capture_output=True, text=True,
                       encoding="utf-8", env=env, timeout=600)
    return p

from mobility_tool import tgfit as TG  # noqa: E402


def synth(seed=4, noise=4e-4, tg=400.0):
    T = np.arange(100.0, 800.1, 5.0)
    rho = TG._hyp(T, 1.10, 3.0e-4, 4.0e-4, tg, np.log(20.0 ** 2))
    rho = rho + np.random.default_rng(seed).normal(0, noise, len(T))
    return T, rho


def test_methods():
    T, r = synth()
    res = TG.analyse(T, r, (150.0, 200.0, 250.0), n_boot=60)
    m = res["methods"]
    for k in ("two-line", "r2", "hyperbola"):
        assert m[k] is not None, k
        assert abs(m[k]["Tg_K"] - 400) < 12, (k, m[k]["Tg_K"])
    h = m["hyperbola"]
    assert abs(h["Tg_K"] - 400) < 6
    assert abs(h["slope_glass"] / -3.0e-4 - 1) < 0.1 and abs(h["slope_melt"] / -7.0e-4 - 1) < 0.1
    f = m["r2"]
    assert f["glass_range_K"][1] < 400 + 30 and f["melt_range_K"][0] > 400 - 30
    assert f["R2_valley"] < min(f["R2_glass"], f["R2_melt"])
    assert all(s["fit"] for s in res["r2_scan"])
    for k in ("two-line", "r2", "hyperbola"):
        sd = m[k]["Tg_sd_K"]
        assert sd is not None and 0 < sd < 15, (k, sd)
    line = np.linspace(1.2, 1.0, len(T))
    assert TG.fit_r2(T, line, 200) is None                    # parallel glass and melt lines: no crossing
    print("tg methods: " + ", ".join(f"{k} {m[k]['Tg_K']:.1f}±{m[k]['Tg_sd_K']:.1f} K" for k in m))


def test_calib():
    pairs = [("a", 420, 360), ("b", 450, 380), ("c", 480, 405), ("d", 500, 418), ("e", 440, 377)]
    cal = TG.calibrate(pairs)
    b, a = np.polyfit([p[1] for p in pairs], [p[2] for p in pairs], 1)
    assert abs(cal["a"] - a) < 1e-8 and abs(cal["b"] - b) < 1e-10
    assert cal["LOO_MAE_K"] >= cal["MAE_fit_K"]
    two = TG.calibrate([("x", 400, 350), ("y", 420, 370)])
    assert two["b"] == 1.0 and abs(two["a"] + 50) < 1e-9 and two["MAE_fit_K"] < 1e-9
    pr = TG.read_pairs(["m=413C:66C", "430=371"])
    assert abs(pr[0][1] - 686.15) < 1e-9 and abs(pr[0][2] - 339.15) < 1e-9 and pr[1][1:] == (430.0, 371.0)
    print(f"tg-calib: a = {cal['a']:.2f}, b = {cal['b']:.3f}, LOO {cal['LOO_MAE_K']:.1f} K")


def test_cli():
    T, r = synth(seed=9)
    f = TMP / "rho.csv"
    with open(f, "w") as fh:
        fh.write("# T rho\n")
        for t, x in zip(T, r):
            fh.write(f"{t},{x}\n")
    p = _run(["tg-fit", str(f), "--window", "150,200", "--bootstrap", "30", "--out", str(TMP / "A")])
    assert p.returncode == 0, p.stderr
    assert "R²–T" in p.stdout and (TMP / "A.png").exists()
    js = json.load(open(TMP / "A.json", encoding="utf-8"))
    assert abs(js["methods"]["r2"]["Tg_K"] - 400) < 12
    bj = TMP / "bulk.json"
    json.dump({"rho_T_cooling": [[t, x] for t, x in zip(T, r)]}, open(bj, "w"))
    p = _run(["tg-fit", str(bj), "--bootstrap", "0", "--out", str(TMP / "B")])
    assert p.returncode == 0, p.stderr
    p = _run(["tg-calib", "--ref", f"{TMP / 'A.json'}=350", f"{TMP / 'B.json'}=352", "c=450:390", "d=480:405",
              "--predict", "430", "--out", str(TMP / "cal")])
    assert p.returncode == 0, p.stderr
    assert "leave-one-out" in p.stdout and (TMP / "cal.png").exists()
    z = _run(["--lang", "zh", "tg-calib", "--ref", "400=350", "420=372", "--out", str(TMP / "calz")])
    assert z.returncode == 0, z.stderr
    assert "留一" in z.stdout, z.stdout
    zf = _run(["--lang", "zh", "tg-fit", str(f), "--bootstrap", "0", "--out", str(TMP / "C")])
    assert zf.returncode == 0 and "双线" in zf.stdout, zf.stdout
    bad = _run(["tg-calib", "--ref", "400"])
    assert bad.returncode != 0
    print("tg commands ok")


def main():
    test_methods()
    test_calib()
    test_cli()


if __name__ == "__main__":
    main()
    print("test_v117 ok")
