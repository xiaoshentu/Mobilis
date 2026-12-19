# -*- coding: utf-8 -*-
"""v2.7.0: calibration of computed mobilities against measurements (ml-calib, mlcalib.py). Only the new parts.
(1) consensus baseline: p = 1/(1 + exp(−(2|J|/λ − 1)/0.25)), log μ = p log μ_TLT + (1 − p) log μ_hop; p_tlt wins;
(2) models recover known corrections: a constant offset (scale), a slope (linear), a descriptor effect (ridge, gp);
(3) leave-one-out is honest: the training fit of a noise-only descriptor looks good, the LOO error does not improve
    and the simplest model is kept; with too few data the flexible models are skipped;
(4) jackknife+ intervals cover the truth of new points at about the nominal rate;
(5) a saved model applied to a new table reproduces the predictions of the run;
(6) command line end to end (table, JSON, CSV, parity figure, Chinese messages)."""
import csv
import json
import math
import os
import subprocess
import sys
import tempfile
from pathlib import Path

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
sys.path.insert(0, ROOT)
TMP = Path(tempfile.mkdtemp())


def table(path, rows, cols):
    with open(path, "w", newline="", encoding="utf-8") as fh:
        w = csv.writer(fh)
        w.writerow(cols)
        for r in rows:
            w.writerow(["" if v is None else v for v in r])
    return path


def main():
    from mobility_tool import mlcalib as M
    # (1) consensus
    p = table(TMP / "cons.csv", [("a", 1.0, 10.0, 0.1, 2.0, None), ("b", 1.0, 10.0, 0.1, 0.5, None),
                                 ("c", 1.0, 10.0, 0.1, 0.5, 0.9), ("d", 1.0, None, 0.3, None, None)],
              ["name", "mu_exp", "mu_tlt", "mu_hop", "j_over_lambda", "p_tlt"])
    rows, cols, nc = M.read_table(p)
    z, how = M.physics_baseline(rows)
    pa = M.p_from_ratio(2.0)
    assert abs(z[0] - (pa * 1 + (1 - pa) * -1)) < 1e-12 and pa > 0.98
    assert abs(z[1] - (M.p_from_ratio(0.5) * 1 + (1 - M.p_from_ratio(0.5)) * -1)) < 1e-12 and z[1] < -0.7
    assert abs(z[2] - (0.9 * 1 + 0.1 * -1)) < 1e-12
    assert abs(z[3] - math.log10(0.3)) < 1e-12 and how == "consensus, mu_hop"
    # (2) known corrections
    rng = np.random.default_rng(3)
    n = 30
    zc = rng.uniform(-2, 1.3, n)
    f1, f2 = rng.normal(0, 1, n), rng.normal(0, 1, n)
    y_off = zc + 0.4 + rng.normal(0, 0.05, n)
    y_lin = 0.6 * zc - 0.2 + rng.normal(0, 0.05, n)
    y_des = zc + 0.1 + 0.35 * f1 + rng.normal(0, 0.05, n)
    mk = lambda y, name: table(TMP / name, [(f"m{i}", 10 ** y[i], 10 ** zc[i], f1[i], f2[i]) for i in range(n)],  # noqa
                               ["name", "mu_exp", "mu_calc", "desc1", "noise"])
    q = lambda *a: None  # noqa: E731
    r_off = M.run(mk(y_off, "off.csv"), log=q)
    assert abs(r_off["models"]["scale"]["params"]["b"] - 0.4) < 0.03 and r_off["selected"] in ("scale", "linear")
    r_lin = M.run(mk(y_lin, "lin.csv"), log=q)
    pl = r_lin["models"]["linear"]["params"]
    assert abs(pl["a"] - 0.6) < 0.03 and abs(pl["b"] + 0.2) < 0.05 and r_lin["selected"] in ("linear", "ridge", "gp")
    r_des = M.run(mk(y_des, "des.csv"), log=q)
    assert r_des["selected"] in ("ridge", "gp"), r_des["selected"]
    w = r_des["models"]["ridge"]["params"]["w"]
    assert abs(w[1]) > 5 * abs(w[2])                        # desc1 matters, noise does not
    assert r_des["models"]["ridge"]["loo"]["mae"] < 0.5 * r_des["models"]["raw"]["loo"]["mae"]
    ell = r_des["models"]["gp"]["params"]["ell"]
    assert ell[1] < ell[2]                                  # ARD: shorter length scale for the relevant descriptor
    # (3) honesty: only noise descriptors, offset-free truth
    y_null = zc + rng.normal(0, 0.2, n)
    r_null = M.run(table(TMP / "null.csv", [(f"m{i}", 10 ** y_null[i], 10 ** zc[i], f2[i], rng.normal()) for i in range(n)],
                         ["name", "mu_exp", "mu_calc", "noise1", "noise2"]), log=q)
    assert r_null["selected"] in ("raw", "scale"), r_null["selected"]
    few = M.run(table(TMP / "few.csv", [(f"m{i}", 10 ** y_off[i], 10 ** zc[i], f1[i]) for i in range(5)],
                      ["name", "mu_exp", "mu_calc", "desc1"]), log=q)
    assert set(few["models"]) == {"raw", "scale"}
    # (4) coverage of jackknife+ on new points
    hits, tot = 0, 0
    for rep in range(6):
        rr = np.random.default_rng(100 + rep)
        zz = rr.uniform(-2, 1, 40)
        yy = zz + 0.3 + rr.normal(0, 0.25, 40)
        rows_ = [(f"t{i}", 10 ** yy[i], 10 ** zz[i]) for i in range(25)] + \
            [(f"n{i}", None, 10 ** zz[i]) for i in range(25, 40)]
        res = M.run(table(TMP / f"cov{rep}.csv", rows_, ["name", "mu_exp", "mu_calc"]), models=["scale"],
                    coverage=0.8, log=q)
        for k, pr in enumerate(res["predictions"]):
            t = 10 ** yy[25 + k]
            hits += pr["lo"] <= t <= pr["hi"]
            tot += 1
    assert 0.65 <= hits / tot <= 0.97, hits / tot
    # (5) saved model
    res = M.run(table(TMP / "app.csv", [(f"m{i}", 10 ** y_des[i], 10 ** zc[i], f1[i], f2[i]) for i in range(n)] +
                      [("new", None, 1.0, 0.5, 0.0)], ["name", "mu_exp", "mu_calc", "desc1", "noise"]), log=q)
    model = res["_model"]
    mpath = TMP / "model.json"
    mpath.write_text(json.dumps({"model": model}), encoding="utf-8")
    out, how, qq = M.apply_model(M.load_model(mpath), table(TMP / "new.csv", [("new", None, 1.0, 0.5, 0.0)],
                                                           ["name", "mu_exp", "mu_calc", "desc1", "noise"]))
    assert abs(math.log10(out[0]["mu_pred"] / res["predictions"][0]["mu_pred"])) < 1e-9
    assert out[0]["lo"] < out[0]["mu_pred"] < out[0]["hi"]
    # (6) command line
    env = dict(os.environ, PYTHONPATH=ROOT)
    pr = subprocess.run([sys.executable, "-m", "mobility_tool", "--lang", "zh", "ml-calib", str(TMP / "app.csv"),
                         "--out", str(TMP / "cli")], env=env, capture_output=True, text=True, timeout=600)
    assert pr.returncode == 0, pr.stderr
    assert "留一交叉验证" in pr.stdout and "选用" in pr.stdout and "预测" in pr.stdout, pr.stdout
    j = json.loads((TMP / "cli.json").read_text(encoding="utf-8"))
    assert j["selected"] in j["models"] and "model" in j and len(j["predictions"]) == 1
    assert (TMP / "cli.csv").exists() and (TMP / "cli_parity.png").stat().st_size > 10000
    pr = subprocess.run([sys.executable, "-m", "mobility_tool", "ml-calib", str(TMP / "new.csv"), "--apply",
                         str(TMP / "cli.json")], env=env, capture_output=True, text=True, timeout=600)
    assert pr.returncode == 0 and "applied" in pr.stdout, pr.stderr
    print("test_v167 ok")


if __name__ == "__main__":
    main()
