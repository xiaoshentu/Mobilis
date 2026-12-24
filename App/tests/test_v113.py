"""v1.69: theta-calib (calibration of computed Θ on measured Θ) and the shared --eht-scale of diagnose / tlt / kmc / ceds."""
import json
import os
import re
import subprocess
import sys
import tempfile

os.environ["PYTHONIOENCODING"] = "utf-8"  # _WINENV
os.environ.setdefault("MOBILIS_LANG", "en")

import numpy as np

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, ROOT)
CIF = os.path.join(ROOT, "tests", "data", "pentacene_RT.cif")


def _run(args, cwd=ROOT):
    env = dict(os.environ, PYTHONPATH=ROOT, MOBILIS_LANG="en", PYTHONIOENCODING="utf-8", MPLBACKEND="Agg")
    r = subprocess.run([sys.executable, "-m", "mobility_tool", *args], cwd=cwd, env=env, capture_output=True,
                       text=True, encoding="utf-8")
    return r


def test_theta_calibration_math():
    from mobility_tool import thetacalib as TC
    assert abs(TC.S_of(2 / 3)) < 1e-12 and abs(TC.S_of(1.0) + 0.5) < 1e-12
    assert abs(TC.theta_of(TC.S_of(0.83)) - 0.83) < 1e-12
    assert TC.as_theta("92") == 0.92 and TC.as_theta("0.92") == 0.92
    # exact data: S_exp = 0.8 S_calc → k = 0.8, zero leave-one-out error, isotropy kept
    tc = [0.90, 0.95, 0.99]
    te = [float(TC.theta_of(0.8 * TC.S_of(t))) for t in tc]
    r = TC.calibrate([(f"m{i}", a, b) for i, (a, b) in enumerate(zip(tc, te))], [("new", 2 / 3), ("x", 0.97)])
    assert abs(r["k"] - 0.8) < 1e-12 and r["loo_rms"] < 1e-12 and abs(r["spearman_rho"] - 1) < 1e-12
    assert abs(r["predictions"][0]["theta_cal"] - 2 / 3) < 1e-12
    assert abs(r["predictions"][1]["theta_cal"] - (2 / 3 + 0.8 * (0.97 - 2 / 3))) < 1e-12
    # k = Σ S_exp S_calc / Σ S_calc² and the leave-one-out error by hand
    refs = [("A", 0.97, 0.92), ("B", 0.98, 0.94), ("C", 0.99, 0.976)]
    Sc = TC.S_of([x[1] for x in refs]); Se = TC.S_of([x[2] for x in refs])
    r = TC.calibrate(refs)
    assert abs(r["k"] - (Sc @ Se) / (Sc @ Sc)) < 1e-12
    k0 = (Sc[1:] @ Se[1:]) / (Sc[1:] @ Sc[1:])
    assert abs(r["references"][0]["loo_error"] - (float(TC.theta_of(k0 * Sc[0])) - 0.92)) < 1e-12
    # one reference: no LOO, a note; linear needs 4; saturation note
    r1 = TC.calibrate([("A", 0.97, 0.92)])
    assert r1["loo_rms"] is None and any("leave-one-out" in w for w in r1["warnings"])
    try:
        TC.calibrate(refs, model="linear")
        raise AssertionError("linear with 3 references must fail")
    except ValueError:
        pass
    r4 = TC.calibrate(refs + [("D", 0.80, 0.75)], model="linear")
    assert r4["model"] == "linear" and len(r4["references"]) == 4
    rs = TC.calibrate([("A", 0.990, 0.92), ("B", 0.995, 0.97)])
    assert any("almost equal" in w for w in rs["warnings"])


def test_theta_calib_command():
    with tempfile.TemporaryDirectory() as d:
        for n, t in (("A", 0.97), ("B", 0.98), ("C", 0.99), ("P1", 0.95)):
            json.dump({"theta": t}, open(os.path.join(d, f"{n}_theta.json"), "w"))
        r = _run(["theta-calib", "--ref", "A_theta.json=92", "B_theta.json=0.94", "C_theta.json=97.6",
                  "--predict", "P1_theta.json", "--out", "cal.json", "--write-dir", "cal"], cwd=d)
        assert r.returncode == 0, r.stdout + r.stderr
        assert "S_exp = 0.891" in r.stdout and "prediction" in r.stdout and not re.search(r"[一-鿿]", r.stdout)
        cal = json.load(open(os.path.join(d, "cal.json"), encoding="utf-8"))
        p1 = json.load(open(os.path.join(d, "cal", "P1_theta_cal.json"), encoding="utf-8"))
        assert abs(p1["theta"] - (2 / 3 + cal["k"] * (0.95 - 2 / 3))) < 1e-9 and p1["uncertainty"] == cal["loo_rms"]
        o = _run(["outcouple", "--stack", "glass / ITO 100 / NPB 40 / EML 20 / TPBi 40 / LiF 1 / Al", "--lam", "455",
                  "--theta-json", os.path.join("cal", "P1_theta_cal.json")], cwd=d)
        assert o.returncode == 0 and f"Θ = {p1['theta']:.3f}" in o.stdout, o.stdout + o.stderr
        with open(os.path.join(d, "t.csv"), "w", encoding="utf-8") as fh:
            fh.write("name,theta_calc,theta_exp\nA,A_theta.json,92\nB,0.98,94\nX,P1_theta.json,\n")
        t = _run(["theta-calib", "--table", "t.csv"], cwd=d)
        assert t.returncode == 0 and "X" in t.stdout and "2 reference emitters" in t.stdout, t.stdout + t.stderr
        z = _run(["--lang", "zh", "theta-calib", "--ref", "0.97=0.92", "0.98=0.94"], cwd=d)
        assert "留一法" in z.stdout, z.stdout
        bad = _run(["theta-calib", "--ref", "0.97"], cwd=d)
        assert bad.returncode != 0


def test_eht_scale_shared():
    from mobility_tool import ehtscale as ES
    from mobility_tool.diagnose import K_EHT
    assert K_EHT == ES.K_EHT_BENCH == ES.K_EHT_DEFAULT == {"hole": 2.27, "electron": 2.67}      # v2.14.1
    assert ES.parse("1") == {"hole": 1.0, "electron": 1.0} and ES.parse("bench") == ES.K_EHT_BENCH
    assert ES.parse("2.5") == {"hole": 2.5, "electron": 2.5} and ES.parse("2.9,2.1") == {"hole": 2.9, "electron": 2.1}
    for bad in ("foo", "0", "1,2,3"):
        try:
            ES.parse(bad)
            raise AssertionError(bad)
        except ValueError:
            pass
    # tlt: default unchanged, bench scales the tight-binding bandwidth by k_h exactly
    r1 = _run(["tlt", CIF, "--carrier", "hole", "--realizations", "4"])
    rb = _run(["tlt", CIF, "--carrier", "hole", "--realizations", "4", "--eht-scale", "bench"])
    assert r1.returncode == 0 and rb.returncode == 0, r1.stderr + rb.stderr
    bw = lambda s: float(re.search(r"bandwidth ([\d.]+) meV", s).group(1))
    assert "couplings:" not in r1.stdout and "k_h = 2.27" in rb.stdout
    assert abs(bw(rb.stdout) / bw(r1.stdout) - 2.27) < 0.01
    # ceds EHT surfaces with the same k reproduce the diagnose couplings
    from mobility_tool.ceds import CEDS, EHTSurface
    from mobility_tool.crystal import find_molecules, read_cif
    crys = read_cif(CIF)
    ce = CEDS(crys, find_molecules(crys), cutoff=4.0, frame="all")
    s = EHTSurface(ce.sym, ce.Y)
    q = np.array([ce.pairs[0]["q0"]])
    v1 = float(s(q, "hole")[0])
    s.k = ES.parse("bench")
    assert abs(float(s(q, "hole")[0]) - 2.27 * v1) < 1e-9


if __name__ == "__main__":
    test_theta_calibration_math()
    test_theta_calib_command()
    test_eht_scale_shared()
    print("ok")
