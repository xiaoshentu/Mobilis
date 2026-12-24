"""Ablation, roll-off, EQE decomposition and shape descriptors (v1.37.0)."""
import copy
import json
import os
import subprocess
import sys
import tempfile

import numpy as np

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, ROOT)

# child processes: UTF-8 output and English messages unless a test asks for Chinese (Windows, GUI language)
os.environ["PYTHONIOENCODING"] = "utf-8"  # _WINENV
os.environ.setdefault("MOBILIS_LANG", "en")
sys.path.insert(0, os.path.join(ROOT, "tests"))
from mobility_tool import ablation as AB, orientation as OR, rolloff as RO, series as SR  # noqa: E402
from mobility_tool.tvcf import Emitter  # noqa: E402
from test_v67 import STACK, write_log  # noqa: E402

DEMO = os.path.join(ROOT, "examples", "tvcf_demo")
F = [os.path.join(DEMO, x) for x in ("s0.fchk", "s1.fchk", "t1.fchk")]


def main():
    d = tempfile.mkdtemp()
    # ---- ablation
    em = Emitter(*F, soc=0.5, fosc=0.3)
    e_t1 = em.e_t1
    em2 = Emitter(*F, soc=0.5, fosc=0.3, e_s1=em.e_s1 - 0.05, e_t1=e_t1 + 0.03,
                  triplets=[{"name": "T2", "e": em.e_s1 - 0.02, "soc": 2.0}])
    p = em.s1t1
    q = AB.displaced(p)
    assert q.diagonal and np.allclose(q.w_f, p.w_i) and 0.5 < q.lambda_f() / p.lambda_f() < 2.0
    names = [n for n, _, _ in AB.available(em2)]
    assert names == ["duschinsky", "tn", "energies"], names
    assert [n for n, _, _ in AB.available(em)] == ["duschinsky"]
    rows = AB.run(em2, 300.0, {"k_RISC": 1e5})
    by = {r["name"]: r for r in rows}
    assert list(by) == ["full", "duschinsky", "tn", "energies", "minimal"]
    assert abs(by["full"]["ratio_k_RISC"] - 1) < 1e-12 and "k_RISC" in by["full"]["log_err"]
    ref = copy.deepcopy(em2)
    ref.triplets = []
    assert abs(by["tn"]["k_RISC"] / ref.rates(300.0)["k_RISC"] - 1) < 1e-9
    assert abs(by["energies"]["dE_ST_eV"] - (em.e_s1 - em.e_t1)) < 1e-9
    assert by["energies"]["dE_ST_eV"] > by["full"]["dE_ST_eV"] and by["energies"]["k_RISC"] < by["full"]["k_RISC"]
    assert em2.triplets and em2.e_t1 == e_t1 + 0.03                          # the Emitter itself is untouched
    # ---- roll-off
    k = {"k_r": 1e8, "k_nrS": 1e6, "k_isc": 3e7, "k_risc": 1e5, "k_nrT": 1e3}
    c = RO.curve(k)
    assert abs(c["rel"][0] - 1) < 0.01 and np.all(np.diff(c["rel"]) <= 1e-12) and c["rel"][-1] < 0.6
    c0 = RO.curve(k, k_tt=0.0, k_st=0.0)
    assert np.allclose(c0["rel"], 1.0, atol=1e-6)
    fast = RO.curve(dict(k, k_risc=2e6))
    assert RO.j_at(fast, 0.9) > 10 * RO.j_at(c, 0.9) and fast["tau_T_s"] < c["tau_T_s"] / 10
    kS, kT = 1e8 + 1e6 + 3e7, 1e5 + 1e3                                      # τ_T analytic (linear kinetics)
    tau = (0.75 + 0.25 * 3e7 / kS) / (kT - 1e5 * 3e7 / kS)
    assert abs(c["tau_T_s"] / tau - 1) < 1e-6
    Jx = np.array([0.1, 1.0, 10.0, 100.0])
    tgt = RO.curve(k, Jx, k_tt=3e-12, k_st=3e-11)
    ft = RO.fit(k, Jx, tgt["rel"])
    assert abs(np.log10(ft["k_tt"] / 3e-12)) < 0.06 and ft["rms"] < 0.01
    # ---- shape
    sym = ["C"] * 6 + ["H"] * 2
    X = np.array([[x, y, 0.0] for x in (-3.0, 0.0, 3.0) for y in (-1.0, 1.0)] + [[4, 0, 0], [-4, 0, 0]], float)
    sh = OR.shape(sym, X, np.array([1.0, 0.0, 1.0]))
    assert sh["L1"] > sh["L2"] > sh["L3"] == 0 and sh["rms_plane"] < 1e-9 and sh["aspect"] > 2
    assert abs(sh["theta_flat"] - 0.5) < 1e-9 and abs(sh["angle_plane_deg"] - 45) < 1e-6
    assert abs(OR.shape(sym, X, np.array([1.0, 0, 0]))["theta_flat"] - 1) < 1e-12
    # ---- CLI: outcouple ×3 → eqe-series; rolloff; shape; tadf --ablate
    env = dict(os.environ, MOBILIS_LANG="zh")

    def cli(*args):
        r = subprocess.run([sys.executable, "-m", "mobility_tool", *args], cwd=ROOT, capture_output=True, text=True, encoding="utf-8", errors="replace",
                           timeout=600, env=env)
        assert r.returncode == 0, r.stderr[-2000:]
        return r.stdout
    tj = os.path.join(d, "tadf.json")
    out = cli("tadf", "--s0", F[0], "--s1", F[1], "--t1", F[2], "--soc", "0.5", "--fosc", "0.3", "--e-t2", "2.5",
              "--soc-t2", "2.0", "--ablate", "--exp", "k_RISC=1e5", "--out", tj)
    print(out[-1200:])
    js = json.load(open(tj))
    assert "消融分析" in out and [x["name"] for x in js["results"][0]["ablation"]][:2] == ["full", "duschinsky"]
    files = []
    for name, th, ex in (("A", 0.70, 21.0), ("B", 0.85, 26.0), ("C", 0.99, 33.0)):
        p = os.path.join(d, f"{name}_oc.json")
        cli("outcouple", "--stack", STACK, "--lam", "465", "--theta", str(th), "--plqy", "0.97", "--name", name,
            "--exp-eqe", str(ex), "--out", p)
        files.append(p)
    rows, corr = SR.eqe_rows(files)
    assert [r["name"] for r in rows] == ["A", "B", "C"] and abs(corr["spearman"] - 1) < 1e-12
    assert all(0.7 < r["gamma_chi"] < 1.3 for r in rows), [r["gamma_chi"] for r in rows]
    o = cli("eqe-series", *files, "--out", os.path.join(d, "es"))
    assert "γ·χ" in o and os.path.getsize(os.path.join(d, "es.png")) > 5000
    o = cli("rolloff", "--tadf", tj, "--exp", "0.01:30,10:27,100:20", "--plot", os.path.join(d, "ro.png"),
            "--out", os.path.join(d, "ro.csv"))
    assert "J90" in o and "k_TT" in o and os.path.exists(os.path.join(d, "ro.png"))
    logp = os.path.join(d, "s1.log")
    write_log(logp, ["C"] * 6, X[:6], np.array([1.0, 0, 0]))
    o = cli("shape", logp, F[0], "--out", os.path.join(d, "shape.csv"))
    assert "1.000" in o and len(open(os.path.join(d, "shape.csv"), encoding="utf-8-sig").read().splitlines()) == 3
    print("[通过] 消融分析、效率滚降 (稳态、拟合 k_TT)、EQE 拆解汇总、分子形状描述符与命令行")


if __name__ == "__main__":
    main()
