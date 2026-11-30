"""v1.56.0: film-lambda flags unreliable harmonic λ (ratio to four-point, RMSD, top modes) and relabels
topologically equivalent atoms (methyl H) before the normal-mode projection; risc-rank permutation p-values,
state-matching warning when the SOC comes from another calculation, measured ΔE_ST as a descriptor;
batch1-gen --transport (the 11 inputs of the transport pipeline)."""
import json
import os
import subprocess
import sys
import tempfile

import numpy as np

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, ROOT)
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from test_v84 import batch_folder  # noqa: E402

from mobility_tool import decomposition as DC  # noqa: E402
from mobility_tool import filmlambda as FL  # noqa: E402
from mobility_tool import riscrank as RR  # noqa: E402


def cli(*args, cwd=ROOT):
    r = subprocess.run([sys.executable, "-m", "mobility_tool", *args], cwd=cwd, capture_output=True, text=True,
                       encoding="utf-8", errors="replace", env=dict(os.environ, MOBILIS_LANG="zh"))
    assert r.returncode == 0, r.stdout + r.stderr
    return r.stdout


def ethane():
    sym = ["C", "C", "H", "H", "H", "H", "H", "H"]
    X = [[0, 0, 0.765], [0, 0, -0.765]]
    for k in range(3):
        a = 2 * np.pi * k / 3
        X.append([1.02 * np.cos(a), 1.02 * np.sin(a), 1.16])
    for k in range(3):
        a = 2 * np.pi * k / 3 + np.pi / 3
        X.append([1.02 * np.cos(a), 1.02 * np.sin(a), -1.16])
    return sym, np.array(X, float)


def main():
    # ---- equivalent atoms: the three H of each methyl are one class; a relabelled copy is matched back
    sym, X = ethane()
    cls, _ = DC.equivalence_classes(sym, X)
    assert len(set(cls[2:])) == 1 and cls[0] == cls[1]
    m = np.array([12.0, 12.0] + [1.008] * 6)
    perm0 = np.array([0, 1, 3, 4, 2, 5, 6, 7])           # one methyl relabelled (cyclic)
    Y = X[perm0] + 0.01
    perm, r0, r1 = DC.match_equivalent_atoms(X, Y, m, sym)
    # any permutation that brings the copy back onto X up to a rigid motion is fine (here: the other methyl,
    # with a 120° rotation about C–C)
    assert r0 > 0.5 and r1 < 1e-6 and np.allclose(DC.kabsch_align(X, Y[perm], m), X, atol=1e-6)
    # Hessian reordering is consistent with the coordinates
    H = np.arange(24 * 24, dtype=float).reshape(24, 24)
    st = DC.permute_state({"coords": X, "masses": m, "symbols": sym, "hessian": H + H.T}, perm0)
    i, j = 2, 3                                          # atom 2 ← old 3, atom 3 ← old 4
    assert np.allclose(st["hessian"][3 * i:3 * i + 3, 3 * j:3 * j + 3], (H + H.T)[9:12, 12:15])

    with tempfile.TemporaryDirectory() as d:
        # ---- film-lambda: harmonic consistent with four-point → no warning; scaled harmonic → flagged
        folder, _ = batch_folder(d, "MOLA", 1)
        r = FL.species_lambda(folder)["hole"]
        assert 0.67 < r["harmonic_ratio"] < 1.5 and not r.get("harmonic_unreliable") and "rmsd_A" in r
        assert len(r["top_modes"]) == 3
        orig = DC.decompose_reorg

        def fake(a, b, **kw):
            res = orig(a, b, **kw)
            res["lambda_total_normal_modes_meV"] *= 3.0
            return res
        DC.decompose_reorg = fake
        try:
            r = FL.species_lambda(folder)["hole"]
        finally:
            DC.decompose_reorg = orig
        assert r["harmonic_unreliable"] and any("不可信" in n for n in r["notes"]) and r["method"] == "four-point"

        # ---- risc-rank: exact permutation p, state matching, measured ΔE_ST
        assert abs(RR.spearman_p([1, 2, 3, 4], [10, 20, 30, 40]) - 1 / 24) < 1e-12
        assert RR.spearman_p([4, 3, 2, 1], [10, 20, 30, 40]) == 1.0
        w = RR.state_match({"S1": 3.6, "T1": 3.0, "T2": 3.1, "T3": 3.2, "T4": 3.3},
                           {"S1": 3.2, "T1": 3.1, "T2": 3.3, "T3": 3.5})
        assert w and "低于 S1" in w
        assert RR.state_match({"S1": 3.2, "T1": 3.1, "T2": 3.3}, {"S1": 3.25, "T1": 3.12, "T2": 3.31}) is None
        ref = {"A": (3.26, 3.16, 3.27, 3.53, 0.15, 1.12, 0.28), "B": (3.19, 3.15, 3.17, 3.29, 0.26, 0.88, 0.28),
               "C": (3.12, 3.10, 3.24, 3.25, 0.02, 0.63, 0.66), "D": (3.18, 3.10, 3.16, 3.21, 0.05, 0.61, 0.08)}
        args = []
        for n, v in ref.items():
            f = os.path.join(d, f"{n}.txt")
            with open(f, "w") as fh:
                fh.write(f"S1 {v[0]}\nT1 {v[1]}\nT2 {v[2]}\nT3 {v[3]}\nS1, T1, {v[4]}\nS1, T2, {v[5]}\nS1, T3, {v[6]}\n")
            g = os.path.join(d, f"{n}_lev.txt")
            with open(g, "w") as fh:                          # another method: 0.5 eV gap, many triplets below S1
                fh.write(f"S1 {v[0] + 0.5}\nT1 {v[1]}\nT2 {v[2]}\nT3 {v[3]}\nT4 {v[3] + 0.05}\n")
            args += ["--mol", n, g, f]
        o = os.path.join(d, "rr")
        txt = cli("risc-rank", *args, "--k-exp", "A=8e4", "B=4e5", "C=2.29e6", "D=3e5", "--dest-exp", "A=0.17",
                  "B=0.14", "C=0.09", "D=0.13", "--out", o)
        js = json.load(open(o + ".json", encoding="utf-8"))["calc"]
        assert abs(js["ranking"]["-dEST(exp)"]["rho"] - 0.8) < 1e-9 and "p" in js["ranking"]["-dEST"]
        assert all(m_["warnings"] for m_ in js["molecules"]) and "1/24" in txt

        # ---- batch1-gen --transport
        xyz = os.path.join(d, "et.xyz")
        with open(xyz, "w") as fh:
            fh.write("8\n\n" + "".join(f"{s} {a:.4f} {b:.4f} {c:.4f}\n" for s, (a, b, c) in zip(sym, X)))
        cli("batch1-gen", xyz, "--name", "ET", "--outdir", d, "--transport", "--nproc", "48", "--newline", "lf")
        fs = sorted(os.listdir(os.path.join(d, "ET")))
        tags = [f[3:-4] for f in fs]
        assert tags == ["01_S0_optfreq", "04_cation_optfreq", "05_anion_optfreq", "08_cation_at_S0", "09_anion_at_S0",
                        "10_S0_at_cation", "11_S0_at_anion", "12_polar", "17_S0_chelpg", "20_cation_chelpg",
                        "21_anion_chelpg"], tags
        t10 = open(os.path.join(d, "ET", "ET_10_S0_at_cation.gjf"), "rb").read().decode()
        assert "%oldchk=ET_04_cation_optfreq.chk" in t10 and "\r" not in t10 and "nosymm" in t10   # ethane is symmetric
        t01 = open(os.path.join(d, "ET", "ET_01_S0_optfreq.gjf")).read()
        assert "%oldchk" not in t01 and "%nprocshared=48" in t01 and t01.count("\n H ") == 6
        assert "-1 2" in open(os.path.join(d, "ET", "ET_21_anion_chelpg.gjf")).read()
        # film-lambda finds these names (the job tags are the ones it reads)
        assert set(FL.JOBS["hole"]) <= set(tags) and set(FL.JOBS["electron"]) <= set(tags)
    print("test_v93 ok")


if __name__ == "__main__":
    main()
