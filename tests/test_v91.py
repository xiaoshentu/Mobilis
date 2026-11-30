"""v1.54.0: program versions (Gaussian revision and platform from .log / .fchk, ORCA version) in status and
emitter-report, with a warning when one molecule mixes Gaussian revisions; risc-rank (k_RISC ranking of a series
from computed levels and S1–Tn SOC: Marcus channels, triplet pre-equilibrium, λ scan, Spearman ρ, descriptors,
reference set and what-if values)."""
import json
import os
import subprocess
import sys
import tempfile

import numpy as np

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, ROOT)
os.environ["PYTHONIOENCODING"] = "utf-8"
os.environ.setdefault("MOBILIS_LANG", "en")
from mobility_tool import emitreport as ER  # noqa: E402
from mobility_tool import jobstatus as JS  # noqa: E402
from mobility_tool import riscrank as RR  # noqa: E402
from mobility_tool.mobility import HBAR_EVS, KB_EV  # noqa: E402


def cli(*args, cwd=ROOT):
    r = subprocess.run([sys.executable, "-m", "mobility_tool", *args], cwd=cwd, capture_output=True, text=True,
                       encoding="utf-8", errors="replace")
    assert r.returncode == 0, r.stdout + r.stderr
    return r.stdout


def glog(path, rev="A.03", plat="EM64W", body=""):
    with open(path, "w") as fh:
        fh.write(f" Gaussian 16:  {plat}-G16Rev{rev} 17-Dec-2016\n Gaussian 16, Revision {rev},\n{body}"
                 " Elapsed time:       0 days  1 hours  0 minutes  0.0 seconds.\n Normal termination of Gaussian 16 at x.\n"
                 * 1)


def td_log(path, S, T):
    body = "".join(f" Excited State   {i + 1}:      Singlet-A      {e:.4f} eV  300.00 nm  f=0.1000  <S**2>=0.000\n"
                   for i, e in enumerate(S))
    body += "".join(f" Excited State   {i + 1 + len(S)}:      Triplet-A      {e:.4f} eV  300.00 nm  f=0.0000  <S**2>=2.000\n"
                    for i, e in enumerate(T))
    glog(path, "C.01", "ES64L", " Entering Link 1\n" + body)


def main():
    # ---- versions
    with tempfile.TemporaryDirectory() as d:
        glog(os.path.join(d, "a.log"), "A.03", "EM64W")
        glog(os.path.join(d, "b.log"), "C.01", "ES64L")
        assert JS.file_version(os.path.join(d, "a.log")) == "G16 A.03 (Windows)"
        assert JS.file_version(os.path.join(d, "b.log")) == "G16 C.01 (Linux)"
        with open(os.path.join(d, "c.fchk"), "w") as fh:
            fh.write("title\nSP RB3LYP 6-31G\nGaussian Version                           C   N=           2\n"
                     "ES64L-G16RevC.01\n")
        assert JS.file_version(os.path.join(d, "c.fchk")) == "G16 C.01 (Linux)"
        with open(os.path.join(d, "o.out"), "w") as fh:
            fh.write("   Program Version 6.1.1 -  RELEASE  -\n")
        assert JS.file_version(os.path.join(d, "o.out")) == "ORCA 6.1.1"
        # status: a molecule whose S0 (Windows A.03) and S1 (Linux C.01) differ
        mol = os.path.join(d, "jobs", "MOL")
        os.makedirs(mol)
        for k, (rev, pl) in {"01_S0_optfreq": ("A.03", "EM64W"), "02_S1_optfreq": ("C.01", "ES64L")}.items():
            with open(os.path.join(mol, f"MOL_{k}.gjf"), "w") as fh:
                fh.write(f"%chk=MOL_{k}.chk\n#p sp b3lyp/6-31g\n\nt\n\n0 1\n C 0 0 0\n\n")
            glog(os.path.join(mol, f"MOL_{k}.log"), rev, pl)
        out = cli("status", os.path.join(d, "jobs"))
        assert "G16 A.03" in out and "G16 C.01" in out and "01" in out, out
        assert "Mixed Gaussian revisions" in out or "Gaussian 版本混用" in out, out
        csv = open(os.path.join(d, "jobs", "job_status.csv"), encoding="utf-8-sig").read()
        assert csv.splitlines()[0].split(",")[3] == "version" and "G16 C.01 (Linux)" in csv
        # emitter-report helper
        assert ER.version_warning({"S0": "G16 A.03 (Windows)", "S1": "G16 C.01 (Linux)", "T1": "G16 A.03 (Windows)"})
        assert ER.version_warning({"S0": "G16 C.01 (Linux)", "S1": "G16 C.01 (Windows)"}) is None

    # ---- risc-rank: the Marcus channel and the triplet pre-equilibrium
    T = 300.0
    kt = KB_EV * T
    lv = {"S1": 3.0, "T1": 2.9, "T2": 3.05}
    sc = {"T1": 0.3, "T2": 1.0}
    r = RR.channel_rates(lv, sc, 0.1, T)
    w = np.exp(-np.array([0.0, 0.15]) / kt)
    p = w / w.sum()
    k1 = 2 * np.pi / HBAR_EVS * (0.3 * RR.CM_TO_EV) ** 2 / 3 / np.sqrt(4 * np.pi * 0.1 * kt) * np.exp(-(0.1 + 0.1) ** 2 / (4 * 0.1 * kt))
    assert abs(r["T1"]["k"] / k1 - 1) < 1e-12 and abs(r["T1"]["p"] - p[0]) < 1e-12
    assert abs(r["k_RISC"] - (p[0] * r["T1"]["k"] + p[1] * r["T2"]["k"])) < 1e-9 * r["k_RISC"]
    assert abs(sum(r["share"].values()) - 1) < 1e-12 and abs(r["T2"]["dG_eV"] + 0.05) < 1e-12
    # Spearman with ties
    assert RR.spearman([1, 2, 3, 4], [10, 20, 30, 40]) == 1.0 and RR.spearman([1, 2, 3], [3, 2, 1]) == -1.0
    assert abs(RR.spearman([1, 1, 2], [1, 2, 3]) - 0.8660254) < 1e-6

    # ---- command line: computed levels (Gaussian TD(50-50) logs), SOC from reference tables, what-if, descriptors
    ref = {"A": (3.26, 3.16, 3.27, 3.53, 0.15, 1.12, 0.28), "B": (3.19, 3.15, 3.17, 3.29, 0.26, 0.88, 0.28),
           "C": (3.12, 3.10, 3.24, 3.25, 0.02, 0.63, 0.66), "D": (3.18, 3.10, 3.16, 3.21, 0.05, 0.61, 0.08)}
    kexp = {"A": 8.0e4, "B": 4.0e5, "C": 2.29e6, "D": 3.0e5}
    with tempfile.TemporaryDirectory() as d:
        args = []
        for n, v in ref.items():
            with open(os.path.join(d, f"{n}_ref.txt"), "w") as fh:
                fh.write(f"S1 {v[0]}\nT1 {v[1]}\nT2 {v[2]}\nT3 {v[3]}\nS1, T1, {v[4]}\nS1, T2, {v[5]}\nS1, T3, {v[6]}\n")
            td_log(os.path.join(d, f"{n}_td.log"), [v[0] + 0.1, v[0] + 0.5], [v[1] + 0.1, v[2] + 0.1, v[3] + 0.1])
            args += ["--mol", n, os.path.join(d, f"{n}_td.log")]
        o = os.path.join(d, "rr")
        txt = cli("risc-rank", *args, "--ref", *[f"{n}={os.path.join(d, n + '_ref.txt')}" for n in ref],
                  "--k-exp", *[f"{n}={v}" for n, v in kexp.items()], "--out", o)
        js = json.load(open(o + ".json", encoding="utf-8"))
        c = js["calc"]
        assert c["exp_order"] == ["A", "D", "B", "C"]
        # levels shifted uniformly by 0.1 eV: same gaps → same rates as the reference set
        for m1, m2 in zip(c["molecules"], js["reference"]["molecules"]):
            assert abs(m1["rates"]["0.1"]["k_RISC"] / m2["rates"]["0.1"]["k_RISC"] - 1) < 1e-9
        assert c["ranking"]["-dEST"]["rho"] == 1.0                       # ΔE_ST alone ranks this series
        assert c["ranking"]["lambda=0.1"]["rho"] < 0.5                    # the SOC-weighted Marcus channels do not
        assert "Spearman" in txt and os.path.exists(o + ".md")
        # what-if: T2 of C placed at S1
        cli("risc-rank", *args, "--ref", *[f"{n}={os.path.join(d, n + '_ref.txt')}" for n in ref], "--k-exp",
            *[f"{n}={v}" for n, v in kexp.items()], "--set", "C:T2=3.22", "--out", o)
        c2 = json.load(open(o + ".json", encoding="utf-8"))["calc"]
        kC = [m for m in c2["molecules"] if m["name"] == "C"][0]["rates"]["0.1"]["k_RISC"]
        kC0 = [m for m in c["molecules"] if m["name"] == "C"][0]["rates"]["0.1"]["k_RISC"]
        assert kC > 3 * kC0
    print("test_v91 ok")


if __name__ == "__main__":
    main()
