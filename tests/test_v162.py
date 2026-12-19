# -*- coding: utf-8 -*-
"""v2.2.0: conformational term.
(1) rotatable torsions frozen in the partial relaxation (TAPC: 6 N–aryl + 2 aryl–C(sp³); mCP: 2 N–aryl);
(2) site-conf --export --relax writes *_rlx jobs (opt=modredundant with the frozen torsions, ions with geom=check)
    and pop=chelpg on all jobs; --extend-molecules adds new molecules where the EHT distribution has gaps;
(3) polarize(): identical Δq in every conformer → zero correction; one conformer with a localized Δq → nonzero
    correction for that conformer only; env source keeps only the induction part;
(4) sampling_report(): standard error falls as 1/√n, molecules_needed follows;
(5) CLI --calibrate with --conf-source relax --conf-polarize on fabricated outputs: JSON blocks relax, polarize,
    sampling."""
import csv
import glob
import json
import os
import subprocess
import sys
import tempfile

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
sys.path.insert(0, ROOT)
CASE = os.path.join(ROOT, "mobility_tool", "cases", "mcp")
GRO = os.path.join(CASE, "md", "mCP_bulk_frames.gro")
H2EV = 27.211386245988


def run(args, cwd, ok=True):
    r = subprocess.run([sys.executable, "-m", "mobility_tool"] + args, cwd=cwd, capture_output=True, text=True,
                       encoding="utf-8", env=dict(os.environ, MOBILIS_LANG="en", PYTHONPATH=ROOT,
                                                  PYTHONIOENCODING="utf-8", OPENBLAS_NUM_THREADS="1"), timeout=900)
    if ok:
        assert r.returncode == 0, r.stdout[-2000:] + r.stderr[-2000:]
    return r


def fake_log(path, energy, sym, q):
    with open(path, "w") as fh:
        fh.write(" Entering Gaussian System\n")
        fh.write(f" SCF Done:  E(RB3LYP) =  {energy:.8f}     A.U. after   12 cycles\n")
        fh.write(" ESP charges:\n               1\n")
        for k, (s, x) in enumerate(zip(sym, q)):
            fh.write(f"     {k + 1}  {s}   {x: .6f}\n")
        fh.write(f" Sum of ESP charges = {sum(q): .5f}\n Normal termination of Gaussian 16\n")


def torsions():
    from mobility_tool import filmconf as FCF, filmexc as FE
    from mobility_tool.bench import molecule_from_file
    s, Y = molecule_from_file(os.path.join(HERE, "data", "TAPC_S0_B3LYP.xyz"))
    d = FCF.rotatable_dihedrals(s, Y)
    kinds = sorted(tuple(sorted((s[b], s[c]))) for _, b, c, _ in d)
    assert kinds == [("C", "C")] * 2 + [("C", "N")] * 6, kinds
    sp = FE.load_species(os.path.join(CASE, "mCP"))
    assert len(FCF.rotatable_dihedrals(sp["symbols"], sp["Y"])) == 2


def export(d):
    exp = os.path.join(d, "conf")
    g = ["site-conf", "--gro", GRO, "--frames", "2", "--species", "mCP=" + os.path.join(CASE, "mCP"), "--quiet"]
    run(g + ["--export", exp, "--n-conf", "4", "--repeat-frames", "2", "--relax", "--out", "s"], d)
    rows = list(csv.DictReader(open(os.path.join(exp, "conformers.csv"))))
    assert len(rows) == 8 and len({r["mol"] for r in rows}) == 4
    t = open(os.path.join(exp, "conf_000", "neutral_rlx.gjf")).read()
    assert "opt=(modredundant" in t and "pop=chelpg" in t and t.count(" F\n") == 2, t[:400]
    t = open(os.path.join(exp, "conf_000", "cation_rlx.gjf")).read()
    assert "%oldchk=neutral_rlx.chk" in t and "geom=check" in t and "\n1 2\n" in t
    assert "pop=chelpg" in open(os.path.join(exp, "conf_000", "neutral.gjf")).read()
    assert "neutral_rlx" in open(os.path.join(exp, "run_all_conf.bat"), encoding="gbk").read()
    r = run(g + ["--export", exp, "--extend-molecules", "3", "--repeat-frames", "2", "--out", "s"], d)
    rows2 = list(csv.DictReader(open(os.path.join(exp, "conformers.csv"))))
    new = {r_["mol"] for r_ in rows2[8:]}
    assert len(rows2) == 14 and len(new) == 3 and not new & {r_["mol"] for r_ in rows}, r.stdout[-800:]
    assert "new molecules" in r.stdout, r.stdout[-800:]
    r = run(g + ["--export", exp, "--extend-molecules", "1", "--extend-frames", "1"], d, ok=False)
    assert r.returncode != 0 and "cannot be used together" in (r.stdout + r.stderr)
    return exp


def fabricate(exp, sp, localized=None, rng=None):
    """Outputs for every conformer: IP from the EHT HOMO plus noise; Δq(cation) = species Δq (or, for conformer
    `localized`, the Δq moved onto the first half of the atoms)."""
    sym = sp["symbols"]
    q0 = np.asarray(sp["q0"])
    dq = np.asarray(sp["dq"]["cation"])
    rows = list(csv.DictReader(open(os.path.join(exp, "conformers.csv"))))
    for r in rows:
        c = int(r["conf"])
        dd = os.path.join(exp, f"conf_{c:03d}")
        ip = 6.0 + 0.8 * (-float(r["eHOMO_EHT_eV"]) - 11.5) + (0 if rng is None else rng.normal(0, 0.02))
        v = dq.copy()
        if c == localized:
            v = np.zeros_like(dq)
            v[: len(v) // 2] = 1.0 / (len(v) // 2)
        for sfx in ("", "_rlx"):
            e0 = -1000.0 + 0.01 * c
            fake_log(os.path.join(dd, "neutral" + sfx + ".log"), e0, sym, q0)
            fake_log(os.path.join(dd, "cation" + sfx + ".log"), e0 + (ip - (0.05 if sfx else 0)) / H2EV, sym, q0 + v)


def polarize(exp):
    from mobility_tool import filmconf as FCF, filmexc as FE
    from mobility_tool.morphology import read_gro
    sp = {"mCP": FE.load_species(os.path.join(CASE, "mCP"))}
    frames = read_gro(GRO)[-2:]
    fabricate(exp, sp["mCP"])
    confs = FCF.read_conformers(exp)
    assert all(abs(c["IP"] - c["IP_rlx"] - 0.05) < 1e-6 for c in confs)
    confs = confs[:4]
    info = FCF.polarize(confs, exp, frames, sp, "gas", "mean", 14.0, None, r_pol=8.0)
    assert all(abs(c["dIP_pol"]) < 1e-9 for c in confs), [c["dIP_pol"] for c in confs]
    assert info["mCP"]["IP"]["kind"] == "ESP" and info["mCP"]["IP"]["n"] == 4
    confs = FCF.read_conformers(exp)[:4]
    FCF.polarize(confs, exp, frames, sp, "gas", "species", 14.0, None, r_pol=8.0)
    assert all(abs(c["dIP_pol"]) < 1e-4 for c in confs)        # charges in the outputs carry 6 decimals
    fabricate(exp, sp["mCP"], localized=1)
    confs = FCF.read_conformers(exp)[:4]
    FCF.polarize(confs, exp, frames, sp, "relax", "species", 14.0, None, r_pol=8.0)
    d = [c["dIP_pol"] for c in confs]
    assert abs(d[1]) > 1e-2 and all(abs(x) < 1e-4 for i, x in enumerate(d) if i != 1), d
    assert abs(confs[1]["IP_rlx_pol"] - confs[1]["IP_rlx"] - d[1]) < 1e-12


def sampling():
    from mobility_tool import filmconf as FCF
    rng = np.random.default_rng(1)

    def make(n):
        out = []
        for m in range(n):
            s = rng.normal(0, 0.06)
            for f in range(4):
                e = rng.normal(0, 0.03)
                out.append({"res": "X", "mol": m, "frame": f, "IP": 6 + s + e, "eH": -11.5 - (s + e) / 0.8})
        return out
    a = FCF.sampling_report(make(12), "IP", "X", 0.010, n_boot=600)
    b = FCF.sampling_report(make(120), "IP", "X", 0.010, n_boot=600)
    assert a["static"] and a["molecules"] == 12 and a["sigma_lo_eV"] < a["sigma_eV"] < a["sigma_hi_eV"]
    assert b["se_eV"] < a["se_eV"] / 2, (a["se_eV"], b["se_eV"])
    assert a["molecules_needed"] and a["molecules_needed"] > 12 and a["molecules_to_add"] == a["molecules_needed"] - 12
    assert 0.9 < a["R2_hi"] <= 1.0
    assert FCF.sampling_report(make(2), "IP", "X") is None


def cli_calibrate(d, exp):
    g = ["site-conf", "--gro", GRO, "--frames", "2", "--species", "mCP=" + os.path.join(CASE, "mCP"), "--quiet"]
    r = run(g + ["--calibrate", exp, "--conf-source", "relax", "--conf-polarize", "--pol-radius", "12",
                 "--pol-inner", "8", "--conf-model", "auto", "--out", "c"], d)
    j = json.load(open(os.path.join(d, "c.json"), encoding="utf-8"))
    assert j["conf_source"] == "relax" and j["conf_polarize"]
    assert j["fits"]["mCP"]["IP"]["source"] == "relax+pol"
    assert "IP" in j["relax"]["mCP"] and j["polarize"]["mCP"]["IP"]["n"] == 14
    s = j["sampling"]["mCP"]["IP"]
    assert s["molecules"] == 7 and s["conformers"] == 14
    assert "conformer sample" in r.stdout and "partially relaxed" in r.stdout, r.stdout[-1500:]
    r = run(["--lang", "zh"] + g + ["--calibrate", exp, "--conf-source", "relax", "--out", "c2"], d)
    assert "构象样本" in r.stdout and "局部弛豫" in r.stdout, r.stdout[-1500:]
    os.remove(glob.glob(os.path.join(exp, "conf_000", "neutral.log"))[0])
    for f in glob.glob(os.path.join(exp, "conf_*", "*_rlx.log")):
        os.remove(f)
    r = run(g + ["--calibrate", exp, "--conf-source", "relax"], d, ok=False)
    assert r.returncode != 0 and "partial-relaxation" in (r.stdout + r.stderr), r.stdout[-500:] + r.stderr[-500:]


def main():
    torsions()
    sampling()
    with tempfile.TemporaryDirectory() as d:
        exp = export(d)
        polarize(exp)
        cli_calibrate(d, exp)
    print("test_v162 OK")


if __name__ == "__main__":
    main()
