"""Batch-2 job generator and multi-crystal series (v1.35.0): batch2-gen from batch-1 gjf (oldchk / geom=check, same
level and resources, PySOC TD 50-50 with rwf, four-point single points, polar, ORCA NACME from the S1 fchk, GBK
run_pysoc.bat) and series (table, markdown, figure, Spearman with measured values)."""
import csv
import json
import os
import shutil
import subprocess
import sys
import tempfile

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, ROOT)

# child processes: UTF-8 output and English messages unless a test asks for Chinese (Windows, GUI language)
os.environ["PYTHONIOENCODING"] = "utf-8"  # _WINENV
os.environ.setdefault("MOBILIS_LANG", "en")
from mobility_tool import batch2 as B2, series as SR  # noqa: E402

DEMO = os.path.join(ROOT, "examples", "tvcf_demo")


def batch1(root, name):
    d = os.path.join(root, name)
    os.makedirs(d)
    route = {"01_S0_optfreq": ("#p opt freq b3lyp/6-31g(d) em=gd3bj", 0, 1),
             "02_S1_optfreq": ("#p opt freq td(nstates=5,root=1) b3lyp/6-31g(d) em=gd3bj", 0, 1),
             "03_T1_optfreq": ("#p opt freq td(triplets,nstates=5,root=1) b3lyp/6-31g(d) em=gd3bj", 0, 1),
             "04_cation_optfreq": ("#p opt freq b3lyp/6-31g(d) em=gd3bj", 1, 2),
             "05_anion_optfreq": ("#p opt freq b3lyp/6-31g(d) em=gd3bj", -1, 2)}
    for k, (r, q, m) in route.items():
        with open(os.path.join(d, f"{name}_{k}.gjf"), "w", newline="\r\n") as fh:
            fh.write(f"%chk={name}_{k}.chk\n%nprocshared=36\n%mem=40GB\n{r}\n\n{name} {k}\n\n{q} {m}\n"
                     " C 0.0 0.0 0.0\n H 0.0 0.0 1.09\n\n")
    return d


def fake_optoel(path, name, mu_h, mu_e, dest, krisc, plqy, fwhm):
    js = {"cif": f"{name}.cif", "T": 300, "lambda_h_eV": 0.15, "lambda_e_eV": 0.2, "j_scale": 1.0,
          "transport": {"J_max_meV": {"hole": 10.0, "electron": 5.0},
                        "mobility": {"hole": {"mu_max": mu_h, "regime": "hopping"},
                                     "electron": {"mu_max": mu_e, "regime": "hopping"}}},
          "photophysics": {"k_r_S1": 1e8, "k_IC_S1": 1e6, "k_ISC": 1e7, "k_RISC": krisc, "tau_prompt_s": 5e-9,
                           "tau_delayed_s": 5e-6, "PLQY_total": plqy, "dE_ST_eV": dest / 1000,
                           "fluorescence": {"peak_eV": 2.6, "fwhm_meV": 120, "peak_nm": 470.0, "fwhm_nm": fwhm}},
          "exciton": {"split_meV": 3.0, "I00_I01": 1.1, "N_coh": 1.2}}
    json.dump(js, open(path, "w"))


def main():
    d = tempfile.mkdtemp()
    m1 = batch1(d, "MOLA")
    batch1(d, "MOLB")
    shutil.copy(os.path.join(DEMO, "s1.fchk"), os.path.join(m1, "MOLA_02_S1_optfreq.fchk"))
    rep = B2.generate(d)
    assert len(rep["MOLA"]["written"]) == 9 and len(rep["MOLB"]["written"]) == 7 and rep["MOLB"]["notes"]
    soc = open(os.path.join(m1, "MOLA_06_S1geom_soc.gjf"), newline="").read()
    assert "\r\n" in soc
    soc = soc.replace("\r", "")
    for s in ("%oldchk=MOLA_02_S1_optfreq.chk", "%chk=MOLA_06_S1geom_soc.chk", "%rwf=MOLA_06_S1geom_soc.rwf",
              "%nprocshared=36", "%mem=40GB", "td(50-50,nstates=10) b3lyp/6-31g(d) em=gd3bj", "6d 10f gfinput",
              "geom=check guess=read", "\n0 1\n"):
        assert s in soc, s
    cat = open(os.path.join(m1, "MOLA_08_cation_at_S0.gjf")).read()
    assert "%oldchk=MOLA_01_S0_optfreq.chk" in cat and "\n1 2\n" in cat and "guess=read" not in cat
    an = open(os.path.join(m1, "MOLA_11_S0_at_anion.gjf")).read()
    assert "%oldchk=MOLA_05_anion_optfreq.chk" in an and "\n0 1\n" in an
    assert "polar" in open(os.path.join(m1, "MOLA_12_polar.gjf")).read()
    orca = open(os.path.join(m1, "MOLA_13_S1_nac.inp")).read()
    syms, X = B2.fchk_geometry(os.path.join(m1, "MOLA_02_S1_optfreq.fchk"))
    assert "nacme true" in orca and "%pal nprocs 36 end" in orca and "B3LYP D3BJ 6-31G(D)" in orca
    assert orca.count("\n  ") >= len(syms) and "%maxcore 853" in orca
    bat = open(os.path.join(d, "run_pysoc.bat"), "rb").read()
    assert b"\r\n" in bat and "旋轨耦合".encode("gbk") in bat
    rep2 = B2.generate(d)
    assert len(rep2["MOLA"]["skipped"]) == 8
    # ---- series
    paths = []
    vals = [("A", 1e-3, 5e-4, 150, 1e4, 0.9, 25), ("B", 3e-2, 1e-2, 100, 5e4, 0.7, 30),
            ("C", 2e-1, 8e-2, 60, 2e5, 0.4, 35), ("D", 1e-4, 2e-4, 200, 3e3, 0.95, 22)]
    for v in vals:
        p = os.path.join(d, f"{v[0]}_optoel.json")
        fake_optoel(p, *v)
        paths.append(p)
    expf = os.path.join(d, "exp.csv")
    with open(expf, "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["name", "PLQY_exp", "kRISC_exp", "fwhm_exp_nm"])
        for v, k in zip(vals, (2e4, 9e4, 3e5, 1e3)):
            w.writerow([v[0], v[5] - 0.05, k, v[6] + 3])
    rows, corr = SR.build(paths, SR.read_exp(expf))
    assert [r["name"] for r in rows] == ["A", "B", "C", "D"]
    assert abs(corr["k_RISC"]["spearman"] - 1) < 1e-12 and abs(corr["PLQY"]["spearman"] - 1) < 1e-12
    out = os.path.join(d, "series")
    r = subprocess.run([sys.executable, "-m", "mobility_tool", "series", os.path.join(d, "*_optoel.json"), "--exp", expf,
                        "--out", out], cwd=ROOT, capture_output=True, text=True, encoding="utf-8", errors="replace", timeout=300,
                       env=dict(os.environ, MOBILIS_LANG="zh"))
    print(r.stdout[-1500:])
    assert r.returncode == 0, r.stderr[-2000:]
    for ext in (".csv", ".md", ".png"):
        assert os.path.getsize(out + ext) > 100, ext
    assert "ρ = 1.00" in open(out + ".md", encoding="utf-8").read()
    r = subprocess.run([sys.executable, "-m", "mobility_tool", "batch2-gen", d, "--overwrite"], cwd=ROOT,
                       capture_output=True, text=True, encoding="utf-8", errors="replace", timeout=300, env=dict(os.environ, MOBILIS_LANG="zh"))
    assert r.returncode == 0 and "MOLA" in r.stdout, r.stderr[-1500:]
    print("[通过] 第二批作业生成 (PySOC / 四点法 / 极化率 / ORCA NAC / run_pysoc.bat) 与多晶体汇总 (表、图、秩相关)")


if __name__ == "__main__":
    main()
