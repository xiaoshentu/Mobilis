"""Benchmark set and first-batch generator (v1.38.0): geometries of the built molecules, batch1-gen from a CIF / an
output, bench-gen folder and references, bench-run on a complete set of files (fchk + PySOC table + TD triplets)."""
import json
import os
import shutil
import subprocess
import sys
import tempfile
from collections import Counter

import numpy as np

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, ROOT)

# child processes: UTF-8 output and English messages unless a test asks for Chinese (Windows, GUI language)
os.environ["PYTHONIOENCODING"] = "utf-8"  # _WINENV
os.environ.setdefault("MOBILIS_LANG", "en")
from mobility_tool import bench as BN  # noqa: E402
from mobility_tool.mdsetup import crystal_bonds  # noqa: E402

DEMO = os.path.join(ROOT, "examples", "tvcf_demo")
CIF = os.path.join(ROOT, "tests", "data", "pentacene_RT.cif")

TD06 = """ Excitation energies and oscillator strengths:

 Excited State   1:      Triplet-A      3.0000 eV  413.28 nm  f=0.0000  <S**2>=2.000
      20 -> 21         0.70
 Excited State   2:      Triplet-A      3.4000 eV  364.66 nm  f=0.0000  <S**2>=2.000
      19 -> 21         0.70
 Excited State   3:      Singlet-A      4.5000 eV  275.52 nm  f=0.1000  <S**2>=0.000
      20 -> 21         0.70
 Excited State   4:      Triplet-A      3.9000 eV  317.91 nm  f=0.0000  <S**2>=2.000
      20 -> 22         0.70
 Normal termination of Gaussian 16
"""


def main():
    d = tempfile.mkdtemp()
    expect = {"anthracene": ({"C": 14, "H": 10}, 26), "azulene": ({"C": 10, "H": 8}, 19),
              "benzophenone": ({"C": 13, "H": 10, "O": 1}, 25)}
    for name, fn in BN.BUILDERS.items():
        s, X = fn()
        dm = np.linalg.norm(X[:, None] - X[None], axis=-1)
        np.fill_diagonal(dm, 9)
        assert dict(Counter(s)) == expect[name][0] and len(crystal_bonds(s, X)) == expect[name][1], name
        assert dm.min() > 1.0 and min(dm[i, j] for i in range(len(s)) for j in range(i) if s[i] == s[j] == "H") > 2.0
    # batch1-gen from a CIF and from a Gaussian output
    env = dict(os.environ, MOBILIS_LANG="zh")
    r = subprocess.run([sys.executable, "-m", "mobility_tool", "batch1-gen", CIF, "--name", "PEN", "--outdir", d,
                        "--states", "S0,S1,T1"], cwd=ROOT, capture_output=True, text=True, encoding="utf-8", errors="replace", timeout=300, env=env)
    assert r.returncode == 0 and "36 个原子" in r.stdout, r.stdout + r.stderr[-1500:]
    g = open(os.path.join(d, "PEN", "PEN_03_T1_optfreq.gjf"), newline="").read()
    assert "\r\n" in g and "td(triplets,nstates=5,root=1)" in g and g.count("\n C ") == 22
    assert os.path.exists(os.path.join(d, "run_g16_windows.bat"))
    sym, X = BN.molecule_from_file(os.path.join(d, "PEN", "PEN_01_S0_optfreq.gjf"))
    assert len(sym) == 36
    # bench-gen
    b = os.path.join(d, "bench")
    rep = BN.bench_gen(b, extra={"PEN": CIF})
    assert set(rep) == {"anthracene", "azulene", "benzophenone", "PEN"}
    ref = json.load(open(os.path.join(b, "reference.json"), encoding="utf-8"))
    assert ref["4CzIPN"]["values"]["k_RISC"] == 2.7e6 and "Zhou" in ref["4CzIPN"]["notes"]
    assert "待核对" in open(os.path.join(b, "README_benchmark.md"), encoding="utf-8").read()
    # bench-run: demo fchk as "4CzIPN", PySOC table, TD triplets at the S1 minimum
    m = os.path.join(b, "4CzIPN")
    os.makedirs(m)
    for tag, f in (("01_S0_optfreq", "s0"), ("02_S1_optfreq", "s1"), ("03_T1_optfreq", "t1")):
        shutil.copy(os.path.join(DEMO, f + ".fchk"), os.path.join(m, f"4CzIPN_{tag}.fchk"))
    open(os.path.join(m, "4CzIPN_07_T1geom_soc_soc.csv"), "w").write("S0,T1,0.05\nS1,T1,0.4\nS1,T2,1.5\nS1,T3,0.8\n")
    open(os.path.join(m, "4CzIPN_06_S1geom_soc.out"), "w").write(TD06)
    assert BN.run_one(b, "4CzIPN")[0] is None                                    # no S1 output yet (f)
    open(os.path.join(m, "4CzIPN_02_S1_optfreq.out"), "w").write(
        " Excited State   1:      Singlet-A      2.6000 eV  476.86 nm  f=0.0800  <S**2>=0.000\n      20 -> 21  0.70\n")
    res, info = BN.run_one(b, "4CzIPN")
    assert res is not None, info
    assert [t[0] for t in info["triplets"]] == ["T2", "T3"] and abs(info["triplets"][0][1] - info["triplets"][1][1] + 0.5) < 1e-9
    rows = BN.compare("4CzIPN", res)
    q = {x["quantity"]: x for x in rows}
    assert {"k_r_S1", "k_ISC", "k_RISC", "PLQY"} <= set(q) and q["k_RISC"]["published_TVCF"]["Shuai group (TVCF)"] == 1.23e6
    assert abs(q["k_r_S1"]["log10_ratio"] - np.log10(q["k_r_S1"]["calc"] / 1.7e7)) < 1e-12
    r = subprocess.run([sys.executable, "-m", "mobility_tool", "bench-run", b, "--out", os.path.join(d, "bench_res")],
                       cwd=ROOT, capture_output=True, text=True, encoding="utf-8", errors="replace", timeout=900, env=env)
    print(r.stdout[-1500:])
    assert r.returncode == 0 and "4CzIPN" in r.stdout and "跳过" in r.stdout, r.stderr[-2000:]
    assert os.path.getsize(os.path.join(d, "bench_res.md")) > 100
    print("[通过] 基准分子的几何、batch1-gen (CIF / gjf)、bench-gen、bench-run (含 T2/T3 与文献 TVCF 值)")


if __name__ == "__main__":
    main()
