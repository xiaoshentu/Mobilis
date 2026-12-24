# -*- coding: utf-8 -*-
"""v1.98.4: dma — distributed multipoles from a Gaussian fchk with the algorithm of GDMA 2.3. The reference punch
files of the GDMA examples (tests/data/gdma_examples) are reproduced to 1e-8 a.u.: Cartesian d (C2H4, CO up to
rank 6), spherical d and f (H2O aug-cc-pVTZ, formamide cc-pVTZ), Switch 4 and Switch 0, hydrogen sites of rank 1 that
pass the higher ranks on. The command writes a punch file that site-disorder reads (multipole_set). Worker processes
give the same result."""
import os
import re
import subprocess
import sys
import tempfile

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
sys.path.insert(0, ROOT)
EX = os.path.join(HERE, "data", "gdma_examples")


def ref_sets(path):
    sets, cur, need = [], None, 0
    head = re.compile(r"^\s*(\S+)\s+(-?\d+\.\d*)\s+(-?\d+\.\d*)\s+(-?\d+\.\d*)\s+Rank\s+(\d+)")
    for ln in open(path).read().splitlines():
        m = head.match(ln)
        if m:
            cur = [m.group(1), int(m.group(5)), []]
            need = (int(m.group(5)) + 1) ** 2
            sets.append(cur)
            continue
        if cur and len(cur[2]) < need:
            try:
                cur[2] += [float(v) for v in ln.split()]
            except ValueError:
                pass
    return sets


def main():
    from mobility_tool import dma as M
    cases = [("C2H4-g03.fchk", "C2H4.punch.check", dict(limit=4, limit_h=1, radius_h=0.35, switch=4), 0),
             ("CO-g03.fchk", "CO.punch.check", dict(limit=6, limit_h=6, switch=4), 0),
             ("H2O.fchk", "H2O.punch.check", dict(limit=4, limit_h=1, radius_h=0.325, switch=4), 0),
             ("B3LYP_cc-pVTZ.fchk", "B3LYP_cc-pVTZ.punch.check", dict(limit=4, limit_h=1, radius_h=0.325, switch=0),
              1)]
    for f, r, kw, block in cases:
        res = M.dma(os.path.join(EX, f), **kw)
        nat = len(res["Q"])
        ref = ref_sets(os.path.join(EX, r))[block * nat:(block + 1) * nat]
        for (nm, rk, v), q, lim in zip(ref, res["Q"], res["limits"]):
            assert rk == min(lim, 5), (f, nm, rk, lim)
            assert np.abs(np.array(v) - q[:len(v)]).max() < 1e-8, (f, nm, np.array(v)[:4], q[:4])
        if res["dipole_fchk_au"] is not None:
            assert np.allclose(res["dipole_au"], res["dipole_fchk_au"], atol=2e-4), (f, res["dipole_au"])
        assert abs(res["total_charge"]) < 1e-5, res["total_charge"]
    # worker processes: same result
    a = M.dma(os.path.join(EX, "H2O.fchk"), radius_h=0.325)
    b = M.dma(os.path.join(EX, "H2O.fchk"), radius_h=0.325, jobs=2)
    assert np.abs(a["Q"] - b["Q"]).max() < 1e-12
    # the command writes a punch file that Mobilis reads back
    with tempfile.TemporaryDirectory() as d:
        out = os.path.join(d, "c2h4.punch")
        for lang, word in (("en", "Total charge"), ("zh", "总电荷")):
            r = subprocess.run([sys.executable, "-m", "mobility_tool", "dma", os.path.join(EX, "C2H4-g03.fchk"),
                                "--out", out, "--radius-h", "0.35", "--jobs", "1"], cwd=ROOT, capture_output=True,
                               text=True, encoding="utf-8", env=dict(os.environ, MOBILIS_LANG=lang,
                                                                     PYTHONIOENCODING="utf-8"))
            assert r.returncode == 0 and word in r.stdout, r.stdout + r.stderr
        from mobility_tool.polar import multipole_set, read_punch
        sym, X, q, mu, th = read_punch(out)
        ref = ref_sets(os.path.join(EX, "C2H4.punch.check"))
        assert np.allclose(q, [s[2][0] for s in ref], atol=1e-8)
        mp = multipole_set(sym, X, out)
        assert mp["rmsd"] < 1e-6 and abs(mp["q_total"]) < 1e-6
        bad = subprocess.run([sys.executable, "-m", "mobility_tool", "dma", os.path.join(d, "missing.fchk")], cwd=ROOT,
                             capture_output=True, text=True)
        assert bad.returncode != 0
    # tools/add_xqc.py: only the jobs without normal termination, CRLF kept, scf= merged
    with tempfile.TemporaryDirectory() as d:
        c = os.path.join(d, "conf_000")
        os.makedirs(c)
        open(os.path.join(c, "cation.gjf"), "wb").write(b"%chk=a.chk\r\n#p wB97XD/6-31G(d) nosymm\r\n\r\nt\r\n\r\n1 2\r\n"
                                                          b"C 0 0 0\r\n\r\n")
        open(os.path.join(c, "neutral.gjf"), "w").write("%chk=b.chk\n#p wB97XD/6-31G(d) scf=tight\n\nt\n\n0 1\nC 0 0 0\n\n")
        open(os.path.join(c, "neutral.log"), "w").write("x\n Normal termination of Gaussian 16\n")
        r = subprocess.run([sys.executable, os.path.join(ROOT, "tools", "add_xqc.py"), d], capture_output=True, text=True)
        assert r.returncode == 0 and "scf=xqc added to 1 jobs" in r.stdout, r.stdout + r.stderr
        assert b"nosymm scf=xqc\r\n\r\n" in open(os.path.join(c, "cation.gjf"), "rb").read()
        assert "xqc" not in open(os.path.join(c, "neutral.gjf")).read()
        subprocess.run([sys.executable, os.path.join(ROOT, "tools", "add_xqc.py"), d, "--all"], capture_output=True)
        assert "scf=(tight,xqc)" in open(os.path.join(c, "neutral.gjf")).read()
    print("test_v157 ok")


if __name__ == "__main__":
    main()
