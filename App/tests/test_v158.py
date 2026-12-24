# -*- coding: utf-8 -*-
"""v1.98.5: site-conf --export DIR --extend-frames N adds N frames per molecule to an existing conformer export (same
molecules, frames not yet used, appended conf_xxx folders and conformers.csv rows, finished jobs untouched);
tools/flat_jobs.py --unfinished flattens only the jobs without normal termination, and DIMERS '-' means no dimers."""
import csv
import os
import subprocess
import sys
import tempfile

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
CASE = os.path.join(ROOT, "mobility_tool", "cases", "mcp")


def run(args, cwd):
    r = subprocess.run([sys.executable, "-m", "mobility_tool"] + args, cwd=cwd, capture_output=True, text=True,
                       encoding="utf-8", env=dict(os.environ, MOBILIS_LANG="en", PYTHONPATH=ROOT,
                                                  PYTHONIOENCODING="utf-8"), timeout=900)
    assert r.returncode == 0, r.stdout[-1500:] + r.stderr[-1500:]
    return r.stdout


def main():
    with tempfile.TemporaryDirectory() as d:
        g = ["--gro", os.path.join(CASE, "md", "mCP_bulk_frames.gro"), "--species",
             "mCP=" + os.path.join(CASE, "mCP"), "--frames", "0"]
        run(["site-conf"] + g + ["--export", "conf", "--n-conf", "3", "--repeat-frames", "2", "--level",
                                 "wB97XD/6-31G(d)", "--quiet"], d)
        rows0 = list(csv.DictReader(open(os.path.join(d, "conf", "conformers.csv"), encoding="utf-8")))
        assert len(rows0) == 6
        mols = {r["mol"] for r in rows0}
        # finished jobs of the first export
        for r in rows0:
            for s in ("neutral", "cation", "anion"):
                open(os.path.join(d, "conf", f"conf_{int(r['conf']):03d}", s + ".log"), "w").write(
                    " SCF Done:  E(RwB97XD) =  -1000.000000000\n Normal termination of Gaussian 16\n")
        before = open(os.path.join(d, "conf", "conf_000", "neutral.gjf")).read()
        out = run(["site-conf"] + g + ["--export", "conf", "--extend-frames", "1", "--level", "wB97XD/6-31G(d)",
                                       "--quiet"], d)
        assert "conf_006" in out, out
        rows = list(csv.DictReader(open(os.path.join(d, "conf", "conformers.csv"), encoding="utf-8")))
        assert len(rows) == 9 and [int(r["conf"]) for r in rows] == list(range(9))
        new = rows[6:]
        assert {r["mol"] for r in new} == mols
        for r in new:
            old = {x["frame"] for x in rows0 if x["mol"] == r["mol"]}
            assert r["frame"] not in old, (r, old)
            assert os.path.exists(os.path.join(d, "conf", f"conf_{int(r['conf']):03d}", "anion.gjf"))
        assert open(os.path.join(d, "conf", "conf_000", "neutral.gjf")).read() == before
        assert os.path.exists(os.path.join(d, "conf", "conf_000", "neutral.log"))
        # flatten only the unfinished jobs, no dimers
        r = subprocess.run([sys.executable, os.path.join(ROOT, "tools", "flat_jobs.py"), d, os.path.join(d, "flat"),
                            "-", "conf", "--unfinished", "--xqc"], capture_output=True, text=True)
        assert r.returncode == 0 and "0 dimer jobs, 9 conformer jobs" in r.stdout and "skipped: 18" in r.stdout, \
            r.stdout + r.stderr
        jm = list(csv.DictReader(open(os.path.join(d, "flat", "job_map.csv"), encoding="utf-8")))
        assert [x["job"] for x in jm] == [f"C{k:03d}" for k in range(19, 28)]
        assert {x["original_folder"] for x in jm} == {f"conf/conf_{k:03d}" for k in (6, 7, 8)}
        assert "xqc" in open(os.path.join(d, "flat", "conformers", "C019.gjf")).read()
        # no frames left
        out = run(["site-conf"] + g + ["--export", "conf", "--extend-frames", "5", "--level", "wB97XD/6-31G(d)",
                                       "--quiet"], d)
        rows2 = list(csv.DictReader(open(os.path.join(d, "conf", "conformers.csv"), encoding="utf-8")))
        per = {}
        for x in rows2:
            per.setdefault(x["mol"], []).append(x["frame"])
        assert all(len(v) == len(set(v)) <= 4 for v in per.values()), per
    print("test_v158 ok")


if __name__ == "__main__":
    main()
