# -*- coding: utf-8 -*-
"""v1.98.2: tools/flat_jobs.py and tools/restore_jobs.py. The export layout of film-couplings --export-dimers
(pair_xxxxx/dimer_A|B|AB.gjf) and site-conf --export (conf_xxx/neutral|cation|anion.gjf) is flattened into
dimers/D###.gjf and conformers/C###.gjf with their own %chk names and LF line endings, and the results are copied back,
missing and failed jobs listed. Tutorial 11 section 10 refers to both scripts. Only the new parts are tested."""
import csv
import os
import subprocess
import sys
import tempfile
from pathlib import Path

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = Path(HERE).parent
TOOLS = ROOT / "tools"


def main():
    tmp = Path(tempfile.mkdtemp())
    src = tmp / "bulk"
    for p in ("pair_00012", "pair_00345"):
        for s in ("dimer_A", "dimer_B", "dimer_AB"):
            f = src / "x_dimers" / p / f"{s}.gjf"
            f.parent.mkdir(parents=True, exist_ok=True)
            f.write_bytes(b"%chk=dimer.chk\r\n%nprocshared=32\r\n#p b3lyp/6-31g(d)\r\n")
    for c in ("conf_000", "conf_001"):
        for s in ("neutral", "cation", "anion"):
            f = src / "x_conf" / c / f"{s}.gjf"
            f.parent.mkdir(parents=True, exist_ok=True)
            f.write_text(f"%chk={s}.chk\n#p wb97xd/6-31g(d)\n")
    (src / "x_conf" / "conf_001" / "anion.gjf").unlink()       # an anion that was not exported (hole only)
    flat = tmp / "flat"
    r = subprocess.run([sys.executable, str(TOOLS / "flat_jobs.py"), str(src), str(flat), "x_dimers", "x_conf"],
                       capture_output=True, text=True)
    assert r.returncode == 0, r.stderr
    assert "6 dimer jobs, 5 conformer jobs" in r.stdout, r.stdout
    rows = list(csv.DictReader(open(flat / "job_map.csv", encoding="utf-8")))
    assert [x["job"] for x in rows][:3] == ["D001", "D002", "D003"] and rows[2]["original_name"] == "dimer_AB"
    assert rows[-1]["job"] == "C005" and rows[-1]["original_folder"] == "x_conf/conf_001"
    d2 = (flat / "dimers" / "D002.gjf").read_bytes()
    assert d2.startswith(b"%chk=D002.chk\n") and b"\r" not in d2
    assert (flat / "conformers" / "C004.gjf").read_text().startswith("%chk=C004.chk")
    # results: all dimers with fchk, one conformer failed, one missing
    for j in ("D001", "D002", "D003", "D004", "D005", "D006"):
        (flat / "dimers" / f"{j}.log").write_text("SCF Done\n Normal termination of Gaussian 16\n")
        (flat / "dimers" / f"{j}.fchk").write_text("fchk\n")
    for j in ("C001", "C002", "C003"):
        (flat / "conformers" / f"{j}.log").write_text(" Normal termination of Gaussian 16\n")
    (flat / "conformers" / "C004.log").write_text(" Error termination\n")
    r = subprocess.run([sys.executable, str(TOOLS / "restore_jobs.py"), str(flat), str(src)], capture_output=True,
                       text=True)
    assert r.returncode == 0, r.stderr
    assert "copied 10 jobs" in r.stdout and "missing: C005" in r.stdout and "not terminated normally: C004" in r.stdout
    assert (src / "x_dimers" / "pair_00345" / "dimer_AB.fchk").is_file()
    assert (src / "x_dimers" / "pair_00012" / "dimer_A.log").is_file()
    assert (src / "x_conf" / "conf_001" / "neutral.log").is_file()
    # the tutorial names both scripts
    tut = next((ROOT / "docs" / "tutorials").glob("11_*.md")).read_text(encoding="utf-8")
    assert "flat_jobs.py" in tut and "restore_jobs.py" in tut and "## 10 " in tut
    print("test_v154 ok")


if __name__ == "__main__":
    main()
