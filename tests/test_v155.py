# -*- coding: utf-8 -*-
"""v1.98.3: (1) residue names in the MD drop the batch1-gen job suffix of the moleculetype (Sobtop names it after the
input file, CBP_01_S0_optfreq → CBP instead of CBP_0), and bulk-setup prints them; (2) site-disorder / film-couplings
say which residue names the frames contain when none of the --species names matches; (3) batch1-gen --transport --xqc
puts scf=xqc into the ion jobs only; (4) tools/flat_jobs.py --xqc adds scf=xqc to the conformer jobs only, merging an
scf= option already in the route. Only the new parts are tested."""
import csv
import json
import os
import re
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = Path(HERE).parent
sys.path.insert(0, str(ROOT))
CASE = ROOT / "mobility_tool" / "cases" / "mcp"
TMP = Path(tempfile.mkdtemp())


def run(args, cwd=TMP, ok=True):
    env = dict(os.environ, MOBILIS_LANG="en", PYTHONPATH=str(ROOT), PYTHONIOENCODING="utf-8")
    r = subprocess.run([sys.executable, "-m", "mobility_tool"] + args, cwd=str(cwd), capture_output=True, text=True,
                       encoding="utf-8", env=env, timeout=600)
    assert (r.returncode == 0) == ok, (args, r.stdout[-1500:], r.stderr[-1500:])
    return r.stdout + r.stderr


def main():
    from mobility_tool.film import residue_name
    for mt, res in (("CBP_01_S0_optfreq", "CBP"), ("MTDATA_01_S0_optfreq", "MTDAT"), ("mCP_01_S0_optfreq", "mCP"),
                    ("NPB", "NPB"), ("TAPC", "TAPC"), ("PTZBN1", "PTZBN"), ("Alq3_01", "Alq3"), ("mCBP", "mCBP")):
        assert residue_name(mt) == res, (mt, residue_name(mt))

    # (1) bulk-setup with a Sobtop-style moleculetype
    itp = (CASE / "md" / "mCP.itp").read_text(encoding="utf-8")
    itp = re.sub(r"(\[ moleculetype \][^\n]*\n(?:;[^\n]*\n)*)\s*mCP\b", r"\1mCP_01_S0_optfreq", itp, count=1)
    assert "mCP_01_S0_optfreq" in itp
    (TMP / "mCP.itp").write_text(itp, encoding="utf-8")
    out = run(["bulk-setup", "--itp", "mCP.itp", "--geom", str(CASE / "mCP" / "mCP_01_S0_optfreq.xyz"), "--n", "20",
               "--outdir", "bulk"])
    rec = json.load(open(TMP / "bulk" / "bulk.json"))
    assert rec["names"] == ["mCP"] and rec["moltypes"] == ["mCP_01_S0_optfreq"], rec["names"]
    assert "residue names in the MD (use them in --species" in out and out.rstrip().find("mCP") > 0, out
    gro = (TMP / "bulk" / "bulk_init.gro").read_text().splitlines()
    assert gro[2][5:10].strip() == "mCP", gro[2]

    # (2) a --species name that is not a residue name of the frames
    out = run(["site-disorder", "--gro", str(CASE / "md" / "mCP_bulk_frames.gro"), "--species", f"mCP_0={CASE / 'mCP'}",
               "--out", "sd"], ok=False)
    assert "residue names in the frames: mCP" in out and "mCP_0" in out, out[-800:]

    # (3) batch1-gen --transport --xqc: the six ion jobs only
    run(["batch1-gen", str(CASE / "mol" / "mCP_handdrawn.pdb"), "--name", "mCP", "--transport", "--newline", "lf",
         "--xqc", "--outdir", "b1"])
    routes = {f.name.split("_", 1)[1][:-4]: next(l for l in f.read_text().splitlines() if l.startswith("#"))
              for f in (TMP / "b1" / "mCP").glob("*.gjf")}
    ions = {"04_cation_optfreq", "05_anion_optfreq", "08_cation_at_S0", "09_anion_at_S0", "20_cation_chelpg",
            "21_anion_chelpg"}
    assert len(routes) == 11
    for tag, r in routes.items():
        assert ("scf=xqc" in r) == (tag in ions), (tag, r)
    run(["batch1-gen", str(CASE / "mol" / "mCP_handdrawn.pdb"), "--name", "mCP", "--transport", "--outdir", "b0"])
    assert not any("xqc" in f.read_text() for f in (TMP / "b0" / "mCP").glob("*.gjf"))

    # (4) tools/flat_jobs.py --xqc
    src = TMP / "exp"
    for s in ("dimer_A", "dimer_B", "dimer_AB"):
        f = src / "d" / "pair_00001" / f"{s}.gjf"
        f.parent.mkdir(parents=True, exist_ok=True)
        f.write_text("%chk=x.chk\n#p b3lyp/6-31g(d) nosymm\n\nt\n\n0 1\n\n")
    routes = {"neutral": "#p wb97xd/6-31g(d)\n nosymm", "cation": "#p wb97xd/6-31g(d) scf=tight nosymm",
              "anion": "#p wb97xd/6-31g(d) SCF=(tight,maxcycle=300)"}
    for s, r in routes.items():
        f = src / "c" / "conf_000" / f"{s}.gjf"
        f.parent.mkdir(parents=True, exist_ok=True)
        f.write_text(f"%chk={s}.chk\n{r}\n\nt\n\n0 1\nC 0 0 0\n\n")
    r = subprocess.run([sys.executable, str(ROOT / "tools" / "flat_jobs.py"), str(src), str(TMP / "flat"), "d", "c",
                        "--xqc"], capture_output=True, text=True)
    assert r.returncode == 0 and "scf=xqc added to 3 conformer jobs" in r.stdout, r.stdout + r.stderr
    txt = {j: (TMP / "flat" / "conformers" / f"{j}.gjf").read_text() for j in ("C001", "C002", "C003")}
    assert " nosymm scf=xqc\n\n" in txt["C001"]
    assert "scf=(tight,xqc)" in txt["C002"] and "scf=(tight,maxcycle=300,xqc)" in txt["C003"]
    assert not any("xqc" in (TMP / "flat" / "dimers" / f"D00{k}.gjf").read_text() for k in (1, 2, 3))
    rows = list(csv.DictReader(open(TMP / "flat" / "job_map.csv", encoding="utf-8")))
    assert len(rows) == 6
    shutil.rmtree(TMP, ignore_errors=True)
    print("test_v155 ok")


if __name__ == "__main__":
    main()
