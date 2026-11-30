"""v1.59.0: film-setup / film-run with a Sobtop itp whose residue name (MOL) differs from the molecule name.
mdrun writes the itp residue names into its output gro; v1.58 then wrote MOL into [ molecules ] and grompp failed
in the second cycle ("No such moleculetype MOL")."""
import json
import os
import subprocess
import sys
import tempfile

import numpy as np

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, ROOT)
sys.path.insert(0, os.path.join(ROOT, "tests"))

from mobility_tool import film as FM  # noqa: E402
from test_v65 import make_itp  # noqa: E402
from test_v67 import CIF  # noqa: E402


def sobtop_like(path, symbols, X, moltype):
    """make_itp, then the Sobtop residue name MOL and a long moleculetype name."""
    make_itp(path, symbols, X, np.arange(len(symbols)), name="XXXXX")
    txt = open(path).read().replace("XXXXX 3", f"{moltype} 3")
    txt = "\n".join(ln.replace(" 1 XXXXX ", " 1 MOL ") for ln in txt.splitlines()) + "\n"
    open(path, "w").write(txt)


def main():
    from mobility_tool.crystal import find_molecules, read_cif
    m0 = find_molecules(read_cif(CIF))[0]
    S, X = m0["symbols"], m0["cart"]
    t, was = FM._set_resname("[ atoms ]\n 1 ca 1 MOL C1 1 0.0 12.0 ; c\n[ bonds ]\n 1 2 1\n", "NPB_0")
    assert was == ["MOL"] and " 1 NPB_0 C1 " in t and "[ bonds ]\n 1 2 1" in t, t
    with tempfile.TemporaryDirectory() as d:
        itp = os.path.join(d, "NPB.itp")
        sobtop_like(itp, S, X, "NPB_01_S0_optfreq")
        xyz = os.path.join(d, "npb.xyz")
        open(xyz, "w").write(f"{len(S)}\nneat\n" + "".join(
            f"{s} {x:.6f} {y:.6f} {z:.6f}\n" for s, (x, y, z) in zip(S, X)))
        fd = os.path.join(d, "film")
        r = subprocess.run([sys.executable, "-m", "mobility_tool", "film-setup", "--guest-itp", itp, "--guest-geom", xyz,
                            "--n", "12", "--box", "4,4", "--per-cycle", "4", "--cycle-ps", "20", "--outdir", fd],
                           cwd=ROOT, capture_output=True, text=True, encoding="utf-8", errors="replace",
                           env=dict(os.environ, MOBILIS_LANG="zh"))
        assert r.returncode == 0, r.stdout + r.stderr
        assert "残基名 MOL" in r.stdout and "NPB_0" in r.stdout and "前 5 个字符" in r.stdout, r.stdout
        rec = json.load(open(os.path.join(fd, "film.json")))
        assert rec["names"] == ["NPB_0"] and rec["resname_fixed"][0]["from"] == ["MOL"]
        copy = open(os.path.join(fd, "NPB_01_S0_optfreq.itp")).read()
        assert " MOL " not in copy and " NPB_0 " in copy
        assert " MOL " in open(itp).read()                       # the user's file is untouched
        shim = [sys.executable, os.path.join(ROOT, "tests", "fake_gmx.py")]
        FM.run(fd, shim, 1, echo=lambda s: None)
        r2 = json.load(open(os.path.join(fd, "film.json")))
        assert r2["status"] == "finished" and r2["done"] == 12, r2
        kinds = {rn for rn, _ in FM.molecules_of(FM.read_state(os.path.join(fd, "final_frames.gro"))) if rn != "SUB"}
        assert kinds == {"NPB_0"}, kinds

        # a v1.58 directory: itp copy still has MOL and the current film already contains MOL residues
        fo = os.path.join(d, "old")
        FM.setup(fo, (itp, xyz), [], n_total=12, box_xy=(4.0, 4.0), per_cycle=4, cycle_ps=20.0)
        p = os.path.join(fo, "NPB_01_S0_optfreq.itp")
        txt = open(p).read()
        open(p, "w").write(txt.replace(" NPB_0 ", " MOL "))
        FM.run(fo, shim, 1, max_cycles=1, echo=lambda s: None)
        cur = FM.read_state(os.path.join(fo, "film_current.gro"))
        cur["resname"] = ["MOL" if rn == "NPB_0" else rn for rn in cur["resname"]]
        FM.write_state(os.path.join(fo, "film_current.gro"), cur)
        txt = open(p).read()
        open(p, "w").write(txt.replace(" NPB_0 ", " MOL "))
        msgs = []
        FM.run(fo, shim, 1, echo=msgs.append)
        assert any("residue names set" in m for m in msgs) and any("renamed after their atom names" in m
                                                                     for m in msgs), msgs
        assert json.load(open(os.path.join(fo, "film.json")))["status"] == "finished"
        en = subprocess.run([sys.executable, "-m", "mobility_tool", "film-setup", "--guest-itp", itp, "--guest-geom",
                             xyz, "--n", "8", "--outdir", os.path.join(d, "f2")], cwd=ROOT, capture_output=True,
                            text=True, encoding="utf-8", errors="replace", env=dict(os.environ, MOBILIS_LANG="en"))
        assert en.returncode == 0 and "residue name MOL changed to NPB_0" in en.stdout, en.stdout
        assert "use --resname NPB_0" in en.stdout, en.stdout
        assert not any("一" <= ch <= "鿿" for ch in en.stdout), en.stdout
    print("[通过] 薄膜：Sobtop 残基名 MOL 与长 moleculetype 名 (setup 改副本、run 保留残基名、修复旧目录)")


if __name__ == "__main__":
    main()
