# -*- coding: utf-8 -*-
"""v2.13.1 command consolidation. Only the new parts are tested:
- mobility --table detects 2D (d, theta) and 3D (x, y, z) tables and gives the same numbers as mobility2d / mobility3d;
- the old commands still run and print which command replaces them (English and Chinese);
- tiers: main / expert / legacy, every main command exists, legacy commands sit in the group of superseded commands;
- hl-gen / hl-energies are grouped with dh-energies."""
import os
import re
import subprocess
import sys
import tempfile

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
sys.path.insert(0, ROOT)
os.environ.setdefault("MOBILIS_LANG", "en")
D = tempfile.mkdtemp()
HAN = re.compile(r"[一-鿿]")


def cli(*args, lang="en"):
    env = dict(os.environ, MOBILIS_LANG=lang, PYTHONIOENCODING="utf-8", MPLBACKEND="Agg")
    r = subprocess.run([sys.executable, "-m", "mobility_tool", *args], cwd=ROOT, capture_output=True, text=True,
                       encoding="utf-8", env=env, timeout=600)
    assert r.returncode == 0, r.stderr
    return r.stdout


def nums(text):
    return re.findall(r"μmax = [\d.]+|principal values [\d.e/ +-]+", text)


def test_table():
    t2 = os.path.join(ROOT, "examples", "Ir-BB_table3.csv")
    new = cli("mobility", "--table", t2, "--lam-e", "0.130", "--lam-h", "0.225")
    old = cli("mobility2d", t2, "--lam-e", "0.130", "--lam-h", "0.225")
    assert "2D" in new and nums(new) and nums(new) == nums(old), (nums(new), nums(old))
    assert "superseded by 'mobility --table'" in old and "superseded" not in new
    t3 = os.path.join(D, "t3.csv")
    with open(t3, "w") as fh:
        fh.write("name,x,y,z,Ve,Vh,count\nA,5,0,0,0.05,0.03,2\nB,0,6,0,0.02,0.01,2\nC,0,0,12,0.002,0.001,1\n")
    png = os.path.join(D, "t3.png")
    new = cli("mobility", "--table", t3, "--lam-e", "0.2", "--lam-h", "0.2", "--plot", png)
    old = cli("mobility3d", t3, "--lam-e", "0.2", "--lam-h", "0.2")
    assert "3D" in new and nums(new) and nums(new) == nums(old), (nums(new), nums(old))
    assert os.path.exists(png)
    bad = os.path.join(D, "bad.csv")
    with open(bad, "w") as fh:
        fh.write("name,Ve,Vh\nA,0.1,0.1\n")
    r = subprocess.run([sys.executable, "-m", "mobility_tool", "mobility", "--table", bad, "--lam-e", "0.2"], cwd=ROOT,
                       capture_output=True, text=True, encoding="utf-8",
                       env=dict(os.environ, MOBILIS_LANG="en", PYTHONIOENCODING="utf-8"))
    assert r.returncode != 0 and "x, y, z" in (r.stderr + r.stdout)
    # classic mode unchanged: default 298.15 K
    out = cli("mobility", "--lam", "0.2", "--path", "4,10")
    assert "Mobility" in out


def test_legacy_zh():
    t2 = os.path.join(ROOT, "examples", "Ir-BB_table3.csv")
    out = cli("mobility2d", t2, "--lam-e", "0.13", lang="zh")
    first = out.splitlines()[0]
    assert "已被" in first and "mobility --table" in first, first
    out = cli("morph", "--help")
    assert "usage" in out


def test_tiers():
    from mobility_tool import gui_domains as GD
    from mobility_tool.gui import CommandTab
    subs = CommandTab._subparsers()
    assert not [c for c in GD.MAIN if c not in subs]
    assert not [c for c in GD.LEGACY if c not in subs]
    for c in GD.LEGACY:
        assert GD.group_of_command(c) == GD.LEGACY_GROUP and GD.tier_of(c) == "legacy"
        assert c not in GD.MAIN
    assert GD.tier_of("crystal-bench") == "main" and GD.tier_of("rraman") == "expert"
    assert GD.tier_of("tadf") == "main" and GD.tier_mark("tadf") == "" and GD.tier_mark("rraman") == ""
    assert GD.group_of_command("hl-energies") == GD.group_of_command("dh-energies") == "ORCA 结果与绝热能级"
    assert "--table" in GD.KEY_OPTS["mobility"] and ("mobility", "--table") in GD.FIELD_HINTS


if __name__ == "__main__":
    test_table()
    test_legacy_zh()
    test_tiers()
    print("test_v174 ok")
