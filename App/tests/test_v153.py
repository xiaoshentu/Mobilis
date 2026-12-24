# -*- coding: utf-8 -*-
"""v1.98.1: (1) the Chinese command-line translation does not rename options (fragments such as 'only ' or 'carriers'
are not replaced inside --only, --sigma-only, --pair-only, --embed-carriers), while ordinary messages that contain the
same fragments are still translated; (2) case prints the tutorial path and the copied folder untranslated in both
interfaces; (3) case run / compare inside a copy of the case work without --dir. Only the new parts are tested."""
import os
import re
import subprocess
import sys
import tempfile
from pathlib import Path

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
sys.path.insert(0, ROOT)
os.environ["PYTHONIOENCODING"] = "utf-8"
TMP = Path(tempfile.mkdtemp())
CJK_OPTION = re.compile(r"--[A-Za-z][\w-]*?[一-鿿]")


def run(args, lang="en", cwd=TMP):
    env = dict(os.environ, MOBILIS_LANG=lang, PYTHONPATH=ROOT)
    cmd = [sys.executable, "-m", "mobility_tool"] + (["--lang", "zh"] if lang == "zh" else []) + args
    r = subprocess.run(cmd, cwd=str(cwd), capture_output=True, text=True, encoding="utf-8", env=env, timeout=900)
    assert r.returncode == 0, (args, r.stdout[-2000:], r.stderr[-2000:])
    return r.stdout


def main():
    from mobility_tool import i18n
    from mobility_tool import cases as C

    # (1) options keep their names in the Chinese help; the fragments are still translated elsewhere
    for cmd, opt in (("case", "--only"), ("project", "--only"), ("ceds", "--sigma-only"), ("polar", "--pair-only"),
                     ("site-conf", "--embed-carriers")):
        out = run([cmd, "--help"], lang="zh")
        assert opt in out, (cmd, opt)
        assert not CJK_OPTION.search(out), (cmd, CJK_OPTION.findall(out))
    i18n.CLI_LANG = "zh"
    msg = i18n.tr_cli("only 3 atoms of the molecule have anisotropic displacement parameters in the CIF (at least 6 "
                      "needed)")
    assert msg.startswith("只有 3 "), msg
    assert i18n.tr_cli("  --only ONLY") == "  --only ONLY"
    assert "--tlt：" in i18n.tr_cli("--tlt: transport plane")      # a fragment that begins with an option still works
    i18n.CLI_LANG = "en"

    # (2) the tutorial path and the copied folder are printed as they are
    tut = C.load("mcp")["tutorial"]
    for lang in ("en", "zh"):
        assert tut in run(["case", "list"], lang=lang), lang
    out = run(["case", "open", "mcp", "--to", "copy_en"])
    assert tut in out and str((TMP / "copy_en").resolve()) in out

    # (3) inside the copy, run and compare need no --dir; outside it the default folder name is still used
    w = TMP / "copy_en"
    out = run(["case", "run", "mcp", "--only", "shape"], cwd=w)
    assert (w / "shape.csv").is_file() and "folder not found" not in out
    out = run(["case", "compare", "mcp"], cwd=w)
    assert "calc" in out
    env = dict(os.environ, MOBILIS_LANG="en", PYTHONPATH=ROOT)
    r = subprocess.run([sys.executable, "-m", "mobility_tool", "case", "run", "mcp", "--only", "shape"], cwd=str(TMP),
                       capture_output=True, text=True, encoding="utf-8", env=env)
    assert r.returncode != 0 and "mcp_case" in (r.stdout + r.stderr)
    print("test_v153 ok")


if __name__ == "__main__":
    main()
