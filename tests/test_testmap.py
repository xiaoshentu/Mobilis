# -*- coding: utf-8 -*-
"""Test selection (tests/testmap.py, run_all.py --changed/--since/--only), golden files (tests/golden.py) and the
pytest bridge (tests/conftest.py)."""
import json
import os
import subprocess
import sys
import tempfile
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
sys.path.insert(0, str(HERE))
os.environ.setdefault("MPLBACKEND", "Agg")
import testmap  # noqa: E402

data = testmap.build()
assert len(data["modules"]) > 100 and "ct-number" in data["commands"] and "ctnumber" in data["commands"]["ct-number"]
assert "test_v120.py" in data["tests"] and "ctnumber" in data["tests"]["test_v120.py"]

# a leaf module selects its own tests, not the whole suite
sel = testmap.select(["mobility_tool/ctnumber.py"], data)
assert "test_v120.py" in sel and "test_v06.py" not in sel and len(sel) < 10, sel
# a module imported at module level propagates to its importers' tests (filmsclc imports filmkmc)
sel_k = testmap.select(["mobility_tool/filmkmc.py"], data)
assert "test_v89.py" in sel_k and len(sel_k) < len(data["tests"]) // 2, len(sel_k)
# a changed test always runs itself; a test helper selects the tests that import it
assert testmap.select(["tests/test_v06.py"], data) == ["test_v06.py"]
assert "test_v120.py" in testmap.select(["tests/fake_fchk.py"], data)

# cli files: only the commands whose parser / function changed, when the old source is known
cli = ROOT / "mobility_tool" / "cli_screening.py"
src = cli.read_text(encoding="utf-8")
old = src.replace('help="Calibrate computed Tg on measured ones', 'help="Calibrate the computed Tg on measured ones')
assert old != src
cmds = testmap.hub_commands(cli, old)
assert cmds == {"tg-calib"}, cmds
assert testmap.hub_commands(cli, src) == set()
sel_c = testmap.select(["mobility_tool/cli_screening.py"], data, {"mobility_tool/cli_screening.py": old})
assert sel_c and all("tg-calib" in (HERE / t).read_text(encoding="utf-8") for t in sel_c), sel_c

# --since with a folder copy of the sources: nothing changed → nothing selected
tmp = Path(tempfile.mkdtemp())
for key in ("mobility_tool", "tests"):
    (tmp / key).mkdir()
    for p in (ROOT / key).glob("*.py"):
        (tmp / key / p.name).write_bytes(p.read_bytes())
assert testmap.changed_since(tmp) == []
(tmp / "mobility_tool" / "ctnumber.py").write_text("# old\n", encoding="utf-8")
assert testmap.changed_since(tmp) == ["mobility_tool/ctnumber.py"]

env = dict(os.environ, PYTHONIOENCODING="utf-8")
r = subprocess.run([sys.executable, str(HERE / "run_all.py"), "--since", str(tmp), "--list"], capture_output=True,
                   text=True, encoding="utf-8", env=env, cwd=ROOT)
assert r.returncode == 0 and "test_v120.py" in r.stdout and "test_v06.py" not in r.stdout, r.stdout + r.stderr
r = subprocess.run([sys.executable, str(HERE / "run_all.py"), "--only", "test_v06.py,test_v07.py", "--list"],
                   capture_output=True, text=True, encoding="utf-8", env=env, cwd=ROOT)
assert r.stdout.split() == ["test_v06.py", "test_v07.py"], r.stdout

# golden files
import golden  # noqa: E402
golden.DIR = tmp / "golden"
assert golden.check("g", {"a": [1.0, 2.0], "s": "x"})
assert golden.check("g", {"a": [1.0, 2.0 + 1e-9], "s": "x"}, rtol=1e-6)
for bad in ({"a": [1.0, 2.1], "s": "x"}, {"a": [1.0], "s": "x"}, {"a": [1.0, 2.0]}, {"a": [1.0, 2.0], "s": "y"}):
    try:
        golden.check("g", bad)
    except AssertionError:
        pass
    else:
        raise AssertionError(f"golden accepted {bad}")
assert json.loads((golden.DIR / "g.json").read_text(encoding="utf-8"))["a"] == [1.0, 2.0]

# pytest bridge (only when pytest is installed)
try:
    import pytest  # noqa: F401
    r = subprocess.run([sys.executable, "-m", "pytest", "--collect-only", "-q", "-m", "not slow and not gui",
                        "-p", "no:cacheprovider", "tests"], capture_output=True, text=True, encoding="utf-8",
                       cwd=ROOT, env=env)
    assert r.returncode == 0 and "test_v120.py" in r.stdout and "smoke_gui.py" not in r.stdout, r.stdout + r.stderr
except ImportError:
    print("pytest not installed: bridge not checked")
print("ok")
