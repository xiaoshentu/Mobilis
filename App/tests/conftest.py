# -*- coding: utf-8 -*-
"""Run the test scripts under pytest:  pytest tests [-m "not slow and not gui"] [-k v120] [-n auto with xdist].

Each tests/test_*.py (and smoke_gui.py) is a stand-alone script; pytest runs it in a subprocess, exactly as
tests/run_all.py does, and reports it as one item. Markers: slow (the scripts run_all.py skips with --quick),
gui (needs tkinter and a display). The scripts are not imported by pytest (see python_files in pyproject.toml).
"""
import os
import subprocess
import sys
from pathlib import Path

import pytest

HERE = Path(__file__).resolve().parent
SLOW = {"smoke_gui.py", "test_v18.py", "test_v32.py"}
GUI = {"smoke_gui.py", "test_gui_real.py"}


def pytest_configure(config):
    config.addinivalue_line("markers", "slow: long-running script (skipped by run_all.py --quick)")
    config.addinivalue_line("markers", "gui: needs tkinter and a display")


def pytest_collect_file(parent, file_path):
    p = Path(file_path)
    if p.parent == HERE and p.suffix == ".py" and (p.name.startswith("test_") or p.name == "smoke_gui.py"):
        return ScriptFile.from_parent(parent, path=p)
    return None


class ScriptFile(pytest.File):
    def collect(self):
        item = ScriptItem.from_parent(self, name=self.path.name)
        if self.path.name in SLOW:
            item.add_marker(pytest.mark.slow)
        if self.path.name in GUI or "tkinter" in self.path.read_text(encoding="utf-8", errors="ignore"):
            item.add_marker(pytest.mark.gui)
        yield item


class ScriptItem(pytest.Item):
    def runtest(self):
        env = dict(os.environ, PYTHONIOENCODING="utf-8", MPLBACKEND="Agg")
        env.setdefault("MOBILIS_LANG", "en")
        import time
        sys.path.insert(0,str(HERE.parent/'mobility_tool'))
        from result_archive import Run
        run=Run('pytest')
        start=time.monotonic()
        env["MOBILIS_TEST_SCRIPT"]=self.path.name
        r = subprocess.run([sys.executable, str(self.path)], cwd=HERE.parent, capture_output=True, text=True,
                           encoding="utf-8", errors="replace", env=env)
        run.record(self.path,r,time.monotonic()-start)
        run.finish('failed' if r.returncode else 'passed')
        if r.returncode != 0:
            raise ScriptFailed((r.stdout + r.stderr)[-4000:])

    def repr_failure(self, excinfo):
        if isinstance(excinfo.value, ScriptFailed):
            return str(excinfo.value)
        return super().repr_failure(excinfo)

    def reportinfo(self):
        return self.path, 0, self.name


class ScriptFailed(Exception):
    pass
