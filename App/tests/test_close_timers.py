# -*- coding: utf-8 -*-
"""Closing or rebuilding the main window, or closing a task window, leaves no timer behind (no "invalid command name" text)."""
import os
import subprocess
import sys
import tempfile
from pathlib import Path

APP = Path(__file__).resolve().parent.parent
CODE = r'''
import sys, time, threading
import tkinter as tk
from mobility_tool import gui

def spin(w, seconds):
    end = time.time() + seconds
    while time.time() < end:
        w.update()
        time.sleep(0.02)

def timers(w):
    return w.tk.splitlist(w.tk.call("after", "info"))

app = gui.App()
app.home(); app.studio(); app.section(0); app.open_command("job-run"); app.open_cases()
spin(app, 0.6)
assert any("poll" in str(app.tk.call("after", "info", t)) for t in timers(app)), "no timer was running"

# closing one task window keeps the timers of the others
jobs = [w for w in app.winfo_children() if type(w).__name__ == "JobWindow"]
if not jobs:
    from mobility_tool.gui_jobs import JobWindow
    jobs = [JobWindow(app)]
    spin(app, 0.4)
jobs[0].destroy()
spin(app, 0.7)
names = " ".join(str(app.tk.call("after", "info", t)) for t in timers(app))
assert "poll" in names and "auto_queue" in names, names

# a background step that reports after its window is gone stays silent
case = next(w for w in app.winfo_children() if type(w).__name__ == "CaseWindow")
interp = app.tk
app.destroy()
assert not interp.splitlist(interp.call("after", "info"))
t = threading.Thread(target=lambda: case.post(case.log, "late")); t.start(); t.join()

# language or theme change: a new main window runs the event loop again
app = gui.App()
app.section(0)
spin(app, 1.0)
app.destroy()
print("CLOSED")
'''


def main():
    env = dict(os.environ, HOME=tempfile.mkdtemp(), PYTHONPATH=str(APP))
    env["USERPROFILE"] = env["HOME"]
    r = subprocess.run([sys.executable, "-c", CODE], capture_output=True, text=True, env=env, timeout=300)
    assert r.returncode == 0 and "CLOSED" in r.stdout, r.stdout + r.stderr
    for bad in ("invalid command name", "Traceback", "bgerror"):
        assert bad not in r.stderr, r.stderr
    print("test_close_timers: OK")


if __name__ == "__main__":
    main()
