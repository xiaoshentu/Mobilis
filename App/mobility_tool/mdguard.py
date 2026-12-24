# -*- coding: utf-8 -*-
"""Speed test, slow-down guard and continuation of GROMACS runs (film-run, bulk-run, job-run).

speed_test  the run input of the coming stage is started with 1/4, 1/2 and all usable threads for a few seconds each;
            the smallest count that is nearly as fast as the best one is used. A machine that is fully loaded has no
            reserve for other programs, so the largest count must be clearly faster to be chosen.
watch       mdrun reports its step every 100 steps. When the speed of the last minutes falls below a tenth of the
            tested speed, the run is stopped at a checkpoint and continued with half the threads; after two
            reductions it stops with a message instead of running for days.
resume      a stage with a checkpoint is continued from it when its inputs are the ones it was started with.

The reason for the guard: with more threads than one Windows processor group holds (64), and on a loaded machine also
below that, the speed can drop by a factor of about 1000 without any error message.
"""
import hashlib
import os
import re
import shutil
import subprocess
import sys
import time

from ._jobs_text import msg
from .parallel_limits import mdrun_threads

STEP = re.compile(rb"(?:^|[\r\n])step\s+(\d+)[ ,]")
SLOW_RATIO = 0.1            # of the tested speed
FLOOR = 500.0               # atoms · ns / day / thread; working machines give 10⁴ and more
AUTO_WITHOUT_TEST = 32
DEFAULT_MAX_HOURS = 168.0


class SlowRun(RuntimeError):
    """The run would take too long; nothing is lost, the checkpoint stays."""


class Stopped(RuntimeError):
    """Stopped on request; the checkpoint stays."""


def _env(name, default):
    try:
        return float(os.environ.get(name, "") or default)
    except ValueError:
        return float(default)


def nt_arg(text):
    """--nt: a number, or auto (0)."""
    s = str(text).strip().lower()
    if s in ("auto", "0", ""):
        return 0
    n = int(s)
    if n < 1:
        raise ValueError("--nt")
    return n


def logical_cpus():
    return getattr(os, "process_cpu_count", os.cpu_count)() or os.cpu_count() or 1


def candidates(nt=0, cpus=None, platform=None):
    """Thread counts to test, smallest first."""
    if nt:
        return [mdrun_threads(nt, platform=platform)]
    top = mdrun_threads(cpus or logical_cpus(), platform=platform)
    return sorted({max(1, top // 4), max(1, top // 2), top})


def choose(table, top):
    """table: [(threads, steps/s)]. The smallest count unless more threads are worth it: +15 %, and +30 % for the
    count that fills the machine (top)."""
    good = [(n, v) for n, v in sorted(table) if v]
    if not good:
        return None
    n0, v0 = good[0]
    for n, v in good[1:]:
        if v > v0 * (1.30 if n >= top and n > 8 else 1.15):
            n0, v0 = n, v
    return n0, v0


def ns_day(speed, dt_ps=0.002):
    return speed * dt_ps * 86.4


def mdp_value(path, key, default=None):
    want = key.lower().replace("_", "-")
    with open(path, encoding="utf-8", errors="ignore") as fh:
        for ln in fh:
            k, _, v = ln.split(";")[0].partition("=")
            if k.strip().lower().replace("_", "-") == want and v.strip():
                return v.split()[0]
    return default


def mdp_steps(path):
    """(steps, dt in ps, dynamics?)"""
    md = not str(mdp_value(path, "integrator", "md")).lower().startswith(("steep", "cg", "l-bfgs"))
    return int(float(mdp_value(path, "nsteps", 0))), float(mdp_value(path, "dt", 0.001)), md


def gro_atoms(path):
    with open(path, encoding="utf-8", errors="ignore") as fh:
        fh.readline()
        return int(fh.readline().split()[0])


# ------------------------------------------------------------------------------------------------ processes
_JOB = None


def _limits():
    """The Windows structure JOBOBJECT_EXTENDED_LIMIT_INFORMATION with "end the processes when the job is closed"."""
    import ctypes
    from ctypes import c_int64, c_size_t, c_uint32, c_uint64

    class Info(ctypes.Structure):
        _fields_ = [("process_time", c_int64), ("job_time", c_int64), ("flags", c_uint32), ("min_set", c_size_t),
                    ("max_set", c_size_t), ("active", c_uint32), ("affinity", c_size_t), ("priority", c_uint32),
                    ("scheduling", c_uint32), ("io", c_uint64 * 6), ("memory", c_size_t * 4)]
    return Info(flags=0x2000)


def tie(p):
    """Windows: a gmx.exe we started ends together with this program, also when the window is closed or the program is
    killed; otherwise it would go on using the processors and hold its output files."""
    global _JOB
    if sys.platform != "win32":
        return
    try:
        import ctypes
        k = ctypes.WinDLL("kernel32", use_last_error=True)
        k.CreateJobObjectW.restype = ctypes.c_void_p
        k.CreateJobObjectW.argtypes = [ctypes.c_void_p, ctypes.c_wchar_p]
        k.SetInformationJobObject.argtypes = [ctypes.c_void_p, ctypes.c_int, ctypes.c_void_p, ctypes.c_uint32]
        k.AssignProcessToJobObject.argtypes = [ctypes.c_void_p, ctypes.c_void_p]
        if _JOB is None:
            info, job = _limits(), k.CreateJobObjectW(None, None)
            if not job or not k.SetInformationJobObject(job, 9, ctypes.byref(info), ctypes.sizeof(info)):
                return
            _JOB = job
        k.AssignProcessToJobObject(_JOB, int(p._handle))
    except (OSError, AttributeError, ValueError):       # the run itself does not depend on this
        pass


def _locked(path):
    """True when another program holds the file open (Windows only: renaming it to its own name then fails)."""
    if sys.platform != "win32" or not os.path.exists(path):
        return False
    try:
        os.rename(path, path)
    except PermissionError:
        return True
    return False


def check_free(cwd, stage, wait=20):
    """Stop with an explanation when files of the stage are held by another program, e.g. a gmx.exe left over from an
    earlier run. Waits a little first: files of a run that has just ended are released with a delay."""
    t0 = time.monotonic()
    while True:
        held = [stage + e for e in (".log", ".edr", ".xtc", ".trr", ".cpt") if _locked(os.path.join(cwd, stage + e))]
        if not held:
            return
        if time.monotonic() - t0 > wait:
            raise RuntimeError(msg("in_use", files=", ".join(held)))
        time.sleep(1)


def _end(p, wait=60):
    """mdrun writes a checkpoint when it is asked to stop (not on Windows, where the last one written is used)."""
    if p.poll() is None:
        p.terminate()
        try:
            p.wait(wait)
        except subprocess.TimeoutExpired:
            p.kill()
            p.wait()


class _Tail:
    """Step numbers appended to a growing log file."""

    def __init__(self, path):
        self.path, self.pos, self.rest, self.step = path, os.path.getsize(path) if os.path.exists(path) else 0, b"", None

    def read(self):
        try:
            with open(self.path, "rb") as fh:
                fh.seek(self.pos)
                new = fh.read()
        except OSError:
            return self.step
        if new:
            self.pos += len(new)
            buf = self.rest + new
            hits = STEP.findall(buf)
            if hits:
                self.step = int(hits[-1])
            self.rest = buf[-40:]
        return self.step


def stop_requested():
    f = os.environ.get("MOBILIS_STOP_FILE", "")
    return bool(f) and os.path.exists(f)


def probe(cmd, tpr, nt, cwd, seconds=None, extra=()):
    """Steps per second of a short run in <cwd>/speed_test (None: no answer)."""
    seconds = seconds or _env("MOBILIS_SPEED_SECONDS", 10)
    d = os.path.join(cwd, "speed_test")
    os.makedirs(d, exist_ok=True)
    log = os.path.join(d, f"nt{nt}.txt")
    open(log, "wb").close()
    args = cmd + ["mdrun", "-v", "-s", os.path.abspath(os.path.join(cwd, tpr)), "-deffnm", f"nt{nt}", "-nt", str(nt),
                  "-notunepme", "-noconfout"] + list(extra)
    tail, first, last, t0 = _Tail(log), None, None, time.monotonic()
    with open(log, "ab") as fh:
        p = subprocess.Popen(args, cwd=d, stdout=fh, stderr=subprocess.STDOUT, stdin=subprocess.DEVNULL)
        tie(p)
        try:
            while p.poll() is None:
                time.sleep(0.1)
                now, s = time.monotonic(), tail.read()
                if s is not None and s > 0:
                    if first is None:
                        first = (now, s)
                    elif s > first[1]:
                        last = (now, s)
                    if now - first[0] > seconds and (last or now - first[0] > 3 * seconds):
                        break
                elif now - t0 > 6 * seconds + 15:      # not even 100 steps: far too slow (or it does not start)
                    break
                if stop_requested():
                    raise Stopped(msg("stopped"))
            rc = p.poll()
        finally:
            _end(p, 20)
    if rc not in (None, 0):
        with open(log, encoding="utf-8", errors="ignore") as fh:
            return {"nt": nt, "speed": None, "error": fh.read()[-1500:]}
    if first and last:
        return {"nt": nt, "speed": (last[1] - first[1]) / (last[0] - first[0])}
    if rc == 0:                                        # the whole stage was shorter than the test
        m = None
        lg = os.path.join(d, f"nt{nt}.log")
        if os.path.exists(lg):
            with open(lg, encoding="utf-8", errors="ignore") as fh:
                m = re.search(r"Performance:\s+([\d.]+)", fh.read())
        return {"nt": nt, "speed": None, "ns_day": float(m.group(1)) if m else None, "finished": True}
    dt = time.monotonic() - t0
    return {"nt": nt, "speed": (first[1] if first else 50) / dt}


def speed_test(gmx, stage, mdp, atoms, nt, cwd, echo=print, extra=(), dense=True):
    """Choose the thread count for <stage>.tpr. Returns {nt, speed, ns_day, table}; speed None if nothing could be
    measured. Raises SlowRun when even the best count is far below what a working machine gives."""
    from .film import _cmd, _dd_failed
    dt = mdp_steps(os.path.join(cwd, mdp))[1]
    cand = candidates(nt)
    top = mdrun_threads(logical_cpus())
    echo(msg("test_start", stage=stage, cand=", ".join(map(str, cand))))
    table = []
    for n in cand:
        r = probe(_cmd(gmx), f"{stage}.tpr", n, cwd, extra=extra)
        if r.get("error") and _dd_failed(r["error"]) and "-ntmpi" not in extra:
            r = probe(_cmd(gmx), f"{stage}.tpr", n, cwd, extra=list(extra) + ["-ntmpi", "1"])
        if r.get("ns_day") and not r["speed"]:
            r["speed"] = r["ns_day"] / (dt * 86.4)
        table.append(r)
        echo(msg("test_row", nt=n, v=f"{ns_day(r['speed'], dt):.3g}") if r["speed"] else msg("test_none", nt=n))
    shutil.rmtree(os.path.join(cwd, "speed_test"), ignore_errors=True)
    best = choose([(r["nt"], r["speed"]) for r in table], top)
    if best is None:
        n = cand[0] if nt else min(top, AUTO_WITHOUT_TEST)
        echo(msg("test_failed", nt=n))
        return {"nt": n, "speed": None, "table": []}
    n, v = best
    out = {"nt": n, "speed": v, "ns_day": ns_day(v, dt), "atoms": atoms, "cpus": logical_cpus(), "stage": stage,
           "dense": dense, "time": time.strftime("%Y-%m-%d %H:%M:%S"),
           "table": [[r["nt"], round(ns_day(r["speed"], dt), 4) if r["speed"] else None] for r in table]}
    echo(msg("test_choice", nt=n, v=f"{out['ns_day']:.3g}"))
    if atoms and out["ns_day"] * atoms / n < _env("MOBILIS_SPEED_FLOOR", FLOOR):
        raise SlowRun(msg("too_slow", v=f"{out['ns_day']:.2g}", atoms=atoms, nt=n))
    return out


def check_eta(hours, max_hours, echo=print, rough=False):
    echo(msg("eta_rough" if rough else "eta", t=duration(hours)))
    if max_hours and hours > max_hours and not rough:
        raise SlowRun(msg("eta_long", t=duration(hours), limit=duration(max_hours)))


def duration(hours):
    m = max(0, int(round(hours * 60)))
    if m < 60:
        return msg("minutes", n=max(1, m))
    return msg("hours", n=f"{hours:.1f}") if hours < 48 else msg("days", n=f"{hours / 24:.1f}")


def fatal(path, start=0):
    """The first "Fatal error" that gmx wrote after byte <start>, on one line ("" if there is none)."""
    with open(path, encoding="utf-8", errors="ignore") as fh:
        fh.seek(start)
        m = re.search(r"(?:Fatal error|Error in user input|Inconsistency in user input):\s*\n(.*?)(?:\n\s*\n|\Z)", fh.read(), re.S)
    return ": " + " ".join(m.group(1).split())[:300] if m else ""


def run_watched(cmd, args, log, cwd, speed=None, nsteps=0, label="", echo=print):
    """Run mdrun, report progress and compare its speed with the tested one.
    Returns "done" or "slow"; raises RuntimeError on failure, Stopped on request."""
    window = _env("MOBILIS_SLOW_WINDOW", 300)
    every = _env("MOBILIS_PROGRESS_SECONDS", 600)
    lp = os.path.join(cwd, log)
    open(lp, "ab").close()
    tail, start, failed, looked = _Tail(lp), os.path.getsize(lp), None, time.monotonic()
    grace = _env("MOBILIS_FATAL_SECONDS", 30)
    if "-v" not in args:
        args = args + ["-v"]
    hist, said, last_poll = [], time.monotonic(), time.monotonic()
    with open(lp, "ab") as fh:
        p = subprocess.Popen(cmd + args, cwd=cwd, stdout=fh, stderr=subprocess.STDOUT, stdin=subprocess.DEVNULL)
        tie(p)
        try:
            pause = 0.05
            while p.poll() is None:
                time.sleep(pause)
                pause = min(2.0, pause * 1.5)
                now, step = time.monotonic(), tail.read()
                if now - last_poll > 60:              # the computer slept: start a new window
                    hist = []
                last_poll = now
                if stop_requested():
                    _end(p)
                    raise Stopped(msg("stopped"))
                if now - looked > grace / 3:           # gmx reported a fatal error but does not exit: end it
                    looked = now
                    failed = (failed or now) if fatal(lp, max(start, os.path.getsize(lp) - 20000)) else None
                    if failed and now - failed > grace:
                        _end(p, 10)
                        break
                if not speed:
                    continue
                hist.append((now, step or 0))
                while len(hist) > 2 and now - hist[1][0] >= window:
                    hist.pop(0)
                (t0, s0), s = hist[0], step or 0
                if now - t0 < window:
                    continue
                v = max(0, s - s0) / (now - t0)
                if v < SLOW_RATIO * speed:
                    _end(p)
                    if p.returncode == 0 and nsteps and s >= nsteps:
                        return "done"
                    return "slow"
                if now - said > every and nsteps and v:
                    said = now
                    echo(msg("progress", label=label, pct=f"{100 * s / nsteps:.0f}", t=duration((nsteps - s) / v / 3600)))
        except BaseException:
            _end(p)
            raise
    if p.returncode != 0 or failed:
        raise RuntimeError(msg("gmx_failed", cmd="mdrun", log=log) + fatal(lp, start))
    return "done"


# ------------------------------------------------------------------------------------------------ continuation
def signature(cwd, files):
    """Content of the inputs of a stage (mdp, topology with its includes, start structure)."""
    h = hashlib.sha256()
    todo = list(files)
    if "topol.top" in todo:
        with open(os.path.join(cwd, "topol.top"), encoding="utf-8", errors="ignore") as fh:
            todo += re.findall(r'^\s*#include\s+"([^"]+)"', fh.read(), re.M)
    for f in todo:
        p = os.path.join(cwd, f)
        h.update(os.path.basename(f).encode())
        if os.path.exists(p):
            with open(p, "rb") as fh:
                h.update(fh.read())
    return h.hexdigest()


def can_resume(cwd, stage, files, saved=None):
    """A checkpoint of this stage that belongs to the present inputs. saved: the signature stored when the stage was
    started; a run started by an older version has none, there the run input must be newer than the files."""
    need = [os.path.join(cwd, stage + e) for e in (".tpr", ".cpt", ".log")]
    if not all(os.path.isfile(p) and os.path.getsize(p) for p in need):
        return False
    if saved:
        return saved == signature(cwd, files)
    t = os.path.getmtime(need[0])
    return os.path.getmtime(need[1]) >= t and all(
        os.path.getmtime(os.path.join(cwd, f)) <= t + 2 for f in files if os.path.exists(os.path.join(cwd, f)))


def set_aside(cwd, stage):
    """Move the files of an unusable partial run out of the way (kept in <stage>_old_N)."""
    k = 1
    while os.path.exists(os.path.join(cwd, f"{stage}_old_{k}")):
        k += 1
    d = os.path.join(cwd, f"{stage}_old_{k}")
    os.makedirs(d)
    for e in (".cpt", "_prev.cpt", ".log", ".edr", ".xtc", ".trr"):
        p = os.path.join(cwd, stage + e)
        if os.path.exists(p):
            shutil.move(p, d)
    return d


def cmd_quote(args):
    return subprocess.list2cmdline(args) if sys.platform == "win32" else " ".join(args)
