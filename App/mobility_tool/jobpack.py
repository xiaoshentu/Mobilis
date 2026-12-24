# -*- coding: utf-8 -*-
"""Job packages: one form for everything that runs for hours on another computer (job-pack writes, job-run runs).

A package is a folder with the inputs, job.json (the steps, the checksums of the inputs, the lowest Mobilis version and
what every step must produce), 1_check.bat, 2_run.bat, run.sh and run_job.py, which looks for a suitable Mobilis.

    md        folders of bulk-setup / film-setup; bulk-run / film-run with speed test, guard and continuation
    gaussian  a folder of .gjf / .com files; finished jobs are kept, jobs run after the ones whose .chk they read, and
              an input whose .chk is gone takes the structure from the output of that job
    command   any Mobilis command with --out; input files are copied into the package

A step counts as finished only when its results pass the check. The result package <name>_upload.zip is written when
all steps are finished; otherwise only the logs are packed (<name>_logs.zip).
"""
import csv
import hashlib
import json
import math
import os
import re
import shlex
import shutil
import signal
import subprocess
import sys
import time
import zipfile
from pathlib import Path

from . import __version__
from . import mdguard as MG
from ._jobs_text import TEXT, msg

IS_WIN = sys.platform == "win32"
OUT_FLAGS = ("--out", "--outdir", "--json", "--csv", "--output", "--plot")
NOT_IN_PACKAGE = ("job-pack", "job-run", "run", "project", "gui", "bulk-run", "film-run", "dep-scan")
JUNK = shutil.ignore_patterns("#*#", "*.trr", "speed_test", "*_old_*", ".active", "scratch", "*.rwf", "__pycache__")
STATE = "state.json"


def _digest(p):
    h = hashlib.sha256()
    with open(p, "rb") as fh:
        for b in iter(lambda: fh.read(1 << 20), b""):
            h.update(b)
    return h.hexdigest()


def _name(s):
    s = re.sub(r"[^A-Za-z0-9._-]+", "_", s).strip("._")
    return s or "job"


# ---------------------------------------------------------------------------------------------------- writing
def _out_value(argv):
    for i, x in enumerate(argv):
        if x in OUT_FLAGS and i + 1 < len(argv):
            return argv[i + 1]
        if x.split("=", 1)[0] in OUT_FLAGS and "=" in x:
            return x.split("=", 1)[1]
    return None


def _copy_input(src, root, used):
    """Copy a file or folder into inputs/ (one copy per source). Returns the path inside the package."""
    src = Path(src).resolve()
    if src in used:
        return used[src]
    k, rel = 1, Path("inputs") / src.name
    while str(rel) in used.values() or (root / rel).exists():
        k += 1
        rel = Path("inputs") / str(k) / src.name
    (root / rel).parent.mkdir(parents=True, exist_ok=True)
    if src.is_dir():
        shutil.copytree(src, root / rel, ignore=JUNK)
    else:
        shutil.copy2(src, root / rel)
    used[src] = rel.as_posix()
    return used[src]


_FILE_LIKE = re.compile(r"\.(gro|csv|json|itp|log|out|fchk|fch|cif|xyz|gjf|com|punch|xtc|tpr|txt|npz|top)$", re.I)


def _localise(argv, root, used, made, base, echo):
    """Copy the inputs named in a command and rewrite its paths. made: {output prefix: path in the package}."""
    out, k = [argv[0]], 1

    def one(v):
        for old, new in made.items():                         # the result of an earlier step
            if v == old or (v.startswith(old) and v[len(old):len(old) + 1] in ("_", ".", "/", "\\")):
                return new + v[len(old):].replace("\\", "/")
        p = base / os.path.expanduser(v)
        if v and v not in (".", "..") and not re.fullmatch(r"[-+\d.eE]+", v) and p.exists():
            return _copy_input(p, root, used)
        if _FILE_LIKE.search(v):
            raise ValueError(msg("pk_input", path=v))
        return v

    def value(v):
        if (base / os.path.expanduser(v)).exists():
            return one(v)
        head, eq, tail = v.partition("=")
        if eq and re.fullmatch(r"[\w:+-]+", head):
            return head + "=" + ",".join(one(t) for t in tail.split(","))
        return ",".join(one(t) for t in v.split(",")) if "," in v else one(v)
    while k < len(argv):
        x = argv[k]
        flag, eq, v = x.partition("=")
        if flag in OUT_FLAGS and (eq or k + 1 < len(argv)):
            if not eq:
                k += 1
                v = argv[k]
            new = "results/" + _name(os.path.basename(v.rstrip("/\\")))
            made[v] = new
            out += [flag, new]
        elif x.startswith("--"):
            out.append(flag + "=" + value(v) if eq else x)
        else:
            out.append(value(x))
        k += 1
    return out


def _expected_sites(argv, root):
    """Rows and frames site-disorder must give (None when options change the number of molecules)."""
    from .cli import build_parser
    a = build_parser().parse_args(argv)
    if a.trim_z or a.max_sites:
        return None
    nf = ns = 0
    for g in a.gro:
        with open(root / g, encoding="utf-8", errors="ignore") as fh:
            L = fh.read().splitlines()
        i, per = 0, []
        while i + 1 < len(L) and L[i + 1].strip().isdigit():
            n = int(L[i + 1])
            per.append(len({r[:10] for r in L[i + 2:i + 2 + n] if not a.res or r[5:10].strip() in a.res}))
            i += n + 3
        per = per[-a.frames:] if a.frames else per
        nf, ns = nf + len(per), ns + sum(per)
    return {"frames": nf, "rows": ns, "states": list(a.states)}


def split_command(text):
    parts = shlex.split(text, posix=not (IS_WIN or "\\" in text))
    parts = [p[1:-1] if len(p) > 1 and p[0] == p[-1] and p[0] in "\"'" else p for p in parts]
    while parts and (parts[0].lower() in ("mobilis", "python", "python3", "-m", "mobility_tool") or parts[0].lower().endswith(
            ("python.exe", "mobilisCLI.bat".lower()))):
        parts = parts[1:]
    return parts


def pack(out, name=None, md=(), gaussian=(), commands=(), frames=20, frame_ps=100.0, nt=0, max_hours=MG.DEFAULT_MAX_HOURS,
         make_zip=False, base=None, echo=print):
    """Write a package folder; commands: command lines (text or argument lists). Returns its path."""
    if not (md or gaussian or commands):
        raise ValueError(msg("pk_none"))
    root = Path(out).resolve()
    if root.exists() and (not root.is_dir() or any(root.iterdir())):
        raise ValueError(msg("pk_exists", path=root))
    base = Path(base or os.getcwd())
    name = _name(name or root.name)
    fresh = not root.exists()
    root.mkdir(parents=True, exist_ok=True)
    try:
        steps = _fill(root, base, md, gaussian, commands, frames, frame_ps, nt, echo)
        inputs = {p.relative_to(root).as_posix(): _digest(p) for p in sorted(root.rglob("*")) if p.is_file()}
        job = {"schema": 1, "name": name, "created": time.strftime("%Y-%m-%d %H:%M:%S"), "min_version": __version__,
               "app": str(Path(__file__).resolve().parents[1]), "max_hours": max_hours, "steps": steps, "inputs": inputs}
        (root / "job.json").write_text(json.dumps(job, ensure_ascii=False, indent=1), encoding="utf-8")
        shutil.copy2(Path(__file__).with_name("_job_boot.py"), root / "run_job.py")
        _starters(root, name, steps)
    except BaseException:
        if fresh:
            shutil.rmtree(root, ignore_errors=True)
        raise
    result = root
    if make_zip:
        result = root.with_name(root.name + ".zip")
        with zipfile.ZipFile(result, "w", zipfile.ZIP_DEFLATED) as z:
            for p in sorted(root.rglob("*")):
                if p.is_file():
                    z.write(p, Path(root.name) / p.relative_to(root))
    size = result.stat().st_size if result.is_file() else sum(p.stat().st_size for p in root.rglob("*") if p.is_file())
    echo(msg("pk_done", path=result, n=len(steps), mb=f"{size / 1e6:.1f}"))
    echo(msg("pk_next", up=f"{name}_upload.zip"))
    return root


def _fill(root, base, md, gaussian, commands, frames, frame_ps, nt, echo):
    steps, used, made, seen = [], {}, {}, set()

    def sub(kind, src):
        n = _name(src.name)
        if (kind, n) in seen:
            raise ValueError(msg("pk_same", name=n))
        seen.add((kind, n))
        return Path(kind) / n
    for m in md:
        src = (base / m).resolve()
        kind = "bulk" if (src / "bulk.json").is_file() else "film" if (src / "film.json").is_file() else None
        if not kind:
            raise ValueError(msg("pk_md", path=src))
        rel = sub("md", src)
        st = {"kind": kind, "dir": rel.as_posix(), "title": src.name, "nt": nt}
        if kind == "bulk":
            ps = json.loads((src / "bulk.json").read_text(encoding="utf-8"))["prod_ps"]
            if frames and (frames - 1) * frame_ps > ps:
                raise ValueError(msg("pk_frames", path=src.name, ps=f"{ps:g}", n=frames, dt=f"{frame_ps:g}"))
            st.update(frames=frames, frame_ps=frame_ps)
        shutil.copytree(src, root / rel, ignore=JUNK)
        steps.append(st)
    for g in gaussian:
        src = (base / g).resolve()
        if not src.is_dir() or not _gjfs(src):
            raise ValueError(msg("pk_gjf", path=src))
        rel = sub("gaussian", src)
        shutil.copytree(src, root / rel, ignore=JUNK)
        steps.append({"kind": "gaussian", "dir": rel.as_posix(), "title": src.name})
    from .cli import build_parser
    for c in commands:
        argv = list(c) if isinstance(c, (list, tuple)) else split_command(c)
        text = " ".join(argv)
        if not argv:
            continue
        if argv[0] in NOT_IN_PACKAGE:
            raise ValueError(msg("pk_nested", cmd=argv[0]))
        try:
            import contextlib
            import io
            err = io.StringIO()
            with contextlib.redirect_stderr(err), contextlib.redirect_stdout(io.StringIO()):
                build_parser().parse_args(argv)
        except SystemExit:
            raise ValueError(msg("pk_cmd", cmd=text) + "\n" + (err.getvalue().strip().splitlines() or [""])[-1]) from None
        if not _out_value(argv):
            raise ValueError(msg("pk_out", cmd=argv[0]))
        new = _localise(argv, root, used, made, base, echo)
        st = {"kind": "command", "argv": new, "out": _out_value(new), "title": argv[0]}
        if argv[0] == "site-disorder":
            st["sites"] = _expected_sites(new, root)
        steps.append(st)
    if commands:
        (root / "results").mkdir(exist_ok=True)
    for k, s in enumerate(steps, 1):
        s["id"] = f"{k:02d}"
    return steps


BAT = """@echo off
setlocal EnableExtensions DisableDelayedExpansion
cd /d "%~dp0"
set "PYTHONUTF8=1"
set "RUN="
if defined MOBILIS_RUNTIME set "RUN="%MOBILIS_RUNTIME%""
if not defined RUN where python >nul 2>nul && set "RUN=python"
if not defined RUN where py >nul 2>nul && set "RUN=py -3"
if not defined RUN (
 echo Python not found. Install Python 3.9 or newer, or set MOBILIS_RUNTIME to python.exe
 pause
 exit /b 9
)
%RUN% run_job.py @ARGS@%*
set "rc=%errorlevel%"
echo.
if "%rc%"=="0" (echo [OK] exit code 0) else (echo [NOT FINISHED] exit code %rc%, see run_log.txt)
pause
exit /b %rc%
"""


def _starters(root, name, steps):
    for fn, args in (("1_check.bat", "--check "), ("2_run.bat", "")):
        (root / fn).write_bytes(BAT.replace("@ARGS@", args).replace("\n", "\r\n").encode("ascii"))
    (root / "run.sh").write_text('#!/bin/bash\ncd "$(dirname "$0")"\nexec "${MOBILIS_RUNTIME:-python3}" run_job.py "$@"\n',
                                 encoding="ascii", newline="\n")
    os.chmod(root / "run.sh", 0o755)
    kinds = {s["kind"] for s in steps}
    zh, en = [], []
    if kinds & {"bulk", "film"}:
        zh.append(TEXT["r_gmx"][0])
        en.append(TEXT["r_gmx"][1])
    if "gaussian" in kinds:
        zh.append(TEXT["r_gau"][0])
        en.append(TEXT["r_gau"][1])
    up = f"{name}_upload.zip"
    readme = [TEXT["r_steps"][k].format(up=up, v=__version__) + "\n" + "\n".join(x) for k, x in ((0, zh), (1, en))]
    (root / "README.md").write_text(f"# {name}\n\n" + "\n\n---\n\n".join(readme) + "\n", encoding="utf-8")


# ---------------------------------------------------------------------------------------------------- running
class StepError(Exception):
    pass


class Runner:
    def __init__(self, root, gmx=None, gaussian_dir=None, nt=None, max_hours=None, test=True, echo=print):
        self.root = Path(root).resolve()
        if not (self.root / "job.json").is_file():
            raise ValueError(msg("no_job", path=self.root))
        self.job = json.loads((self.root / "job.json").read_text(encoding="utf-8"))
        self.gmx = gmx or os.environ.get("GMX") or "gmx"
        self.gdir = gaussian_dir or os.environ.get("G16DIR") or None
        self.nt, self.test, self._echo = nt, test, echo
        self.max_hours = self.job.get("max_hours", 0) if max_hours is None else max_hours
        self.state = {"steps": {}}
        if (self.root / STATE).is_file():
            try:
                self.state = json.loads((self.root / STATE).read_text(encoding="utf-8"))
            except ValueError:
                pass
        self.state.setdefault("steps", {})
        self.ginfo = None

    def say(self, text):
        self._echo(text)
        with open(self.root / "run_log.txt", "a", encoding="utf-8") as fh:
            fh.write(str(text) + "\n")

    def save(self):
        from .workbench import write
        write(self.root / STATE, self.state)

    def mark(self, st, status, note=""):
        self.state["steps"].setdefault(st["id"], {}).update(status=status, note=note, time=time.strftime("%Y-%m-%d %H:%M:%S"))
        self.save()

    # ------------------------------------------------------------------------------------------ check
    def check(self):
        """Errors and warnings before anything is started."""
        from .jobs import find_gaussian, path_problems
        from .workbench import resources
        bad, warn = [], []
        r = resources(self.root)
        self.say(msg("ck_head", name=self.job["name"]) + "   " + time.strftime("%Y-%m-%d %H:%M:%S"))
        self.say(msg("ck_env", v=__version__, py=sys.version.split()[0], cpu=r["cpu"], ram=r["ram_available_GiB"], disk=r["disk_free_GiB"]))

        def vt(s):
            return tuple(int(x) for x in re.findall(r"\d+", s)[:3])
        if vt(__version__) < vt(self.job["min_version"]):
            bad.append(msg("ck_version", need=self.job["min_version"], have=__version__))
        live = {}
        for f, h in self.job["inputs"].items():
            p = self.root / f
            live[f] = _digest(p) if p.is_file() else None
        self.live = live
        # files the runs themselves rewrite are not inputs in the strict sense
        own = re.compile(r"^md/.*(/(bulk|film)\.json|/film_current\.gro|/topol\.top|/index\.ndx|\.itp|\.(cpt|log|edr|tpr|xtc|xvg)|_gmx\.log)$|\.(out|log|fchk|chk)$")
        miss = [f for f, h in live.items() if h is None and not own.search(f)]
        if miss:
            bad.append(msg("ck_missing", files=", ".join(miss[:8]) + (" …" if len(miss) > 8 else "")))
        diff = [f for f, h in live.items() if h and h != self.job["inputs"][f] and not own.search(f)]
        if diff:
            warn.append(msg("ck_changed", files=", ".join(diff[:8]) + (" …" if len(diff) > 8 else "")))
        kinds = {s["kind"] for s in self.job["steps"]}
        if kinds & {"bulk", "film"}:
            v = gmx_version(self.gmx)
            if v is None:
                bad.append(msg("ck_gmx", gmx=self.gmx))
            elif v and v < 2021:
                bad.append(msg("ck_gmxv", v=v))
        if "gaussian" in kinds:
            self.ginfo = find_gaussian(self.gdir)
            if not self.ginfo:
                bad.append(msg("ck_g16"))
            if IS_WIN and path_problems(self.root):
                warn.append(msg("ck_path"))
            if r["disk_free_GiB"] < 20:
                warn.append(msg("ck_disk", n=r["disk_free_GiB"]))
            for s in self.job["steps"]:
                if s["kind"] == "gaussian":
                    b, w = check_gaussian(self.root / s["dir"], r["ram_available_GiB"])
                    bad, warn = bad + b, warn + w
        elif r["disk_free_GiB"] < 2:
            warn.append(msg("ck_disk", n=r["disk_free_GiB"]))
        for w in warn:
            self.say("! " + w)
        for b in bad:
            self.say("× " + b)
        self.say(msg("ck_fail") if bad else msg("ck_ok"))
        return not bad

    # ------------------------------------------------------------------------------------------ steps
    def key(self, st):
        """Changes when the definition of the step or an input it uses changes."""
        spec = {k: v for k, v in st.items() if k not in ("title", "nt")}
        if st["kind"] == "command":
            text = " ".join(st["argv"])
            spec["files"] = {f: h for f, h in self.live.items() if f.startswith("inputs/") and
                             any(t in text for t in (f, os.path.dirname(f) + "/"))}
            spec["before"] = [self.state["steps"].get(s["id"], {}).get("products") for s in self.job["steps"]
                              if s["id"] < st["id"] and s["kind"] == "command" and s["out"] in text]
        return hashlib.sha256(json.dumps(spec, sort_keys=True).encode()).hexdigest()

    def products_ok(self, st):
        rec = self.state["steps"].get(st["id"], {})
        if rec.get("status") != "done" or rec.get("key") != self.key(st) or not rec.get("products"):
            return False
        return all((self.root / f).is_file() and _digest(self.root / f) == h for f, h in rec["products"].items())

    def run(self, check_only=False, only=()):
        from .workbench import lock
        try:
            with lock(self.root):
                return self._run(check_only, only)
        except ValueError as e:
            if "Project busy" in str(e):
                raise ValueError(msg("busy")) from None
            raise

    def _run(self, check_only, only):
        stop = self.root / "STOP"
        stop.unlink(missing_ok=True)
        os.environ["MOBILIS_STOP_FILE"] = str(stop)
        try:
            return self._steps(check_only, only)
        finally:
            os.environ.pop("MOBILIS_STOP_FILE", None)
            stop.unlink(missing_ok=True)

    def _steps(self, check_only, only):
        if not self.check():
            return 2
        steps = [s for s in self.job["steps"] if not only or s["id"] in only or s["title"] in only]
        if check_only:
            tested = False
            for st in steps:
                if st["kind"] in ("bulk", "film") and not tested and not self.products_ok(st):
                    try:
                        self.md(st, check_only=True)
                        tested = True
                    except (RuntimeError, ValueError, OSError) as e:
                        self.say("× " + str(e))
                        return 2
            self.say(msg("end_check"))
            return 0
        failed = set()
        for k, st in enumerate(steps, 1):
            title = {"bulk": "md_title", "film": "md_title"}.get(st["kind"])
            title = msg(title, name=st["title"]) if title else st["title"]
            self.say("\n" + msg("st_head", k=k, n=len(steps), title=title))
            if self.products_ok(st):
                self.say(msg("st_skip"))
                continue
            if st["kind"] == "command" and any(s["id"] in failed and s["kind"] == "command" and s["out"] in " ".join(st["argv"])
                                               for s in self.job["steps"]):
                failed.add(st["id"])
                self.mark(st, "failed", msg("st_blocked"))
                self.say(msg("st_blocked"))
                continue
            key = self.key(st)
            self.mark(st, "running")
            try:
                files, what = {"bulk": self.md, "film": self.md, "gaussian": self.gaussian, "command": self.command}[st["kind"]](st)
            except (MG.Stopped, KeyboardInterrupt):
                self.mark(st, "stopped")
                self.say(msg("end_stop"))
                return 4
            except (StepError, RuntimeError, ValueError, OSError, KeyError) as e:
                failed.add(st["id"])
                self.mark(st, "failed", str(e))
                self.say(msg("st_fail", why=e))
                continue
            self.state["steps"][st["id"]].update(key=key, products={f: _digest(self.root / f) for f in files})
            self.mark(st, "done", what)
            self.say(msg("st_ok", what=what))
        return self.finish()

    def finish(self):
        todo = [s for s in self.job["steps"] if self.state["steps"].get(s["id"], {}).get("status") != "done"]
        name = self.job["name"]
        up, logs = self.root / f"{name}_upload.zip", self.root / f"{name}_logs.zip"
        for p in (up, logs):
            p.unlink(missing_ok=True)
        log = [p for p in ("run_log.txt", "job.json", STATE) if (self.root / p).is_file()]
        if todo:
            log += [p.relative_to(self.root).as_posix() for p in self.root.rglob("*") if p.is_file() and
                    p.name.endswith(("_gmx.log", "_step.log")) and p.stat().st_size < 50e6]
            _zip(logs, self.root, log)
            self.say("\n" + msg("end_fail", steps=", ".join(s["title"] for s in todo), zip=logs.name))
            return 1
        files = [f for s in self.job["steps"] for f in self.state["steps"][s["id"]]["products"]]
        _zip(up, self.root, list(dict.fromkeys(files + log)))
        self.say("\n" + msg("end_ok", zip=up.name, mb=f"{up.stat().st_size / 1e6:.1f}"))
        return 0

    # ------------------------------------------------------------------------------------------ MD
    def md(self, st, check_only=False):
        d = self.root / st["dir"]
        nt = st.get("nt", 0) if self.nt is None else self.nt
        opt = dict(gmx=self.gmx, nt=nt, echo=self.say, test=self.test, max_hours=self.max_hours, check_only=check_only)
        if st["kind"] == "bulk":
            from . import bulk
            rec = bulk.run(str(d), **opt)
            if check_only:
                return None
            files = ["bulk.json", "prod.gro", "prod.log", "prod_density.xvg", "anneal_rho_T.xvg"]
            if rec.get("status") != "finished":
                raise StepError(msg("rs_status", s=rec.get("status")))
            rho = rec["density_g_cm3"]
            if not 0.3 < rho < 3.5:
                raise StepError(msg("rs_density", d=f"{rho:.3f}"))
            what = f"{rho:.4f} ± {rec['density_err_g_cm3']:.4f} g/cm³"
            if st.get("frames"):
                fn = f"{_name(st['title'])}_frames.gro"
                bulk.write_frames(str(d), self.gmx, st["frames"], st["frame_ps"], fn)
                n = check_frames(d / fn, st["frames"], MG.gro_atoms(d / "prod.gro"))
                files.append(fn)
                what += f"; {fn} × {n}"
        else:
            from . import film
            rec = film.run(str(d), **opt)
            if check_only:
                return None
            if rec.get("status") != "finished":
                raise StepError(msg("rs_status", s=rec.get("status")))
            files = ["film.json", "film_deposited.gro", "final_frames.gro", "final.log"]
            n = check_frames(d / "final_frames.gro", None, MG.gro_atoms(d / "film_deposited.gro"))
            what = f"final_frames.gro × {n}"
        return [(Path(st["dir"]) / f).as_posix() for f in files if (d / f).is_file()], what

    # ------------------------------------------------------------------------------------------ commands
    def command(self, st):
        from . import i18n
        (self.root / "results").mkdir(exist_ok=True)
        log = self.root / "results" / f"{st['id']}_{st['title']}_step.log"
        env = dict(os.environ, PYTHONUTF8="1", MPLBACKEND="Agg", MOBILIS_LANG=i18n.CLI_LANG, OMP_NUM_THREADS="1",
                   OPENBLAS_NUM_THREADS="1", MKL_NUM_THREADS="1", MOBILIS_MAX_HOURS=str(self.max_hours or 0))
        env["PYTHONPATH"] = str(Path(__file__).resolve().parents[1]) + os.pathsep + env.get("PYTHONPATH", "")
        self.say("> mobilis " + " ".join(st["argv"]))
        t0 = time.time()
        with open(log, "wb") as fh:
            p = subprocess.Popen([sys.executable, "-u", "-m", "mobility_tool"] + st["argv"], cwd=self.root, env=env,
                                 stdout=fh, stderr=subprocess.STDOUT, stdin=subprocess.DEVNULL, start_new_session=not IS_WIN)
            pos, said = 0, 0.0
            try:
                while p.poll() is None:
                    time.sleep(0.3)
                    pos, said = self._follow(log, pos, said)
                    if MG.stop_requested():
                        raise MG.Stopped(msg("stopped"))
            except BaseException:
                kill_tree(p)
                raise
        self._follow(log, pos, 0.0)
        if p.returncode:
            tail = log.read_text(encoding="utf-8", errors="replace").strip().splitlines()[-6:]
            raise StepError(msg("st_exit", code=p.returncode, tail="\n".join("    " + x for x in tail)))
        files = [f for f in check_outputs(self.root, st, t0)] + [log.relative_to(self.root).as_posix()]
        return files, ", ".join(os.path.basename(f) for f in files[:-1][:6]) + (" …" if len(files) > 7 else "")

    def _follow(self, log, pos, said):
        """Show new lines of a step; progress lines at most every 30 s."""
        with open(log, "rb") as fh:
            fh.seek(pos)
            new = fh.read()
        cut = new.rfind(b"\n") + 1
        for ln in new[:cut].decode("utf-8", "replace").splitlines():
            if re.search(r"\d+/\d+", ln) and ln.startswith("  "):
                if time.time() - said < 30:
                    continue
                said = time.time()
            self._echo("    " + ln.rstrip())
        return pos + cut, said

    # ------------------------------------------------------------------------------------------ Gaussian
    def gaussian(self, st):
        d = self.root / st["dir"]
        jobs = order_gaussian(_gjfs(d))
        states, files = {}, []
        for k, g in enumerate(jobs, 1):
            job = g.relative_to(d).with_suffix("").as_posix()
            r = _state(g)
            if r["state"] not in ("done", "imag"):
                self.say(msg("ga_run", k=k, n=len(jobs), job=job))
                r = self._g16(g, r, k, len(jobs))
                self.say(msg("ga_state", state=msg("sg_" + r["state"]), why=r.get("detail", ""), t=MG.duration(r["hours"])))
            elif self.ginfo and self.ginfo.get("formchk"):
                formchk(self.ginfo, g)
            states[job] = r["state"]
            for e in (".out", ".log", ".fchk"):
                p = g.with_suffix(e)
                if p.is_file():
                    files.append(p.relative_to(self.root).as_posix())
            self.state["steps"][st["id"]]["note"] = f"{sum(v in ('done', 'imag') for v in states.values())}/{len(jobs)}"
            self.save()
        bad = [j for j, s in states.items() if s not in ("done", "imag")]
        if bad:
            raise StepError(msg("ga_fail", n=len(bad), jobs=", ".join(bad)))
        what = f"{len(jobs)}/{len(jobs)}"
        im = [j for j, s in states.items() if s == "imag"]
        return files, what + ("; " + msg("ga_imag", jobs=", ".join(im)) if im else "")

    def _g16(self, g, r, k, n):
        from .jobs import build_env, output_name
        out = Path(r["output"]) if r.get("output") else output_name(g)
        if out.is_file() and time.time() - out.stat().st_mtime < 120:
            size = out.stat().st_size
            time.sleep(3)
            if out.stat().st_size != size:
                raise StepError(msg("ck_running", job=g.stem, ext=out.suffix[1:]))
        t0 = time.time()
        tmp = g.parent / ".run" / g.name
        tmp.parent.mkdir(exist_ok=True)
        try:
            for note in effective_input(g, tmp, r):
                self.say(note)
            for e in (".out", ".log"):                         # keep the interrupted output under another name
                old = g.with_suffix(e)
                if old.is_file():
                    i = 1
                    while g.with_name(f"{g.stem}.previous_{i}.txt").exists():
                        i += 1
                    old.rename(g.with_name(f"{g.stem}.previous_{i}.txt"))
            scratch = self.root / "scratch"
            scratch.mkdir(exist_ok=True)
            env, out = build_env(self.ginfo, scratch), output_name(g)
            if IS_WIN:
                p = subprocess.Popen([self.ginfo["exe"], str(Path(".run") / g.name), out.name], cwd=g.parent, env=env)
            else:
                with open(tmp, "rb") as fi, open(out, "wb") as fo:
                    p = subprocess.Popen([self.ginfo["exe"]], cwd=g.parent, env=env, stdin=fi, stdout=fo,
                                         stderr=subprocess.STDOUT, start_new_session=True)
            grown, size, told = time.time(), -1, False
            try:
                while p.poll() is None:
                    time.sleep(0.3 if time.time() - t0 < 10 else 2)
                    if MG.stop_requested():
                        raise MG.Stopped(msg("stopped"))
                    s = out.stat().st_size if out.exists() else 0
                    if s != size:
                        grown, size, told = time.time(), s, False
                    elif not told and time.time() - grown > 6 * 3600:
                        told = True
                        self.say(msg("ga_quiet", job=g.stem, t=MG.duration(6)))
            except BaseException:
                kill_tree(p)
                raise
        finally:
            tmp.unlink(missing_ok=True)
            try:
                tmp.parent.rmdir()
            except OSError:
                pass
        r = _state(g)
        r["hours"] = (time.time() - t0) / 3600
        if r["state"] in ("done", "imag"):
            formchk(self.ginfo, g)
        return r


def _zip(path, root, files):
    tmp = path.with_suffix(".tmp")
    with zipfile.ZipFile(tmp, "w", zipfile.ZIP_DEFLATED) as z:
        for f in files:
            z.write(root / f, f)
    os.replace(tmp, path)


def kill_tree(p):
    """End a process we started together with its workers."""
    if p.poll() is not None:
        return
    if IS_WIN:
        subprocess.run(["taskkill", "/T", "/F", "/PID", str(p.pid)], stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
    else:
        try:
            os.killpg(p.pid, signal.SIGTERM)
        except OSError:
            p.terminate()
    try:
        p.wait(20)
    except subprocess.TimeoutExpired:
        p.kill()
        p.wait()


def gmx_version(gmx):
    """Year of the GROMACS version, 0 when it cannot be read, None when gmx does not start."""
    from .film import _cmd
    try:
        r = subprocess.run(_cmd(gmx) + ["--version"], capture_output=True, timeout=120, stdin=subprocess.DEVNULL)
    except (OSError, subprocess.TimeoutExpired):
        return None
    m = re.search(rb"GROMACS version:\s*\D*(\d{4})", r.stdout + r.stderr)
    return int(m.group(1)) if m else 0


def check_frames(path, want, atoms):
    if not Path(path).is_file():
        raise StepError(msg("rs_missing", file=Path(path).name))
    n = 0
    with open(path, encoding="utf-8", errors="ignore") as fh:
        while fh.readline():
            na = fh.readline().strip()
            if not na:
                break
            if int(na) != atoms:
                raise StepError(msg("rs_atoms", file=Path(path).name, n=na, want=atoms))
            for _ in range(atoms):
                fh.readline()
            if len(fh.readline().split()) < 3:                  # the box line is missing: cut off
                break
            n += 1
    if not n or (want and n != want):
        raise StepError(msg("rs_frames", file=Path(path).name, n=n, want=want or "≥ 1"))
    return n


def check_outputs(root, st, t0):
    """Files written by a command; raises StepError when they are missing, cut off or empty."""
    base = root / st["out"]
    if base.is_dir():
        found = [p for p in base.rglob("*") if p.is_file()]
    else:
        found = [p for p in base.parent.glob(base.name + "*") if p.is_file()]
    found = sorted(p for p in found if p.stat().st_mtime >= t0 - 2 and not p.name.endswith("_step.log"))
    if not found:
        raise StepError(msg("rs_missing", file=st["out"]))
    for p in found:
        if not p.stat().st_size:
            raise StepError(msg("rs_empty", file=p.name))
        if p.suffix == ".json":
            try:
                if not json.loads(p.read_text(encoding="utf-8")):
                    raise StepError(msg("rs_empty", file=p.name))
            except ValueError:
                raise StepError(msg("rs_json", file=p.name)) from None
    cmd = st["argv"][0]
    if cmd == "site-disorder":
        p = root / (st["out"] + "_sites.csv")
        if not p.is_file():
            raise StepError(msg("rs_missing", file=p.name))
        with open(p, encoding="utf-8-sig") as fh:
            rows = list(csv.DictReader(fh))
        want = st.get("sites")
        if want:
            nf = len({r["frame"] for r in rows})
            if nf != want["frames"]:
                raise StepError(msg("rs_frames", file=p.name, n=nf, want=want["frames"]))
            if len(rows) != want["rows"]:
                raise StepError(msg("rs_rows", file=p.name, n=len(rows), want=want["rows"]))
        cols = [c for c in (rows[0] if rows else {}) if re.fullmatch(r"E_\w+_eV", c)]
        nbad = sum(not _finite(r[c]) for r in rows for c in cols)
        if not rows or not cols or nbad:
            raise StepError(msg("rs_nan", file=p.name, n=nbad))
    if cmd == "film-lambda":
        p = next((q for q in found if q.suffix == ".json"), None)
        outer = (json.loads(p.read_text(encoding="utf-8")).get("outer") or {}) if p else {}
        vals = [v.get("median_eV") for v in outer.values() if isinstance(v, dict) and v.get("n_pairs")]
        if "--sites" in st["argv"] and not any(_finite(v) and 0 < float(v) < 2 for v in vals):
            raise StepError(msg("rs_outer", file=p.name if p else st["out"]))
    return [p.relative_to(root).as_posix() for p in found]


def _finite(v):
    try:
        return math.isfinite(float(v))
    except (TypeError, ValueError):
        return False


# ---------------------------------------------------------------------------------------------------- Gaussian inputs
def _gjfs(d):
    return sorted(p for p in Path(d).rglob("*") if p.suffix.lower() in (".gjf", ".com") and p.is_file() and
                  not any(x.startswith(".") or x == "scratch" for x in p.relative_to(d).parts))


def _state(g):
    from .jobstatus import gaussian_state
    return gaussian_state(str(g))


def _links(g):
    """(text, links, route, chk written, chk read, single section?)"""
    from .chkfree import _split
    t = Path(g).read_bytes().decode("utf-8", "ignore").replace("\r", "")
    links, route, _, _, _ = _split(t)

    def get(k):
        return next((os.path.basename(x.split("=", 1)[1].strip().replace("\\", "/")) for x in links if x.lower().startswith(k + "=")), None)
    own, old = get("%chk"), get("%oldchk")
    reads = bool(re.search(r"\bgeom\s*=\s*\(?[^\s)]*check|\bguess\s*=\s*\(?[^\s)]*read|readfc", route, re.I))
    return {"text": t, "links": links, "route": route, "chk": own, "old": old or (own if reads else None),
            "single": not re.search(r"(?im)^\s*--link1--", t)}


def order_gaussian(jobs):
    """Jobs after the ones whose .chk they read; otherwise by name."""
    info = {g: _links(g) for g in jobs}
    maker = {}
    for g in jobs:
        for c in re.findall(r"(?im)^\s*%chk\s*=\s*(\S+)", info[g]["text"]):
            maker.setdefault((g.parent, os.path.basename(c.replace("\\", "/")).lower().removesuffix(".chk")), g)
    out, open_ = [], set()

    def visit(g):
        if g in out or g in open_:
            return
        open_.add(g)
        old = info[g]["old"]
        m = maker.get((g.parent, old.lower().removesuffix(".chk"))) if old else None
        if m is not None and m != g:
            visit(m)
        out.append(g)
    for g in jobs:
        visit(g)
    return out


def _chk_path(g, name):
    return g.parent / (name if name.lower().endswith(".chk") else name + ".chk")


def _source(g, name, jobs=None):
    """An output or fchk that holds the structure of a missing chk: same stem, or the job that wrote it."""
    stem = name[:-4] if name.lower().endswith(".chk") else name
    stems = [stem] + [q.stem for q in (jobs or _gjfs(g.parent)) if q != g and q.parent == g.parent and
                      (_links(q)["chk"] or "").lower().removesuffix(".chk") == stem.lower()]
    for s in stems:
        for e in (".log", ".out", ".fchk", ".fch"):
            p = g.parent / (s + e)
            if s == g.stem or not p.is_file():
                continue
            if e in (".fchk", ".fch") or "Normal termination" in p.read_text(encoding="utf-8", errors="ignore"):
                return p
    return None


def check_gaussian(d, ram):
    bad, warn = [], []
    jobs = _gjfs(d)
    writes = {(g.parent, (_links(g)["chk"] or "").lower().removesuffix(".chk")): g for g in jobs}
    for g in jobs:
        L = _links(g)
        if _state(g)["state"] in ("done", "imag"):
            continue
        if L["old"] and not _chk_path(g, L["old"]).is_file():
            m = writes.get((g.parent, L["old"].lower().removesuffix(".chk")))
            waits = m is not None and m != g and _state(m)["state"] not in ("done", "imag")
            if not waits and (not L["single"] or _source(g, L["old"], jobs) is None):
                bad.append(msg("ck_source", job=g.stem, chk=L["old"]))
        mem = next((x.split("=", 1)[1].strip() for x in L["links"] if x.lower().startswith("%mem=")), "")
        m = re.fullmatch(r"([\d.]+)\s*(GB|GW|MB|MW)", mem, re.I)
        if m and ram and float(m.group(1)) * {"GB": 1, "GW": 8, "MB": 1 / 1024, "MW": 8 / 1024}[m.group(2).upper()] > ram:
            warn.append(msg("ck_mem", job=g.stem, mem=mem, ram=ram))
    return bad, warn


def effective_input(g, tmp, state, cpus=None):
    """Write the input that is really run to tmp (the user's file is not touched). Returns notes."""
    from . import chkfree
    L, notes = _links(g), []
    text = L["text"]
    if L["single"]:
        if L["old"] and not _chk_path(g, L["old"]).is_file():
            src = _source(g, L["old"])
            if src is None:
                raise StepError(msg("ck_source", job=g.stem, chk=L["old"]))
            if re.search(r"\bgeom\s*=\s*\(?[^\s)]*check", L["route"], re.I):
                chkfree.inline_geometry(str(g), str(tmp), source=str(src))
                text = tmp.read_text(encoding="utf-8")
            else:                                              # own coordinates, only the orbitals came from the chk
                route, _ = chkfree._clean_route(L["route"])
                text = _replace_route([x for x in text.split("\n") if not x.lower().strip().startswith("%oldchk")], route)
            notes.append(msg("ga_nochk", chk=L["old"], src=src.name))
            if re.search(r"\bguess\s*=\s*\(?[^\s)]*read", L["route"], re.I):
                notes.append(msg("ga_guess"))
        elif state["state"] in ("stopped", "running") and state.get("output") and _can_continue(L["route"]):
            new = _continue_opt(g, L, state["output"])
            if new:
                text = new
                notes.append(msg("ga_cont"))
    top = min(cpus or MG.logical_cpus(), 64 if IS_WIN else 10 ** 6)

    def cap(m):
        if int(m.group(2)) <= top:
            return m.group(0)
        notes.append(msg("ga_nproc", a=m.group(2), b=top))
        return m.group(1) + str(top)
    text = re.sub(r"(?im)^(\s*%nproc(?:shared)?\s*=\s*)(\d+)", cap, text)
    if not text.endswith("\n\n"):
        text = text.rstrip("\n") + "\n\n"
    tmp.write_bytes(text.replace("\n", "\r\n" if IS_WIN else "\n").encode("utf-8"))
    return notes


def _replace_route(lines, route):
    i = next(k for k, x in enumerate(lines) if x.strip().startswith("#"))
    j = i
    while j < len(lines) and lines[j].strip():
        j += 1
    return "\n".join(lines[:i] + [route] + lines[j:])


def _can_continue(route):
    """A plain optimization in Cartesian input without extra sections that belong to the old structure."""
    return bool(re.search(r"(?<![a-z])opt(?![a-z])", route, re.I)) and not re.search(
        r"modredundant|readopt|addredundant|connectivity|oniom|qst|z-?matrix|restart|field|charge\b", route, re.I)


def _continue_opt(g, L, output):
    """The input with the last structure of its own interrupted optimization (None: nothing to gain)."""
    from .chkfree import _split
    from .gaussian_io import read_geometry
    t = Path(output).read_text(encoding="utf-8", errors="ignore")
    if len(re.findall(r"Step number\s+\d+", t)) < 2 or re.search(r"geom\s*=", L["route"], re.I):
        return None
    try:
        atoms = read_geometry(str(output))
        start = read_geometry(str(g))
    except (ValueError, IndexError, KeyError):
        return None
    if [a[0] for a in atoms] != [a[0] for a in start]:
        return None
    links, route, title, cm, rest = _split(L["text"])
    route = re.sub(r"\s+guess\s*=\s*(\(\s*read\s*\)|read)", "", route, flags=re.I)
    return "\n".join([x for x in links if not x.lower().startswith("%oldchk")] + [route, "", title or g.stem, "", cm]
                     + [f" {s:<2s} {x:14.8f} {y:14.8f} {z:14.8f}" for s, x, y, z in atoms] + [""] + (rest + [""] if rest else []))


def formchk(info, g):
    """chk → fchk when there is none yet or the chk is newer."""
    if not info or not info.get("formchk"):
        return
    from .jobs import build_env
    name = _links(g)["chk"]
    chk = _chk_path(g, name) if name else None
    if chk is None or not chk.is_file():
        return
    out = chk.with_suffix(".fchk")
    if out.is_file() and out.stat().st_mtime >= chk.stat().st_mtime:
        return
    subprocess.run([info["formchk"], chk.name, out.name], cwd=g.parent, env=build_env(info, g.parent),
                   stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
