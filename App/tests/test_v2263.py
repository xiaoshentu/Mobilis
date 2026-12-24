"""v2.26.3: job packages, MD speed test, slow-down guard, continuation from checkpoints.

Run a single part with its name as argument. The parts called real need GROMACS and are skipped without it."""
import json
import os
import shutil
import subprocess
import sys
import tempfile
import time
import zipfile
from pathlib import Path
from unittest.mock import patch

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
sys.path[:0] = [str(ROOT), str(HERE)]
os.environ.update(MOBILIS_LANG="en", MPLBACKEND="Agg", PYTHONUTF8="1")
from mobility_tool import mdguard as MG, film as FM, jobpack as JP, __version__  # noqa: E402

FAKE = [sys.executable, str(HERE / "fake_md.py")]
QUICK = dict(MOBILIS_SPEED_SECONDS="0.4", MOBILIS_SLOW_WINDOW="1.0")


def raises(kind, fun, *a, **k):
    try:
        fun(*a, **k)
    except kind as e:
        return str(e)
    raise AssertionError(f"no {kind.__name__}")


def choice():
    assert MG.candidates(0, 96, "win32") == [16, 32, 64] and MG.candidates(96, 96, "win32") == [64]
    assert MG.candidates(0, 96, "linux") == [24, 48, 96] and MG.candidates(0, 1, "linux") == [1]
    assert MG.choose([(16, 100), (32, 180), (64, 200)], 64) == (32, 180)       # +11 % is not worth a full machine
    assert MG.choose([(16, 100), (32, 180), (64, 260)], 64) == (64, 260)
    assert MG.choose([(16, 100), (32, 105), (64, 0.2)], 64) == (16, 100)       # collapsed at 64
    assert MG.choose([(16, None)], 64) is None
    assert MG.nt_arg("auto") == 0 and MG.nt_arg("32") == 32
    print("PASS thread candidates and choice")


def folder(home, nsteps, stage="x"):
    d = Path(tempfile.mkdtemp(dir=home))
    (d / f"{stage}.mdp").write_text(f"integrator = md\ndt = 0.002\nnsteps = {nsteps}\n")
    (d / f"{stage}.tpr").write_text(str(nsteps))
    return d


def guard(home):
    said = []
    with patch.object(MG, "logical_cpus", lambda: 16):
        # collapse at the full count is seen by the test, which takes the good one
        with patch.dict(os.environ, QUICK, FAKE_SPEED=json.dumps({"4": 1000, "8": 1900, "16": 3})):
            d = folder(home, 10 ** 6)
            r = MG.speed_test(FAKE, "x", "x.mdp", 13000, 0, str(d), said.append)
            assert r["nt"] == 8 and abs(r["speed"] / 1900 - 1) < 0.25, r
            assert not (d / "speed_test").exists()
        # every count is hopeless
        with patch.dict(os.environ, QUICK, MOBILIS_SPEED_FLOOR="5000", FAKE_SPEED=json.dumps({"4": 0.1, "8": 0.1, "16": 0.1})):
            t = raises(MG.SlowRun, MG.speed_test, FAKE, "x", "x.mdp", 13000, 0, str(folder(home, 10 ** 6)), said.append)
            assert "Too slow" in t
    # good in the test, collapses later: continued from the checkpoint with half the threads
    with patch.dict(os.environ, QUICK, FAKE_SPEED=json.dumps({"16": 2000, "run:16": 150, "run:8": 3000})):
        d = folder(home, 5000)
        FM.mdrun(FAKE, "x", 16, [], "l.log", str(d), said.append, 2000, 5000)
        assert FM.mdrun.threads == 8 and (d / "x.gro").exists()
        L = (d / "x.log").read_text().split("\n")
        assert L[0] == "start 0 nt 16" and L[1].endswith("nt 8") and int(L[1].split()[1]) >= 100, L
    with patch.dict(os.environ, QUICK, FAKE_SPEED=json.dumps({"16": 2, "8": 2, "4": 2})):
        d = folder(home, 5000)
        t = raises(MG.SlowRun, FM.mdrun, FAKE, "x", 16, [], "l.log", str(d), said.append, 2000, 5000)
        assert "again" in t and (d / "x.log").read_text().count("start") == 3 and not (d / "x.gro").exists()
    # a healthy run is not disturbed
    with patch.dict(os.environ, QUICK, FAKE_SPEED=json.dumps({"8": 900})):
        d = folder(home, 3000)
        FM.mdrun(FAKE, "x", 8, [], "l.log", str(d), said.append, 2000, 3000)
        assert (d / "x.log").read_text().count("start") == 1
    assert "limit" in raises(MG.SlowRun, MG.check_eta, 200, 168, said.append)
    MG.check_eta(200, 0, said.append)
    print("PASS speed test, slow run continued with fewer threads, stop with a message")


def ranks(home):
    """Compression with 32 ranks: the grid shifts too much, the run goes on with fewer ranks and so do later stages."""
    from mobility_tool import bulk as BK
    calls, real_run = [], MG.run_watched

    def spy(cmd, args, *a):
        calls.append((args[2], int(args[args.index("-ntmpi") + 1]) if "-ntmpi" in args else None, "-cpi" in args))
        return real_run(cmd, args, *a)
    d = home / "b"
    d.mkdir()
    for s in BK.STAGES:
        (d / f"{s}.mdp").write_text(f"integrator = {'steep' if s == 'em' else 'md'}\ndt = 0.002\nnsteps = 400\n")
    (d / "topol.top").write_text("x")
    (d / "bulk_init.gro").write_text("x\n13000\n")
    (d / "bulk.json").write_text(json.dumps({"T": 300, "T_melt": 700, "cool_ps": 1, "done": []}))
    env = dict(QUICK, FAKE_SPEED=json.dumps({"32": 9000}), FAKE_SHIFT=json.dumps({"npt_comp": 8, "npt_melt": 4}))
    said = []
    with patch.dict(os.environ, env), patch.object(MG, "run_watched", spy), \
            patch.object(BK, "analyse", lambda *a: {"density_g_cm3": 1.0, "density_err_g_cm3": 0.0}):
        BK.run(str(d), FAKE, nt=32, echo=said.append)
        assert calls == [("em", None, False), ("nvt_hot", None, False), ("npt_comp", None, False), ("npt_comp", 16, True),
                         ("npt_comp", 8, True), ("npt_melt", 8, False), ("npt_melt", 4, True), ("anneal", 4, False),
                         ("prod", 4, False)], calls
        # a rank count given by the user is not changed, and the message carries the reason
        t = raises(RuntimeError, FM.mdrun, FAKE, "npt_comp", 32, ["-ntmpi", "32"], "l.log", str(d), said.append)
        assert "shifted too much in the Y-direction" in t, t
        # gmx reports the error but does not exit: it is ended, only then the next run starts
        t0, pids, popen = time.time(), [], subprocess.Popen

        def start(*a, **k):
            pids.append(popen(*a, **k))
            return pids[-1]
        with patch.dict(os.environ, FAKE_HANG="60", MOBILIS_FATAL_SECONDS="0.5"), patch.object(MG.subprocess, "Popen", start):
            assert FM.mdrun(FAKE, "npt_comp", 16, [], "l.log", str(d), said.append) == 8
        assert time.time() - t0 < 30 and all(p.poll() is not None for p in pids) and len(pids) == 2
        # files held by a gmx.exe of an earlier run
        with patch.object(MG, "_locked", lambda p: p.endswith(".edr")):
            t = raises(RuntimeError, MG.check_free, str(d), "npt_comp", 0)
        assert "npt_comp.edr" in t and "gmx.exe" in t
    import ctypes
    if ctypes.sizeof(ctypes.c_void_p) == 8:
        assert ctypes.sizeof(MG._limits()) == 144                 # size of the structure in 64-bit Windows
    assert FM._dd_failed("is smaller than the smallest\nallowed cell size (0.8)") and not FM._dd_failed("LINCS WARNING")
    print("PASS domain decomposition failing during compression: fewer ranks, kept for the later stages")


def resume(home):
    d = folder(home, 100)
    (d / "topol.top").write_text('#include "a.itp"\n')
    (d / "a.itp").write_text("1")
    (d / "p.gro").write_text("g")
    src = ["x.mdp", "topol.top", "p.gro"]
    assert not MG.can_resume(str(d), "x", src)
    for e in (".cpt", ".log"):
        (d / ("x" + e)).write_text("1")
    os.utime(d / "x.tpr", (time.time() + 5,) * 2)
    os.utime(d / "x.cpt", (time.time() + 9,) * 2)
    sig = MG.signature(str(d), src)
    assert MG.can_resume(str(d), "x", src, sig) and MG.can_resume(str(d), "x", src)
    (d / "a.itp").write_text("2")                                  # an included file counts
    assert not MG.can_resume(str(d), "x", src, sig)
    os.utime(d / "x.mdp", (time.time() + 60,) * 2)                 # started by an older version: times decide
    assert not MG.can_resume(str(d), "x", src)
    print("PASS continuation only with unchanged inputs")


WATER = " O 0.000000 0.000000 0.117000\n H 0.000000 0.757000 -0.467000\n H 0.000000 -0.757000 -0.467000\n"


def gjf(d, stem, route, cm="0 1", old=None, xyz=WATER, nproc=2):
    head = (f"%oldchk={old}.chk\n" if old else "") + f"%chk={stem}.chk\n%nprocshared={nproc}\n%mem=1GB\n"
    (d / f"{stem}.gjf").write_text(head + f"#p b3lyp/6-31g(d) {route}\n\n{stem}\n\n{cm}\n{xyz}\n", newline="\r\n")


def gaussian(home):
    bindir = home / "g16dir"
    bindir.mkdir()
    shutil.copy2(HERE / "fake_g16.py", bindir / "g16")
    src = home / "W"
    src.mkdir()
    gjf(src, "W_01", "sp", nproc=9999)
    gjf(src, "W_00_ion", "sp geom=check guess=read", "1 2", "W_01", "")       # name sorts before the job it reads
    gjf(src, "W_02", "opt")
    out = home / "gp"
    JP.pack(out, gaussian=[src], echo=lambda s: None)
    d = out / "gaussian" / "W"
    said = []

    def go(**env):
        with patch.dict(os.environ, env):
            return JP.Runner(out, gaussian_dir=str(bindir), echo=said.append).run()
    # an unfinished optimization is continued from its last structure, the old output is kept
    moved = WATER.replace("0.117000", "0.125000")
    block = ("                         Standard orientation:\n -----\n Center     Atomic\n Number     Number\n -----\n"
             + "".join(f"{i:7d}{z:11d}{0:12d}    {x}\n" for i, (z, x) in enumerate(
                 [(8, "    0.000000    0.000000    0.125000"), (1, "    0.000000    0.757000   -0.467000"),
                  (1, "    0.000000   -0.757000   -0.467000")], 1)) + " -----\n")
    (d / "W_02.log").write_text(" Entering Gaussian System\n Step number   1\n" + block + " Step number   2\n" + block)
    os.utime(d / "W_02.log", (time.time() - 7200,) * 2)
    assert go(FAKE_G16_FAIL="W_00_ion") == 1
    assert (d / "order.txt").read_text().split() == ["W_01", "W_00_ion", "W_02"]
    assert not (out / "gp_upload.zip").exists() and (out / "gp_logs.zip").exists()
    seen = (d / "seen_W_02.txt").read_text()
    assert "0.12500000" in seen and "0.117" not in seen and (d / "W_02.previous_1.txt").exists(), seen
    n = int(__import__("re").search(r"nprocshared=(\d+)", (d / "seen_W_01.txt").read_text()).group(1))
    assert n == MG.logical_cpus() and "9999" in (d / "W_01.gjf").read_text()
    # the chk is deleted: the failed job now takes the structure from the output, the finished ones are not repeated
    (d / "W_01.chk").unlink()
    (d / "order.txt").unlink()
    assert go() == 0, said[-5:]
    assert (d / "order.txt").read_text().split() == ["W_00_ion"]
    seen = (d / "seen_W_00_ion.txt").read_text()
    assert "oldchk" not in seen and "guess" not in seen and "geom=" not in seen and "1 2" in seen and "0.11700000" in seen, seen
    assert not (d / ".run").exists() and moved
    names = zipfile.ZipFile(out / "gp_upload.zip").namelist()
    assert "gaussian/W/W_00_ion.log" in names and not (out / "gp_logs.zip").exists()
    # nothing gives the structure: refused before anything starts
    for f in ("W_01.log", "W_01.gjf"):
        (d / f).unlink()
    (d / "W_00_ion.log").unlink()
    assert go() == 2 and any("W_01.chk is missing" in s for s in said[-6:]), said[-6:]
    print("PASS Gaussian order, limits, missing chk, interrupted optimization, incomplete results not packed")


def commands(home):
    import numpy as np
    from test_v74 import film, write_xyz
    from mobility_tool.bench import acene
    sym, Y = acene(2)
    h = list(sym), np.asarray(Y, float)
    write_xyz(str(home / "host.xyz"), *h)
    frames = []
    for seed in range(2):
        f = home / f"{seed}.gro"
        film(str(f), h, h, n=(3, 3, 4), a=8.0, seed=seed, guests=())
        frames.append(f.read_bytes())
    (home / "all.gro").write_bytes(b"".join(frames))
    cmd = (f"site-disorder --gro {home / 'all.gro'} --species HST={home / 'host.xyz'} --states cation --z-period box "
           "--mode static --radius 10 --jobs 2 --out E/hst")
    dis = "film-time E/hst_sites.csv --out E/ft"
    out = home / "cp"
    JP.pack(out, commands=[cmd], base=home, echo=lambda s: None, make_zip=True)
    job = json.loads((out / "job.json").read_text())
    st = job["steps"][0]
    assert str(home) not in " ".join(st["argv"]) and st["sites"] == {"frames": 2, "rows": 72, "states": ["cation"]}, st
    assert (home / "cp.zip").exists() and (out / "1_check.bat").read_bytes().isascii()
    # from the start file, in another folder, with a Mobilis that has to be found
    away = home / "away"
    shutil.unpack_archive(home / "cp.zip", away)
    env = dict(os.environ, HOME=str(home), MOBILIS_DIR=str(ROOT))
    env.pop("PYTHONPATH", None)
    r = subprocess.run([sys.executable, str(away / "cp" / "run_job.py"), "--check"], env=env, capture_output=True, text=True)
    assert r.returncode == 0 and "Ready" in r.stdout, r.stdout + r.stderr
    r = subprocess.run([sys.executable, str(away / "cp" / "run_job.py")], env=env, capture_output=True, text=True)
    assert r.returncode == 0 and "All finished" in r.stdout, r.stdout + r.stderr
    names = zipfile.ZipFile(away / "cp" / "cp_upload.zip").namelist()
    assert "results/hst_sites.csv" in names and "results/hst.json" in names, names
    said = []
    assert JP.Runner(away / "cp", echo=said.append).run() == 0 and any("skipped" in s for s in said)
    # a result that was cut off is found and computed again
    p = away / "cp" / "results" / "hst_sites.csv"
    full = p.read_bytes()
    p.write_bytes(full[:len(full) // 2])
    assert raises(JP.StepError, JP.check_outputs, away / "cp", st, 0)
    said.clear()
    assert JP.Runner(away / "cp", echo=said.append).run() == 0 and p.read_bytes() == full and not any("skipped" in s for s in said)
    # a newer version is required: stops, no result package
    j = json.loads((away / "cp" / "job.json").read_text())
    j["min_version"] = "99.0.0"
    (away / "cp" / "job.json").write_text(json.dumps(j))
    (away / "cp" / "cp_upload.zip").unlink()
    r = subprocess.run([sys.executable, str(away / "cp" / "run_job.py")], env=env, capture_output=True, text=True)
    assert r.returncode == 3 and "99.0.0" in r.stdout and not (away / "cp" / "cp_upload.zip").exists(), r.stdout
    # refused when written: unknown option, missing file, no --out
    for bad in ("site-disorder --nonsense 1 --out x", cmd.replace("all.gro", "none.gro"), "cif-audit x.cif"):
        raises(ValueError, JP.pack, home / "no", commands=[bad], base=home, echo=lambda s: None)
        assert not (home / "no").exists()
    # an estimate above the limit stops before the pool starts
    out2 = home / "cp2"
    JP.pack(out2, commands=[cmd.replace("--mode static --radius 10", "--mode full --radius 10")], base=home,
            max_hours=1e-7, echo=lambda s: None)
    said.clear()
    assert JP.Runner(out2, echo=said.append).run() == 1 and any("--max-hours" in s for s in said), said
    assert dis
    print("PASS command package: inputs, start file, result checks, version, time limit")


def real(home):
    gmx = shutil.which("gmx")
    if not gmx:
        print("SKIP real run: no GROMACS")
        return
    from mobility_tool import bulk
    import threading
    case = ROOT / "mobility_tool" / "cases"
    itp = Path(os.environ["MOBILIS_TEST_ITP"]) if os.environ.get("MOBILIS_TEST_ITP") else next(case.rglob("*.itp"), None)
    if itp is None:
        print("SKIP real run: no topology")
        return
    geo = next(p for p in (itp.with_suffix(".gro"), itp.with_suffix(".xyz")) if p.exists())
    d = home / "cell"
    bulk.setup(str(d), [(str(itp), str(geo))], [36], T_melt=600, melt_ps=6, cool_ps=40, prod_ps=30, seed=3)
    out = home / "mp"
    JP.pack(out, md=[d], frames=4, frame_ps=10, echo=lambda s: None)
    said = []

    def say(s):
        said.append(str(s))
        print("   ", s)
    q = out / "md" / "cell"
    with patch.dict(os.environ, MOBILIS_SPEED_SECONDS="1.5"):
        assert JP.Runner(out, echo=say).run(check_only=True) == 0 and (q / "em.gro").exists()
        assert not (q / "nvt_hot.gro").exists()

        def stopper():                                        # stop in the middle of the cooling
            while not (q / "anneal.log").exists():
                time.sleep(0.05)
            time.sleep(2.5)
            (out / "STOP").write_text("")
        t = threading.Thread(target=stopper, daemon=True)
        t.start()
        assert JP.Runner(out, echo=say).run() == 4
        t.join()
        assert not (q / "anneal.gro").exists() and (q / "anneal.cpt").exists() and not (out / "mp_upload.zip").exists()
        assert JP.Runner(out, echo=say).run() == 0
    log = (q / "anneal.log").read_text(errors="ignore")
    assert "Restarting from checkpoint" in log and any("anneal: continuing" in s for s in said)
    x, _ = bulk.read_xvg(str(q / "anneal_rho_T.xvg"))
    assert x[0, 0] == 0 and x[-1, 0] == 40, x[[0, -1]]          # the energy file covers the whole cooling
    names = zipfile.ZipFile(out / "mp_upload.zip").namelist()
    assert "md/cell/cell_frames.gro" in names and "md/cell/bulk.json" in names
    assert JP.Runner(out, echo=say).run() == 0 and any("skipped" in s for s in said[-6:])
    print("PASS real GROMACS: test, stop, continue from the checkpoint, frames, package")


PARTS = dict(choice=choice, guard=guard, ranks=ranks, resume=resume, gaussian=gaussian, commands=commands, real=real)

if __name__ == "__main__":
    for name in sys.argv[1:] or PARTS:
        with tempfile.TemporaryDirectory() as tmp:
            f = PARTS[name]
            f(Path(tmp)) if f is not choice else f()
    print("test_v2263 ok", __version__)
