# -*- coding: utf-8 -*-
"""Start file of a job package (copied into it as run_job.py). Standard library only.

Finds a Mobilis of at least the version the package needs together with a Python that can load it, then hands over to
"mobilis job-run". Search order: MOBILIS_DIR and MOBILIS_RUNTIME, the installed package, the folder the package was
written with, the folders above and beside this one, Desktop / Documents / Downloads and the drive roots.
"""
import glob
import json
import os
import re
import string
import subprocess
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
SAY = {
    "none": ("没有找到 Mobilis {need} 或更新版本。请安装新版（Tools\\Install.bat），或把环境变量 MOBILIS_DIR 设为新版 Mobilis 的文件夹。",
             "No Mobilis {need} or newer was found. Install it (Tools\\Install.bat) or set MOBILIS_DIR to its folder."),
    "python": ("找到 Mobilis {v}（{d}），但没有能加载它的 Python。最后的错误：\n{err}\n请用运行 Mobilis 的 Python 执行 Tools\\Install.bat，或把环境变量 MOBILIS_RUNTIME 设为它的 python.exe。",
               "Mobilis {v} was found ({d}) but no Python can load it. Last error:\n{err}\nRun Tools\\Install.bat with the Python that runs Mobilis, or set MOBILIS_RUNTIME to its python.exe."),
    "use": ("使用 Mobilis {v}：{d}\nPython：{p}", "Mobilis {v}: {d}\nPython: {p}"),
}


def say(key, **kw):
    lang = os.environ.get("MOBILIS_LANG", "")
    text = SAY[key]
    print((text[0] if lang.startswith("zh") else text[1] if lang else text[0] + "\n" + text[1]).format(**kw), flush=True)


def vtuple(s):
    m = re.match(r"(\d+)\.(\d+)\.(\d+)", s or "")
    return tuple(int(x) for x in m.groups()) if m else (0, 0, 0)


def version_in(folder):
    try:
        with open(os.path.join(folder, "mobility_tool", "__init__.py"), encoding="utf-8", errors="ignore") as fh:
            m = re.search(r'__version__\s*=\s*["\']([^"\']+)', fh.read())
        return m.group(1) if m else None
    except OSError:
        return None


def _children(folder):
    try:
        return [e.path for e in os.scandir(folder) if e.is_dir() and not e.name.startswith((".", "$"))]
    except OSError:
        return []


def folders(hint):
    """Folders that may hold mobility_tool, best guesses first."""
    out = [os.environ.get("MOBILIS_DIR", ""), hint]
    roots, d = [], HERE
    for _ in range(4):
        d = os.path.dirname(d)
        roots.append(d)
    home = os.path.expanduser("~")
    for base in (home, os.path.join(home, "OneDrive")):
        roots += [base] + [os.path.join(base, x) for x in ("Desktop", "Documents", "Downloads")]
    if os.name == "nt":
        roots += [f"{c}:\\" for c in string.ascii_uppercase if os.path.exists(f"{c}:\\")]
    for r in dict.fromkeys(roots):
        out.append(r)
        for a in _children(r):
            out.append(a)
            if "mobilis" in os.path.basename(a).lower():
                for b in _children(a):
                    out += [b] + (_children(b) if "mobilis" in os.path.basename(b).lower() else [])
    full = []
    for x in out:
        if x:
            full += [x, os.path.join(x, "App"), os.path.join(x, "Mobilis", "App")]
    return list(dict.fromkeys(full))


def pythons():
    out = [os.environ.get("MOBILIS_RUNTIME", ""), os.environ.get("MOBILIS_PYTHON", ""), sys.executable]
    if os.name == "nt":
        base = os.path.join(os.environ.get("LOCALAPPDATA", ""), "Programs", "Python")
        out += sorted(glob.glob(os.path.join(base, "Python3*", "python.exe")), reverse=True)
        out += sorted(glob.glob(r"C:\Python3*\python.exe") + glob.glob(r"C:\Program Files\Python3*\python.exe"), reverse=True)
    return [p for p in dict.fromkeys(out) if p and os.path.isfile(p)]


def loads(python, folder):
    """(version, folder, error) of the Mobilis this Python loads; the numerical packages must work too."""
    env = dict(os.environ, PYTHONIOENCODING="utf-8")
    if folder:
        env["PYTHONPATH"] = folder + os.pathsep + env.get("PYTHONPATH", "")
    code = ("import os,numpy,scipy,networkx,matplotlib,mobility_tool as m,mobility_tool.cli;"
            "print('@@'+m.__version__+'@@'+os.path.dirname(os.path.dirname(os.path.abspath(m.__file__))))")
    try:
        r = subprocess.run([python, "-c", code], env=env, cwd=os.path.expanduser("~"), capture_output=True, timeout=180)
    except (OSError, subprocess.TimeoutExpired) as e:
        return None, None, str(e)
    m = re.search(r"@@([^@]+)@@(.+)", r.stdout.decode("utf-8", "replace"))
    if r.returncode or not m:
        return None, None, "\n".join(r.stderr.decode("utf-8", "replace").strip().splitlines()[-3:])
    return m.group(1), m.group(2).strip(), ""


def find(need, hint):
    want, err, seen = vtuple(need), "", None
    pys = pythons()
    given = os.environ.get("MOBILIS_DIR", "")
    if not given:
        for p in pys:                                       # installed
            v, d, e = loads(p, None)
            if v and vtuple(v) >= want:
                return p, None, v, d
    best = []
    for f in folders(hint):
        v = version_in(f)
        if v and vtuple(v) >= want:
            best.append((vtuple(v), v, f))
    order = [b for b in best if given and b[2].startswith(os.path.abspath(given))] or \
        sorted(best, key=lambda b: b[0], reverse=True)
    for _, v, f in order[:3]:
        seen = seen or (v, f)
        for p in pys:
            got, d, e = loads(p, f)
            if got == v:
                return p, f, v, f
            err = e or err
    if seen:
        say("python", v=seen[0], d=seen[1], err=err)
    else:
        say("none", need=need)
    return None


def main():
    with open(os.path.join(HERE, "job.json"), encoding="utf-8") as fh:
        job = json.load(fh)
    hit = find(job["min_version"], job.get("app", ""))
    if not hit:
        return 3
    python, folder, v, d = hit
    say("use", v=v, d=d, p=python)
    env = dict(os.environ, PYTHONUTF8="1")
    if folder:
        env["PYTHONPATH"] = folder + os.pathsep + env.get("PYTHONPATH", "")
    try:
        return subprocess.call([python, "-u", "-m", "mobility_tool", "job-run", HERE] + sys.argv[1:], env=env)
    except KeyboardInterrupt:
        return 130


if __name__ == "__main__":
    sys.exit(main())
