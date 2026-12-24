"""Built-in example cases (v1.98.0): a real molecule with all input files, the reference results of every step and the
measured values it is compared with. A case is a folder mobility_tool/cases/<key>/ with case.json:

  key, title, molecule, tutorial      names and the tutorial that walks through the case
  folder                              default name of the working copy
  steps   [{key, title, tier, cmd, args, gives, outputs, minutes, note}]
          tier: "builtin" (runs here in seconds–minutes), "md" (needs GROMACS), "qc" (needs Gaussian); builtin steps
          are what `case run` executes; the others are shown with their command line and their bundled result
  reference                           the bundled results of this release (what `case run` should reproduce)
  compare {name, quantities: {quantity: {file, path, transform}}}
          how `case compare` reads the results of the working copy for bench-ref (exp4)

`case open` copies the folder, `case run` executes the built-in steps in the copy, `case compare` puts the results next
to the measured values.

v2.26.2 tracks: a step may carry "track" ("demo", the default, or "formal"). The demo track is the fast teaching route
(minutes on a laptop); the formal track starts from production inputs bundled with the case (DFT λ, calibrated
couplings, equilibrium MD, distributed multipoles) and compares at the conditions of the measurement. case.json may
hold "compare_<track>" for the quantities of a track (default "compare"), "tracks" {track: {title, title_en, note,
note_en}} and "ensemble" {status, ...} for results of several independent morphologies (filled in when available)."""
import json
import math
import os
import shutil
import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent / "cases"
TIERS = {"builtin": "built-in", "md": "needs GROMACS", "qc": "needs Gaussian"}


def available():
    """Keys of the bundled cases, in the order of their 'order' field."""
    out = []
    if ROOT.is_dir():
        for d in ROOT.iterdir():
            if (d / "case.json").is_file():
                out.append(d.name)
    return sorted(out, key=lambda k: (load(k).get("order", 99), k))


def load(key):
    p = ROOT / str(key).lower() / "case.json"
    if not p.is_file():
        raise ValueError(f"unknown example case: {key} (available: {', '.join(available()) or 'none'})")
    return json.loads(p.read_text(encoding="utf-8"))


def case_dir(key):
    load(key)
    return ROOT / str(key).lower()


def copy_case(key, dest=None, overwrite=False):
    """Copy a case into dest (default: ./<folder>) and return the path. An existing non-empty folder is kept unless
    overwrite: then only the bundled files are replaced (the user's own outputs stay)."""
    c = load(key)
    dest = Path(dest or c.get("folder") or key)
    if dest.exists() and any(dest.iterdir()) and not overwrite:
        raise ValueError(f"{dest}: folder exists and is not empty (use --force to refresh the bundled files)")
    src = case_dir(key)
    for p in src.rglob("*"):
        if p.is_dir() or p.name == "__pycache__" or p.suffix == ".pyc":
            continue
        q = dest / p.relative_to(src)
        q.parent.mkdir(parents=True, exist_ok=True)
        shutil.copy2(p, q)
    return dest


TRACKS = ("demo", "formal")


def track_of(s):
    return s.get("track", "demo")


def tracks(c):
    """Tracks present in a case, in the order demo, formal."""
    have = {track_of(s) for s in c.get("steps", [])}
    return [t for t in TRACKS if t in have] + sorted(have - set(TRACKS))


def steps(c, tier=None, track=None):
    """Steps of a case; tier filters by tier, track by track ("all" or None: every track)."""
    return [s for s in c.get("steps", []) if (tier is None or s.get("tier") == tier)
            and (track in (None, "all") or track_of(s) == track)]


def compare_spec(c, track="demo"):
    """The compare section of a track: compare_<track>, else compare (the demo track)."""
    if track and track != "demo" and c.get(f"compare_{track}"):
        return c[f"compare_{track}"]
    return c.get("compare", {})


def command_line(s, lang="zh"):
    """The command line of a step as the user types it."""
    pre = "python -m mobility_tool " + (f"--lang {lang} " if lang == "zh" else "")
    return pre + " ".join([s["cmd"]] + [_quote(a) for a in s.get("args", [])])


def _quote(a):
    a = str(a)
    return f'"{a}"' if (" " in a or a == "") else a


def missing_inputs(s, folder):
    """Input files of a step that are not in the folder (arguments that look like relative paths of the case)."""
    out = []
    for a in s.get("inputs", []):
        if not (Path(folder) / a).exists():
            out.append(a)
    return out


def run_step(s, folder, lang="zh", log=None):
    """Run one step in folder with the current interpreter; return (returncode, seconds)."""
    import time
    env = dict(os.environ)
    pkg = str(Path(__file__).resolve().parent.parent)
    env["PYTHONPATH"] = pkg + (os.pathsep + env["PYTHONPATH"] if env.get("PYTHONPATH") else "")
    env.setdefault("PYTHONIOENCODING", "utf-8")
    cmd = [sys.executable, "-m", "mobility_tool"] + (["--lang", lang] if lang == "zh" else []) + [s["cmd"]] + \
        [str(a) for a in s.get("args", [])]
    t = time.time()
    with subprocess.Popen(cmd, cwd=str(folder), env=env, stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
                          text=True, encoding="utf-8", errors="replace") as p:
        for line in p.stdout:
            if log:
                log(line.rstrip("\n"))
        rc = p.wait()
    return rc, time.time() - t


# ------------------------------------------------------------------------------------------- results of a copy
def _same(v, want):
    try:
        return math.isclose(float(v), float(want), rel_tol=1e-6)
    except (TypeError, ValueError):
        return str(v) == want


def _dig(js, path):
    """Value at a dotted path; list items by index, or by a key match "[name=value]" or "[a=x,b=y]" (all must match;
    numbers compared with a relative tolerance of 1e-6, e.g. by_field.[observable=tof_tangent,field_V_cm=166000].mu)."""
    cur = js
    for k in path.split("."):
        if k.startswith("[") and k.endswith("]") and "=" in k:
            conds = [c.split("=", 1) for c in k[1:-1].split(",")]
            if not isinstance(cur, list):
                return None
            hit = next((item for item in cur if isinstance(item, dict)
                        and all(name in item and _same(item[name], want) for name, want in conds)), None)
            if hit is None:
                return None
            cur = hit
            continue
        if isinstance(cur, list):
            try:
                cur = cur[int(k)]
            except (ValueError, IndexError):
                return None
        elif isinstance(cur, dict):
            if k not in cur:
                return None
            cur = cur[k]
        else:
            return None
    return cur


def collect(key, folder, track="demo"):
    """{quantity: (value, source file)} read from the outputs in folder as described by case.json 'compare' (or
    'compare_<track>'). Quantities whose file is missing are left out. For each quantity the first listed source that
    exists wins."""
    c = load(key)
    out = {}
    for q, specs in compare_spec(c, track).get("quantities", {}).items():
        for spec in specs if isinstance(specs, list) else [specs]:
            p = Path(folder) / spec["file"]
            if not p.is_file():
                continue
            try:
                v = _dig(json.loads(p.read_text(encoding="utf-8")), spec["path"])
                v = float(v)
            except (ValueError, TypeError, json.JSONDecodeError):
                continue
            if not math.isfinite(v):
                continue
            tr = spec.get("transform")
            if tr == "log10":
                if v <= 0:
                    continue
                v = math.log10(v)
            elif tr == "meV->eV":
                v = v / 1000.0
            elif tr == "K->C":
                v = v - 273.15
            out[q] = (v, spec["file"])
            break
    return out


def reference_values(key, track="demo"):
    """{quantity: value} of the bundled reference results (same quantity names as collect)."""
    c = load(key)
    return {q: float(v) for q, v in compare_spec(c, track).get("reference", {}).items() if v is not None}


def compare(key, folder=None, use_reference=False, track="demo"):
    """Rows {quantity, mobilis, source, exp, exp_range, ratio_or_diff, in_range} against bench-ref exp4."""
    from . import benchref as BR
    c = load(key)
    name = compare_spec(c, track).get("name", c.get("molecule", key))
    vals = {} if use_reference or folder is None else collect(key, folder, track)
    src = "bundled reference"
    if not vals:
        vals = {q: (v, src) for q, v in reference_values(key, track).items()}
    res = BR.compare("exp4", {BR.norm(name): (name, {q: v for q, (v, _) in vals.items()})})
    rows = []
    for q, (v, f) in vals.items():
        r = next((x for x in res.get(q, {}).get("rows", [])), None)
        e = r.get("exp") if r else None
        row = {"quantity": q, "mobilis": v, "source": f, "exp": e, "exp_range": r.get("exp_range") if r else None,
               "in_range": r.get("in_range") if r else None}
        if e is not None:
            row["factor" if q.startswith("log10_") else "diff"] = (10 ** (v - e)) if q.startswith("log10_") else v - e
        rows.append(row)
    return rows


def write_results_csv(key, rows, path, track="demo"):
    """The csv that bench-ref --dataset exp4 --results reads."""
    c = load(key)
    name = compare_spec(c, track).get("name", c.get("molecule", key))
    cols = [r["quantity"] for r in rows]
    with open(path, "w", encoding="utf-8") as fh:
        fh.write(",".join(["name"] + cols) + "\n")
        fh.write(",".join([name] + [f"{r['mobilis']:.6g}" for r in rows]) + "\n")
    return path
