"""Several independent films (seeds) of one recipe: find their frames and pool the results as mean ± standard
deviation (order, refractive, gsp, dep-scan).

A seeds directory is one written by film-setup --seeds (seeds.json lists seed_01 …). For every seed the analysed
structure is the first that exists of: backmap/relax.gro (back-mapped and relaxed all-atom film), backmap/backmap.gro,
final_frames.gro (the film of film-run)."""
import glob
import json
import math
import os

PREFER = ("backmap/relax.gro", "backmap/backmap.gro", "final_frames.gro")


def seed_dirs(path):
    """Seed directories of a seeds directory (seeds.json), else []."""
    p = os.path.join(path, "seeds.json")
    if not os.path.isfile(p):
        return []
    info = json.load(open(p, encoding="utf-8"))
    return [os.path.join(path, d) for d in info.get("dirs", [])]


def frames_of(d, prefer=PREFER):
    for rel in prefer:
        q = os.path.join(d, rel)
        if os.path.isfile(q):
            return q
    return None


def expand(paths, prefer=PREFER):
    """Film files from a list of files, glob patterns, seeds directories or film directories. Returns
    [(label, file)]; seeds without a finished film are skipped (listed in the second return value)."""
    out, missing = [], []
    for x in ([paths] if isinstance(paths, str) else paths):
        if not x:
            continue
        if os.path.isdir(x):
            sd = seed_dirs(x)
            for d in (sd or [x]):
                f = frames_of(d, prefer)
                (out.append((os.path.basename(d.rstrip("/\\")), f)) if f else missing.append(d))
            continue
        hits = sorted(glob.glob(x)) or [x]
        for f in hits:
            out.append((os.path.basename(os.path.dirname(os.path.abspath(f))) + "/" + os.path.basename(f), f))
    return out, missing


def stats(values):
    """mean, sample standard deviation, standard error and n of the finite values."""
    v = [float(x) for x in values if x is not None and math.isfinite(float(x))]
    n = len(v)
    if not n:
        return {"mean": None, "sd": None, "sem": None, "n": 0}
    m = sum(v) / n
    sd = math.sqrt(sum((x - m) ** 2 for x in v) / (n - 1)) if n > 1 else 0.0
    return {"mean": m, "sd": sd, "sem": sd / math.sqrt(n) if n > 1 else 0.0, "n": n}


def aggregate(results, keys):
    """{key: stats} over a list of result dictionaries."""
    return {k: stats([r.get(k) for r in results if isinstance(r.get(k), (int, float))]) for k in keys}


def fmt(s, digits=3, sign=True):
    """'+0.123 ± 0.045 (n = 5)' for a stats dictionary."""
    if not s or s["mean"] is None:
        return "—"
    f = f"{{:{'+' if sign else ''}.{digits}f}}"
    if s["n"] == 1:
        return f.format(s["mean"])
    return f.format(s["mean"]) + f" ± {s['sd']:.{digits}f} (n = {s['n']})"
