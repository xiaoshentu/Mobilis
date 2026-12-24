"""Gaussian inputs that do not need a checkpoint file.

An input that continues from an earlier job (%oldchk + geom=check, often guess=read or opt=readfc) can only run where
that job's .chk is. Moving jobs between machines (Windows servers, school nodes, a supercomputer) then means
moving the chk, or an fchk that has to be converted back with unfchk, which fails between some Gaussian revisions.
inline_geometry rewrites such an input with the geometry written out explicitly, taken from the output (.log /
.out) or .fchk of the job the %oldchk points to:
  * %oldchk, geom=check / geom=allcheck and guess=read are removed (guess=read only changes the SCF start; for
    hard-to-converge ions use scf=(xqc) instead);
  * opt=readfc becomes opt=calcfc with calcfc=True, otherwise the option is dropped (default model Hessian);
  * charge and multiplicity are kept from the input (geom=allcheck inputs, which have none, take them from the
    source output);
  * the new input keeps the line endings (CRLF / LF) of the original.
"""
import os
import re

from .gaussian_io import read_geometry

SOURCE_EXT = (".log", ".out", ".fchk", ".fch")


def _split(text):
    """(link lines, route, title, charge-multiplicity line or None, body lines after the molecule spec)."""
    lines = text.replace("\r\n", "\n").split("\n")
    i = 0
    links = []
    while i < len(lines) and lines[i].strip().startswith("%"):
        links.append(lines[i].strip())
        i += 1
    route = []
    while i < len(lines) and lines[i].strip():
        route.append(lines[i].strip())
        i += 1
    route = " ".join(route)
    i += 1
    title = []
    while i < len(lines) and lines[i].strip():
        title.append(lines[i].rstrip())
        i += 1
    i += 1
    cm = None
    if i < len(lines) and re.match(r"^\s*-?\d+\s+\d+", lines[i]):
        cm = lines[i].strip()
        i += 1
    # existing coordinates (should be none with geom=check) and the rest (basis sets, …) after the blank line
    while i < len(lines) and lines[i].strip():
        i += 1
    rest = lines[i + 1:] if i < len(lines) else []
    while rest and not rest[-1].strip():
        rest.pop()
    return links, route, "\n".join(title), cm, rest


def _clean_route(route, calcfc=False):
    notes = []
    r = route
    if re.search(r"\bgeom\s*=\s*\(?[^\s)]*allcheck", r, re.I):
        notes.append("geom=allcheck removed (title, charge and multiplicity from the source output)")
    r, n = re.subn(r"\s+geom\s*=\s*(\([^)]*\)|\S+)", lambda m: _keep_geom(m.group(0)), r, flags=re.I)
    r, n = re.subn(r"\s+guess\s*=\s*(\(\s*read\s*\)|read)", "", r, flags=re.I)
    if n:
        notes.append("guess=read removed (the SCF starts from the default guess)")
    m = re.search(r"\bopt\s*=\s*\(([^)]*)\)|\bopt\s*=\s*(\w+)", r, re.I)
    if m:
        opts = [o.strip() for o in (m.group(1) or m.group(2)).split(",") if o.strip()]
        if any(o.lower() == "readfc" for o in opts):
            opts = [o for o in opts if o.lower() != "readfc"]
            if calcfc:
                opts.insert(0, "calcfc")
                notes.append("opt=readfc → calcfc (force constants computed at the start)")
            else:
                notes.append("opt=readfc removed (default model Hessian; add --calcfc for a difficult optimization)")
            new = "opt" + ("=(" + ",".join(opts) + ")" if opts else "")
            r = r[:m.start()] + new + r[m.end():]
    return " ".join(r.split()), notes


def _keep_geom(token):
    """Keep geom= options that are not about reading the chk (e.g. geom=connectivity is dropped too: it reads the
    bonding from the molecule section that the new input does not contain)."""
    val = token.split("=", 1)[1].strip()
    opts = [o.strip() for o in val.strip("()").split(",") if o.strip()]
    keep = [o for o in opts if o.lower() not in ("check", "allcheck", "checkpoint", "connectivity", "modredundant")
            and not o.lower().startswith("step")]
    if not keep:
        return ""
    return " geom=" + (keep[0] if len(keep) == 1 else "(" + ",".join(keep) + ")")


def find_source(gjf_path, links):
    """The output / fchk of the job the %oldchk points to, next to the input."""
    old = next((l.split("=", 1)[1].strip() for l in links if l.lower().startswith("%oldchk=")), None)
    if not old:
        return None, None
    base = os.path.splitext(os.path.basename(old.replace("\\", "/")))[0]
    folder = os.path.dirname(os.path.abspath(gjf_path))
    for ext in SOURCE_EXT:
        p = os.path.join(folder, base + ext)
        if os.path.isfile(p):
            return p, old
    return None, old


def _source_state(path):
    """(charge, multiplicity, normal terminations, finished optimization?) of a source output; None for fchk."""
    if not path.lower().endswith((".log", ".out")):
        return None
    t = open(path, encoding="utf-8", errors="ignore").read()
    cm = re.search(r"Charge =\s*(-?\d+)\s+Multiplicity =\s*(\d+)", t)
    opt = "Optimization completed" in t or " Stationary point found" in t
    has_opt = "Berny optimization" in t or "Step number" in t
    return (int(cm.group(1)) if cm else None, int(cm.group(2)) if cm else None,
            t.count("Normal termination"), (opt or not has_opt))


def inline_geometry(gjf_path, out_path=None, source=None, calcfc=False):
    """Write the chk-free version of one input. Returns (path written, report dict)."""
    raw = open(gjf_path, "rb").read().decode("utf-8", errors="ignore")
    crlf = "\r\n" in raw
    links, route, title, cm, rest = _split(raw)
    reads_chk = bool(re.search(r"\bgeom\s*=\s*\(?[^\s)]*(all)?check", route, re.I))
    if not reads_chk and not any(l.lower().startswith("%oldchk") for l in links):
        return None, {"skipped": "does not read a checkpoint"}
    src, old = (source, None) if source else find_source(gjf_path, links)
    if not src:
        raise ValueError(f"no output or fchk of {old or '(no %oldchk)'} next to the input: give --source")
    atoms = read_geometry(src)
    st = _source_state(src)
    warnings = []
    if st is not None:
        if st[2] == 0:
            warnings.append(f"{os.path.basename(src)} did not end normally: the last geometry in it is used")
        if not st[3]:
            warnings.append(f"the optimization in {os.path.basename(src)} has not converged")
    if cm is None:
        if st is None or st[0] is None:
            raise ValueError("the input has no charge / multiplicity and the source does not give them")
        cm = f"{st[0]} {st[1]}"
    new_route, notes = _clean_route(route, calcfc)
    new_links = [l for l in links if not l.lower().startswith("%oldchk")]
    title = (title or os.path.splitext(os.path.basename(gjf_path))[0]) + \
        f" [geometry from {os.path.basename(src)}, no chk]"
    L = new_links + [new_route, "", title, "", cm]
    L += [f" {s:<2s} {x:14.8f} {y:14.8f} {z:14.8f}" for s, x, y, z in atoms]
    L.append("")
    if rest:
        L += rest + [""]
    out_path = out_path or gjf_path
    with open(out_path, "w", newline="\r\n" if crlf else "\n", encoding="utf-8") as fh:
        fh.write("\n".join(L) + "\n")
    return out_path, {"source": src, "oldchk": old, "route": new_route, "natoms": len(atoms), "notes": notes,
                      "warnings": warnings, "newline": "CRLF" if crlf else "LF"}
