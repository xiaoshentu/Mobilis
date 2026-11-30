"""Imaginary frequencies after a Gaussian opt+freq, and symmetric start structures.

reopt-gen: read the final structure and the imaginary mode(s) of a Gaussian opt+freq output and write a
re-optimization input that starts displaced along those modes (opt=(readfc|calcfc,tight), the original route,
charge and multiplicity otherwise unchanged). Two cases are told apart:
  * symmetric saddle — the optimization kept a point-group symmetry (e.g. a molecule on a crystallographic inversion
    centre) and the imaginary mode breaks it: `nosymm` is added (otherwise Gaussian symmetrizes the displaced
    start back), and the jobs that use this structure have to be redone as well;
  * flat mode — C1 (or a totally symmetric imaginary mode): a soft torsion not converged with the default criteria;
    only this structure is re-optimized.

point_group / symmetric: a structure (before any calculation) that is mapped onto itself by an inversion, a C2
rotation or a mirror plane through its centre of mass — Gaussian would keep that symmetry during the optimization.
"""
import os
import re

import numpy as np


TOTALLY_SYMMETRIC = {"A", "AG", "A1", "A'", "A1G", "A1'", "SGG", "SG"}
_EL = ("X H He Li Be B C N O F Ne Na Mg Al Si P S Cl Ar K Ca Sc Ti V Cr Mn Fe Co Ni Cu Zn Ga Ge As Se Br Kr Rb Sr Y Zr "
       "Nb Mo Tc Ru Rh Pd Ag Cd In Sn Sb Te I Xe Cs Ba La Ce Pr Nd Pm Sm Eu Gd Tb Dy Ho Er Tm Yb Lu Hf Ta W Re Os Ir Pt "
       "Au Hg Tl Pb Bi").split()


def _orientation(text):
    """Last 'Standard orientation' (or 'Input orientation' with nosymm) block: (Z, X)."""
    blocks = re.split(r"(Standard orientation:|Input orientation:)", text)
    if len(blocks) < 3:
        raise ValueError("no orientation block in the output")
    body = blocks[-1].split("-" * 69)
    rows = [l.split() for l in body[2].strip().splitlines()]
    Z = [int(r[1]) for r in rows]
    X = np.array([[float(v) for v in r[3:6]] for r in rows])
    return Z, X


def read_opt_freq(path):
    """Header (%-lines, route, title, charge, multiplicity), final structure and the imaginary modes of the last
    opt+freq in a Gaussian output."""
    text = open(path, encoding="utf-8", errors="ignore").read().replace("\r\n", "\n")
    if "Harmonic frequencies" not in text:
        raise ValueError(f"{path}: no frequency calculation in the output")
    head = text[:text.index("Harmonic frequencies")]
    # input echo of the first job: %-lines and route (the route may continue over several lines, ended by ----)
    links = re.findall(r"^ (%\w+=\S+)", text[:20000], re.M)
    m = re.search(r"^ -{5,}\n( #.*?)\n -{5,}", text[:30000], re.M | re.S)
    # Gaussian wraps the echoed route at a fixed width: join the lines without adding spaces
    route = "".join(l[1:] for l in m.group(1).splitlines()).strip() if m else ""
    cm = re.search(r"Charge =\s*(-?\d+)\s+Multiplicity =\s*(\d+)", text)
    Z, X = _orientation(head)
    fq = text[text.index("Harmonic frequencies"):]
    n = len(Z)
    freqs, syms, modes = [], [], []
    # blocks of up to three modes: index line, symmetry line, 'Frequencies --', …, ' Atom  AN', n rows
    for b in re.finditer(r"\n((?:[ \t]+\d+)+)[ \t]*\n((?:[ \t]+\S+)+)[ \t]*\n Frequencies --((?:[ \t]+-?\d+\.\d+)+)",
                         fq):
        f = [float(v) for v in b.group(3).split()]
        s = b.group(2).split()
        j = fq.index(" Atom  AN", b.end())
        rows = fq[j:].splitlines()[1:n + 1]
        for k in range(len(f)):
            D = np.array([[float(v) for v in r.split()[2 + 3 * k:5 + 3 * k]] for r in rows])
            freqs.append(f[k])
            syms.append(s[k] if k < len(s) else "?")
            modes.append(D)
        if f and min(f) > 0 and len(freqs) > 6:
            break                                    # imaginary modes come first
    pg = re.findall(r"Full point group\s+(\S+)", head)
    return {"links": links, "route": route, "charge": int(cm.group(1)) if cm else 0,
            "mult": int(cm.group(2)) if cm else 1, "Z": Z, "X": X, "freqs": freqs, "mode_symmetry": syms,
            "modes": modes, "point_group": pg[-1] if pg else "?",
            "platform": "windows" if "EM64W" in text[:3000] else "linux",
            "normal": text.count("Normal termination")}


def classify(info):
    """'symmetric saddle' / 'flat mode' / 'minimum'."""
    imag = [i for i, f in enumerate(info["freqs"]) if f < 0]
    if not imag:
        return "minimum", imag
    pg = info["point_group"].upper()
    if pg not in ("C1", "?") and any(info["mode_symmetry"][i].upper() not in TOTALLY_SYMMETRIC for i in imag):
        return "symmetric saddle", imag
    return "flat mode", imag


def new_name(base):
    """PTZBN3_03_T1_optfreq → PTZBN3_03b_T1_reopt; PTZBN3_02b_S1_reopt → PTZBN3_02c_S1_reopt (otherwise <base>_reopt)."""
    m = re.match(r"^(.*_)(\d\d)([a-y]?)_(.+?)_(optfreq|reopt)$", base)
    if m:
        nxt = chr(ord(m.group(3)) + 1) if m.group(3) else "b"
        return f"{m.group(1)}{m.group(2)}{nxt}_{m.group(4)}_reopt"
    return base + "_reopt"


def _route(route, fc="readfc", nosymm=False):
    r = re.sub(r"\s+(geom=\S+|guess=\S+)", "", route, flags=re.I)
    m = re.search(r"\bopt(=\(([^)]*)\)|=(\w+))?", r, re.I)
    if not m:
        raise ValueError(f"no opt keyword in the route: {route}")
    opts = [o.strip() for o in (m.group(2) or m.group(3) or "").split(",") if o.strip()]
    opts = [o for o in opts if o.lower() not in ("readfc", "calcfc", "calcall", "tight", "verytight", "loose")]
    if not any(o.lower().startswith("maxcycles") for o in opts):
        opts.append("maxcycles=300")
    opts = [fc, "tight"] + opts
    r = r[:m.start()] + "opt=(" + ",".join(opts) + ")" + r[m.end():]
    if nosymm and "nosymm" not in r.lower():
        r += " nosymm"
    return r


def write_reopt(path, out=None, amp=0.10, sign=1.0, fc="readfc", nproc=None, mem=None, newline=None):
    """Re-optimization input displaced along the imaginary mode(s). Returns (file, report dict)."""
    info = read_opt_freq(path)
    kind, imag = classify(info)
    if kind == "minimum":
        return None, {"kind": kind, "freqs": info["freqs"][:3], "point_group": info["point_group"]}
    D = np.zeros_like(info["X"])
    for i in imag:
        d = info["modes"][i]
        D += d / max(np.linalg.norm(d, axis=1).max(), 1e-12)
    D *= sign * amp / max(np.linalg.norm(D, axis=1).max(), 1e-12)
    Xn = info["X"] + D
    base = os.path.splitext(os.path.basename(path))[0]
    name = new_name(base)
    oldchk = next((l.split("=", 1)[1] for l in info["links"] if l.lower().startswith("%chk")), base + ".chk")
    links = {l.split("=", 1)[0].lower(): l for l in info["links"]}
    L = []
    if fc == "readfc":
        L.append(f"%oldchk={os.path.basename(oldchk)}")
    L.append(f"%chk={name}.chk")
    L.append(f"%nprocshared={nproc}" if nproc else links.get("%nprocshared", links.get("%nproc", "%nprocshared=32")))
    L.append(f"%mem={mem}" if mem else links.get("%mem", "%mem=40GB"))
    nosym = kind == "symmetric saddle"
    route = _route(info["route"], fc, nosym)
    fs = ", ".join(f"{info['freqs'][i]:.1f}" for i in imag)
    title = (f"{base} re-optimization: {len(imag)} imaginary frequenc{'y' if len(imag) == 1 else 'ies'} ({fs} cm-1, "
             f"{kind}{', point group ' + info['point_group'] if nosym else ''}); start displaced {amp:g} A along "
             + ("that mode" if len(imag) == 1 else "those modes")
             + ("; force constants read from the old chk" if fc == "readfc" else "; force constants computed (calcfc)"))
    L += [route, "", title, "", f"{info['charge']} {info['mult']}"]
    L += [f" {_EL[z]:<2s} {x:14.8f} {y:14.8f} {w:14.8f}" for z, (x, y, w) in zip(info["Z"], Xn)]
    out = out or os.path.join(os.path.dirname(os.path.abspath(path)), name + ".gjf")
    nl = newline or ("\r\n" if info["platform"] == "windows" else "\n")
    with open(out, "w", newline=nl) as fh:
        fh.write("\n".join(L) + "\n\n")
    return out, {"kind": kind, "imag": [info["freqs"][i] for i in imag],
                 "imag_symmetry": [info["mode_symmetry"][i] for i in imag], "point_group": info["point_group"],
                 "route": route, "name": name, "oldchk": os.path.basename(oldchk) if fc == "readfc" else None,
                 "max_displacement_A": amp, "normal_terminations": info["normal"]}


# ---------------------------------------------------------------------------------------- symmetry of a structure
_MASS = {"H": 1.008, "B": 10.81, "C": 12.011, "N": 14.007, "O": 15.999, "F": 18.998, "S": 32.06, "Cl": 35.45,
         "Si": 28.086, "P": 30.974, "Br": 79.904, "I": 126.90}


def symmetry_elements(sym, X, tol=0.05):
    """Operations through the centre of mass that map the structure onto itself (within tol Å per atom): 'i',
    'C2(a)', 'σ(a)' with a = principal axis 1–3. Empty list = no symmetry (C1) as far as these tests go."""
    X = np.asarray(X, float)
    m = np.array([_MASS.get(s, 12.0) for s in sym])
    c = (m[:, None] * X).sum(0) / m.sum()
    Y = X - c
    I = np.einsum("i,ij,ik->jk", m, Y, Y)
    _, V = np.linalg.eigh(np.trace(I) * np.eye(3) - I)
    ops = {"i": -np.eye(3)}
    for k in range(3):
        a = V[:, k]
        ops[f"C2({k + 1})"] = 2 * np.outer(a, a) - np.eye(3)
        ops[f"σ({k + 1})"] = np.eye(3) - 2 * np.outer(a, a)
    sy = np.array(sym)
    found = []
    for name_, R in ops.items():
        Z = Y @ R.T
        ok = True
        for e in set(sym):
            A, B = Y[sy == e], Z[sy == e]
            d = np.linalg.norm(A[:, None, :] - B[None, :, :], axis=2)
            if d.min(axis=0).max() > tol:
                ok = False
                break
        if ok:
            found.append(name_)
    return found
