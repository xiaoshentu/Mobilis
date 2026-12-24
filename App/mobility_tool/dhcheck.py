# -*- coding: utf-8 -*-
"""Check double-hybrid excited-state inputs (.inp) before they are submitted.

    keywords        functional names compared with the list of double hybrids (hyphens matter: wB2GPPLYP is not a
                    keyword, wB2GP-PLYP is), auxiliary /C basis, nroots, triplets, tda
    structure       electrons and multiplicity, missing coordinate file, missing end of the coordinates
    size            active occupied n_o (chemical core frozen), virtuals n_v = N_bf − n_occ, and the file of the
                    (ia|jb) integrals, (n_o n_v)² × 8 bytes, against the free disk space
    time            scaled from a finished run: t = t_ref · (n_o² n_v² N_aux)/(…)_ref · (cores_ref / cores) ·
                    (¾ + ¼ roots/roots_ref). The built-in reference is one 118-atom SVP run on 48 cores (177 min for the
                    excited-state part); --ref-output takes a run of the user's own machine instead. A factor 2–3
                    is the expected accuracy.
    files           name.inp.inp, outputs that already exist, lock and scratch files left by an interrupted run,
                    an old .gbw that would be read as the initial guess. Nothing is deleted.
"""
import difflib
import glob
import os
import re
import shutil

from ._mrtadf_text import msg

DOUBLE_HYBRIDS = """B2PLYP mPW2PLYP B2GP-PLYP B2K-PLYP B2T-PLYP B2NC-PLYP PWPB95 PBE-QIDH PBE0-DH PBE0-2 DSD-BLYP DSD-BLYP/2013
DSD-PBEP86 DSD-PBEP86/2013 DSD-PBEB95 revDSD-PBEP86/2021 revDSD-PBEP86-D4/2021 revDOD-PBEP86/2021
revDOD-PBEP86-D4/2021 r2SCAN-CIDH r2SCAN-QIDH r2SCAN0-2 r2SCAN0-DH Pr2SCAN50 Pr2SCAN69 kPr2SCAN50 wPr2SCAN50
SCS/SOS-B2PLYP21 SCS-PBE-QIDH SOS-PBE-QIDH SCS-B2GP-PLYP21 SOS-B2GP-PLYP21 wB97M(2) wB97X-2 RSX-QIDH RSX-0DH wB2PLYP
wB2GP-PLYP wB88PP86 wPBEPP86 SCS/SOS-wB2PLYP SCS-wB2GP-PLYP SOS-wB2GP-PLYP SCS-RSX-QIDH SOS-RSX-QIDH SCS-wB88PP86
SOS-wB88PP86 SCS-wPBEPP86 SOS-wPBEPP86""".split()
_NORM = {re.sub(r"[-_/()]", "", k).upper(): k for k in DOUBLE_HYBRIDS}
_EXACT = {k.upper(): k for k in DOUBLE_HYBRIDS}
_OTHER_KEYS = ("wB97X-D3 wB97X-D3BJ wB97X-D4 wB97X-V wB97M-V wB97X wB97X-3c B3LYP PBE0 CAM-B3LYP LC-PBE LC-BLYP M062X BHandHLYP BLYP BP86 PBE "
               "TPSSh revPBE D3BJ D4 LC-wPBE r2SCAN r2SCAN0 PW6B95 PW1PW B1LYP B3PW91 X3LYP TPSS TPSS0").upper().split()
_SYM = ("X H He Li Be B C N O F Ne Na Mg Al Si P S Cl Ar K Ca Sc Ti V Cr Mn Fe Co Ni Cu Zn Ga Ge As Se Br Kr Rb Sr Y Zr "
        "Nb Mo Tc Ru Rh Pd Ag Cd In Sn Sb Te I Xe").split()
# contracted functions per atom: H, B–F, Si–Cl, Se/Br
_NBF = {"DEF2-SVP": (5, 14, 18, 32), "DEF2-SV(P)": (2, 14, 18, 32), "DEF2-TZVP": (6, 31, 37, 48),
        "DEF2-TZVP(-F)": (6, 24, 30, 48), "DEF2-TZVPP": (14, 31, 42, 48), "DEF2-QZVPP": (30, 57, 70, 75),
        "CC-PVDZ": (5, 14, 18, 27), "CC-PVTZ": (14, 30, 34, 43), "6-31G*": (2, 14, 18, 32), "6-31G(D)": (2, 14, 18, 32)}
REF = {"n_o": 169, "n_v": 997, "n_aux": 4100, "nroots": 5, "nprocs": 48, "seconds": 10617.0, "source": "built-in"}


def _core(z):
    return 0 if z <= 2 else 2 if z <= 10 else 10 if z <= 18 else 18 if z <= 36 else 36


def _nbf(basis, z):
    t = _NBF.get(basis.upper())
    if t is None:
        return None
    if z == 1:
        return t[0]
    if 5 <= z <= 9:
        return t[1]
    if 14 <= z <= 17:
        return t[2]
    return t[3] if z in (34, 35) else None


def parse_input(path):
    """Keywords, blocks and geometry of an .inp file."""
    text = open(path, encoding="utf-8-sig", errors="replace").read()
    lines = [re.sub(r"#[^#\n]*#?", "", ln).rstrip() for ln in text.splitlines()]
    keys = [t for ln in lines if ln.lstrip().startswith("!") for t in ln.lstrip()[1:].split()]
    body = "\n".join(ln for ln in lines if not ln.lstrip().startswith("!"))
    num = lambda pat, d=None: (lambda m: int(m.group(1)) if m else d)(re.search(pat, body, re.I))  # noqa: E731
    out = {"path": str(path), "keys": keys, "nprocs": num(r"\bnprocs\s+(\d+)", 1), "maxcore": num(r"%maxcore\s+(\d+)"),
           "nroots": num(r"\bnroots\s+(\d+)"), "dcorr": num(r"\bdcorr\s+(\d+)"),
           "tddft": bool(re.search(r"%(tddft|cis)\b", body, re.I)),
           "triplets": bool(re.search(r"\btriplets\s+true", body, re.I)),
           "tda_off": bool(re.search(r"\btda\s+false", body, re.I)), "atoms": None, "charge": 0, "mult": 1, "xyzfile": None,
           "closed": True}
    for k in keys:
        m = re.fullmatch(r"PAL(\d+)", k, re.I)
        if m:
            out["nprocs"] = int(m.group(1))
    for k, ln in enumerate(lines):
        m = re.match(r"\s*\*\s*(xyzfile|xyz|gzmt|int|internal)\s+(-?\d+)\s+(\d+)\s*(\S.*)?$", ln, re.I)
        if not m:
            continue
        out["charge"], out["mult"] = int(m.group(2)), int(m.group(3))
        if m.group(1).lower() == "xyzfile":
            f = (m.group(4) or "").strip().strip('"')
            out["xyzfile"] = f
            p = os.path.join(os.path.dirname(os.path.abspath(path)), f)
            if f and os.path.exists(p):
                rows = open(p, encoding="utf-8", errors="replace").read().splitlines()[2:]
                out["atoms"] = [r.split()[0].capitalize() for r in rows if len(r.split()) >= 4]
        elif m.group(1).lower() == "xyz":
            at, closed = [], False
            for row in lines[k + 1:]:
                if row.strip().startswith("*"):
                    closed = True
                    break
                p = row.replace(":", " ").split()
                if len(p) >= 4 and re.match(r"[A-Za-z]{1,2}$", p[0]):
                    at.append(p[0].capitalize())
            out["atoms"], out["closed"] = at, closed
        break
    return out


def reference_from_output(path):
    """Sizes and duration of a finished double-hybrid TDA run of the user's own machine."""
    t = open(path, encoding="utf-8", errors="ignore").read()
    f = lambda pat: re.findall(pat, t, re.I)  # noqa: E731
    i, a = f(r"Range of internal-indices\s+\.+\s+(\d+)\s*-\s*(\d+)"), f(r"Range of external-indices\s+\.+\s+(\d+)\s*-\s*(\d+)")
    aux = f(r"Number of aux functions\s+\.+\s+(\d+)")
    nr = f(r"Number of roots to be determined\s+\.+\s+(\d+)")
    np_ = f(r"nprocs\s+(\d+)") or f(r"!.*\bPAL(\d+)")
    cis = f(r"CIS module\s+\.+\s+([\d.]+) sec")
    if not (i and a and aux and cis):
        raise ValueError(msg("bad_ref", path=path))
    return {"n_o": int(i[-1][1]) - int(i[-1][0]) + 1, "n_v": int(a[-1][1]) - int(a[-1][0]) + 1, "n_aux": int(aux[-1]),
            "nroots": int(nr[-1]) if nr else 5, "nprocs": int(np_[0]) if np_ else 1, "seconds": float(cis[-1]),
            "source": os.path.basename(path)}


def estimate(n_o, n_v, n_aux, nroots, nprocs, ref=None):
    r = ref or REF
    s = (n_o ** 2 * n_v ** 2 * n_aux) / (r["n_o"] ** 2 * r["n_v"] ** 2 * r["n_aux"])
    return r["seconds"] * s * r["nprocs"] / max(nprocs, 1) * (0.75 + 0.25 * nroots / max(r["nroots"], 1))


def check(path, scratch="", ref=None):
    """{"file", "issues": [(level, text)], sizes…}; level: error / warning / ok."""
    q = []
    p = parse_input(path)
    folder = os.path.dirname(os.path.abspath(path))
    name = os.path.basename(path)
    out = {"file": str(path), "issues": q}
    if re.search(r"\.inp\.inp$", name, re.I):
        q.append(("error", msg("c_double", name=name, good=name[:-4])))
    # --- keywords
    fun = None
    bas = ""
    for k in p["keys"]:
        u = k.upper()
        if u in _EXACT:
            fun = _EXACT[u]
        elif u in _NBF:
            bas = k
        elif re.match(r"(DEF2-|MA-DEF2|CC-P|AUG-CC|6-31)", u) and "/" not in u:
            bas = bas or k
        elif u not in _OTHER_KEYS and "/J" not in u and "/C" not in u:
            n = re.sub(r"[-_/()]", "", u)
            close = [_NORM[n]] if n in _NORM else [_NORM[c] for c in difflib.get_close_matches(n, list(_NORM), 1, 0.86)]
            if close and len(n) > 5:
                q.append(("error", msg("c_keyword", bad=k, good=close[0])))
                fun = fun or close[0]
    out["functional"], out["basis"] = fun, bas
    if fun:
        if not any("/C" in k.upper() or k.upper() == "AUTOAUX" for k in p["keys"]):
            q.append(("warning", msg("c_auxc", basis=bas or "def2-SVP")))
        if p["tddft"] and not p["triplets"]:
            q.append(("warning", msg("c_triplets")))
        if p["tddft"] and p["tda_off"]:
            q.append(("warning", msg("c_tda")))
        if not p["tddft"]:
            q.append(("warning", msg("c_notddft")))
    elif not any(i[0] == "error" for i in q):
        q.append(("warning", msg("c_nodh")))
    # --- structure and sizes
    if p["xyzfile"] is not None and p["atoms"] is None:
        q.append(("error", msg("c_xyz", file=p["xyzfile"])))
    if not p["closed"]:
        q.append(("error", msg("c_star")))
    z = [_SYM.index(s) for s in p["atoms"] or [] if s in _SYM]
    if p["atoms"] and len(z) == len(p["atoms"]):
        ne = sum(z) - p["charge"]
        if (ne - p["mult"] + 1) % 2:
            q.append(("error", msg("c_mult", n=ne, mult=p["mult"])))
        nb = [_nbf(bas, x) for x in z]
        out.update(n_atoms=len(z), n_electrons=ne)
        if None in nb or not nb:
            q.append(("warning", msg("c_basis", basis=bas or "?")))
        else:
            nbf = sum(nb)
            nocc = (ne + p["mult"] - 1) // 2
            n_o = nocc - sum(_core(x) for x in z) // 2
            n_v = nbf - nocc
            aux = 3.31 * nbf
            size = (n_o * n_v) ** 2 * 8.0
            t = estimate(n_o, n_v, aux, p["nroots"] or 3, p["nprocs"], ref)
            out.update(nbf=nbf, n_o=n_o, n_v=n_v, iajb_GB=size / 1e9, hours=t / 3600, ref=(ref or REF)["source"],
                       ram_GB=(p["maxcore"] or 0) * p["nprocs"] / 1000)
            where = scratch or folder
            free = shutil.disk_usage(where).free
            out["free_GB"] = free / 1e9
            if fun and size > 0.9 * free:
                q.append(("error", msg("c_disk", need=f"{size / 1e9:.0f}", free=f"{free / 1e9:.0f}", where=where)))
            elif fun and size > 0.5 * free:
                q.append(("warning", msg("c_disk2", need=f"{size / 1e9:.0f}", free=f"{free / 1e9:.0f}", where=where)))
    elif p["atoms"] is not None:
        q.append(("error", msg("c_atoms")))
    # --- files next to the input
    stem = re.sub(r"(\.inp)+$", "", name, flags=re.I)
    esc = glob.escape(os.path.join(folder, stem))
    left = [f for f in glob.glob(esc + "*") if re.match(re.escape(stem) + r"(\.|_).*(\.tmp(\.\d+)?|\.lock|\.lck)$",
                                                        os.path.basename(f), re.I)]
    if left:
        q.append(("warning", msg("c_left", n=len(left), size=f"{sum(os.path.getsize(f) for f in left) / 1e9:.2f}",
                                 files=", ".join(os.path.basename(f) for f in sorted(left)[:4]))))
        out["leftover"] = sorted(left)
    for ext in (".out", ".log"):
        f = os.path.join(folder, stem + ext)
        if os.path.exists(f):
            tail = open(f, encoding="utf-8", errors="ignore").read()[-3000:]
            done = "TERMINATED NORMALLY" in tail
            q.append(("warning", msg("c_done" if done else "c_unfinished", file=os.path.basename(f))))
    if os.path.exists(os.path.join(folder, stem + ".gbw")) and "NOAUTOSTART" not in [k.upper() for k in p["keys"]]:
        q.append(("warning", msg("c_gbw", file=stem + ".gbw")))
    return out


def collect(paths):
    out = []
    for p in paths:
        out += sorted(glob.glob(os.path.join(glob.escape(p), "**", "*.inp"), recursive=True)) if os.path.isdir(p) else [p]
    if not out:
        raise ValueError(msg("c_none"))
    return list(dict.fromkeys(out))


def totals(res, scratch=""):
    """Inputs that share a scratch folder: total time in sequence and the largest file."""
    ok = [r for r in res if "iajb_GB" in r]
    return {"n": len(res), "errors": sum(any(i[0] == "error" for i in r["issues"]) for r in res),
            "hours": sum(r["hours"] for r in ok), "largest_GB": max((r["iajb_GB"] for r in ok), default=0.0)}
