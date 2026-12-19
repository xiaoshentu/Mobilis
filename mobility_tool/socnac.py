"""Spin–orbit and non-adiabatic couplings from the outputs of other programs.

SOC (cm⁻¹) between singlets S_m and triplets T_n:
    * PySOC (Gaussian TDDFT + rwf; Gao et al., J. Chem. Theory Comput. 2017, 13, 515): the printed table
      "Singlet Triplet RSS +1 0 −1" or its CSV output (pysoc -c);
    * ORCA (TDDFT with DOSOC TRUE): the block "CALCULATED SOCME BETWEEN TRIPLETS AND SINGLETS";
    * a plain table "S1, T2, value" (any separator, header allowed).
  The value used is the root-sum-square over the three triplet sublevels, √Σ_m |⟨S|H_SO|T_m⟩|².

NAC ⟨S0|∂/∂R|S1⟩ (bohr⁻¹, one row per atom):
    * Gaussian 16 TD (NonAdiabaticCoupling / NAC; default in TD frequency jobs): the coupling block of the log
      file, or the corresponding array of the formatted checkpoint file;
    * ORCA (NACME TRUE): "CARTESIAN NON-ADIABATIC COUPLINGS";
    * a plain table (the last three numbers of each row).
"""
import re

import numpy as np

_NUM = r"[-+]?(?:\d+\.\d*|\.\d+|\d+)(?:[EeDd][-+]?\d+)?"
_STATE = re.compile(r"^([ST])(\d+)$", re.I)


def _f(x):
    return float(x.replace("D", "E").replace("d", "e"))


def _norm_state(s):
    m = _STATE.match(s.strip())
    if not m:
        raise ValueError(s)
    return f"{m.group(1).upper()}{int(m.group(2))}"


# ------------------------------------------------------------------------------------------------ SOC
def _orca_soc(text):
    out = {}
    for blk in re.finditer(r"CALCULATED SOCME BETWEEN TRIPLETS AND SINGLETS", text):
        lines = text[blk.end():].splitlines()
        started = False
        for line in lines[1:]:
            vals = re.findall(_NUM, line)
            if len(vals) >= 8 and "(" in line:
                started = True
                t, s = int(vals[0]), int(vals[1])
                comp = [_f(v) for v in vals[2:8]]
                out[(f"S{s}", f"T{t}")] = {"rss": float(np.sqrt(sum(c * c for c in comp))),
                                          "components": comp}
            elif started and not line.strip().startswith("-"):
                break
    return out


def _table_soc(text):
    out = {}
    for line in text.splitlines():
        parts = [p for p in re.split(r"[,\s;\t]+", line.strip()) if p]
        if len(parts) < 3:
            continue
        try:
            a, b = _norm_state(parts[0]), _norm_state(parts[1])
            vals = [_f(p) for p in parts[2:]]
        except ValueError:
            continue
        if a[0] == "T" and b[0] == "S":
            a, b = b, a
        if a[0] != "S" or b[0] != "T":
            continue
        rec = {"rss": vals[0]}
        if len(vals) >= 7 and all(v == v for v in vals[1:7]):
            rec["components"] = vals[1:7]                 # Re/Im of Z, X, Y (orca-soc tables)
        elif len(vals) >= 4:
            rec["components"] = vals[1:4]
        out[(a, b)] = rec
    return out


def read_soc(path):
    """{("S1", "T2"): {"rss": cm⁻¹, ...}} from a PySOC, ORCA or plain-table file."""
    text = open(path, encoding="utf-8", errors="ignore").read()
    out = _orca_soc(text) if "SOCME BETWEEN TRIPLETS AND SINGLETS" in text else {}
    if not out:
        out = _table_soc(text)
    if not out:
        raise ValueError(f"{path}: no spin–orbit couplings found (PySOC table/CSV, ORCA SOCME block or 'S1, T1, value')")
    return out


def soc_value(table, singlet, triplet):
    rec = table.get((_norm_state(singlet), _norm_state(triplet)))
    return None if rec is None else float(rec["rss"])


def soc_summary(table):
    keys = sorted(table, key=lambda k: (int(k[0][1:]), int(k[1][1:])))
    return ", ".join(f"⟨{s}|H_SO|{t}⟩ {table[(s, t)]['rss']:.3g}" for s, t in keys)


# ------------------------------------------------------------------------------------------------ NAC
def _fchk_array(text, pattern):
    m = re.search(r"^(" + pattern + r"[^\n]*?)\s+R\s+N=\s*(\d+)\s*$", text, re.M | re.I)
    if not m:
        return None
    n = int(m.group(2))
    vals = re.findall(_NUM, text[m.end():])[:n]
    return np.array([_f(v) for v in vals]).reshape(-1, 3) if len(vals) == n else None


def _log_block(text, natoms):
    """Rows 'index [Z] x y z' following the last header that mentions a non-adiabatic coupling."""
    heads = list(re.finditer(r"^[^\n]*non-?adiabatic\s+coupl[^\n]*$", text, re.M | re.I))
    for h in reversed(heads):
        rows, started = [], False
        for line in text[h.end():].splitlines()[1:]:
            s = line.strip()
            if not s or set(s) <= set("-= "):
                if started:
                    break
                continue
            vals = re.findall(_NUM, s)
            first = s.split()[0]
            if len(vals) >= 4 and re.fullmatch(r"\d+", first):
                rows.append([_f(v) for v in vals[-3:]])
                started = True
                if natoms and len(rows) == natoms:
                    break
            elif started:
                break
            elif not re.search(r"[A-Za-z]", s):
                continue
        if rows and (natoms is None or len(rows) == natoms):
            return np.array(rows)
    return None


def read_nac(path, natoms=None):
    """Cartesian NAC (natoms, 3) in bohr⁻¹ from a Gaussian log / fchk, an ORCA output or a plain table."""
    text = open(path, encoding="utf-8", errors="ignore").read()
    v = None
    if re.search(r"^Number of atoms\s+I\s+\d+", text, re.M):                     # formatted checkpoint
        v = _fchk_array(text, r"Non-?adiabatic coupl")
        if v is None:
            raise ValueError(f"{path}: the fchk file has no non-adiabatic coupling array (run TD(NAC) or a TD "
                             "frequency job, then formchk)")
    elif "CARTESIAN NON-ADIABATIC COUPLINGS" in text:
        from .tvcf import read_vector
        v = read_vector(path, natoms)
    elif "Gaussian" in text[:5000] or "Entering Link 1" in text:
        v = _log_block(text, natoms)
        if v is None:
            raise ValueError(f"{path}: no ground-to-excited-state non-adiabatic coupling found in the Gaussian log "
                             "(keyword TD(NAC), closed-shell singlets only)")
    else:
        from .tvcf import read_vector
        v = read_vector(path, natoms)
    if natoms and len(v) != natoms:
        raise ValueError(f"{path}: {len(v)} rows of NAC, but the molecule has {natoms} atoms")
    return v
