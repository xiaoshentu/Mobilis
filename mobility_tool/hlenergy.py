"""Mixed-level excitation energies: vibrations from DFT, energies from a higher-level method.

    E_adiab(X) = E_adiab^DFT(X) + [E_vert^HL(X) − E_vert^DFT(X)]          (both vertical energies at one geometry)

For higher triplets without their own DFT optimization: E_adiab(Tn) = E_adiab(T1) + [E_vert^HL(Tn) − E_vert^HL(T1)].

Readers: Gaussian TD (singlets / triplets / 50-50), ORCA TDDFT ("STATE n: E= … eV", singlet and triplet blocks),
ORCA STEOM-CCSD / DLPNO-STEOM-CCSD ("STEOM-CCSD RESULTS", "IROOT= n: … eV"; triplets with DoTriplet true), or a
table "S1 2.84" / "T1, 2.60" (any program, e.g. Turbomole SCS-CC2 or ADC(2)).
"""
import os
import re

STEOM_ROUTES = {
    "steom": "! STEOM-DLPNO-CCSD def2-TZVP AutoAux RIJCOSX TightSCF",
    "bt-steom": "! bt-PNO-STEOM-CCSD def2-TZVP AutoAux RIJCOSX TightSCF",
}


def _gaussian(text):
    from .photophys import parse_excitations
    st = parse_excitations(text)
    out = {"S": [], "T": []}
    for x in st:
        m = x["mult"].lower()
        out["T" if m.startswith("trip") else "S"].append(x["E_eV"])
    return out


def _orca(text):
    out = {"S": [], "T": []}
    lines = text.splitlines()
    steom = "STEOM-CCSD RESULTS" in text
    mult, active = "S", not steom
    found = {"S": {}, "T": {}}
    for line in lines:
        u = line.upper()
        header = ">" not in line and "DOTRIPLET" not in u and not u.strip().startswith(("IROOT", "STATE"))
        if steom and "STEOM-CCSD RESULTS" in u:
            active = True
            mult = "T" if "TRIPLET" in u else "S"
            continue
        # section headers are upper case ("EXCITED STATES (TRIPLETS)"); the credits mention "Triplet" in mixed case
        mm = re.search(r"Multiplicity\s+\.+\s+(singlet|triplet)", line, re.I)
        if header and ("TRIPLET" in line or (mm and mm.group(1).lower() == "triplet")):
            mult = "T"
        elif header and ("SINGLET" in line or (mm and mm.group(1).lower() == "singlet")):
            mult = "S"
        if steom:
            if active and re.match(r"\s*(EOM-CCSD|IP-EOM|EA-EOM|CIS)", line):
                active = False
        if not active:
            continue
        m = re.match(r"\s*IROOT=\s*(\d+):\s*[-\d.]+\s+au\s+([-\d.]+)\s+eV", line) or \
            re.match(r"\s*STATE\s+(\d+):\s+E=\s*[-\d.]+\s+au\s+([-\d.]+)\s+eV", line)
        if m:
            found[mult][int(m.group(1))] = float(m.group(2))
    for k in out:
        out[k] = [found[k][i] for i in sorted(found[k])]
    return out


def _table(text):
    out = {"S": {}, "T": {}}
    for line in text.splitlines():
        p = [x for x in re.split(r"[,\s;\t]+", line.strip()) if x]
        if len(p) >= 2:
            m = re.fullmatch(r"([STst])(\d+)", p[0])
            try:
                v = float(p[1])
            except ValueError:
                continue
            if m and int(m.group(2)) > 0:
                out[m.group(1).upper()][int(m.group(2))] = v
    return {k: [out[k][i] for i in sorted(out[k])] for k in out}


def read_states(path):
    """{'S': [E(S1), E(S2), …], 'T': [E(T1), …]} vertical excitation energies (eV)."""
    text = open(path, encoding="utf-8", errors="ignore").read()
    orca = "O   R   C   A" in text[:20000] or "IROOT=" in text or re.search(r"STATE\s+\d+:\s+E=", text)
    if orca:                                       # ORCA first: its outputs cite "Gaussian" and use "Excited State"
        st = _orca(text)
    elif "Excited State" in text and ("Gaussian" in text[:20000] or "Entering Link" in text):
        st = _gaussian(text)
    else:
        st = _table(text)
    if not st["S"] and not st["T"]:
        raise ValueError(f"{path}: no excitation energies found (Gaussian TD, ORCA TDDFT / STEOM, or a table 'S1 2.84')")
    return st


_ABS = re.compile(r"^\s*0-1\w*\s*->\s*(\d+)-(\d)\w*\s+([-\d.]+)\s+[-\d.]+\s+[-\d.]+\s+([-\d.Ee+]+)")
_ABS5 = re.compile(r"^\s*(\d+)\s+([\d.]+)\s+[\d.]+\s+([-\d.Ee+]+)\s+[-\d.]+\s+[-\d.]+\s+[-\d.]+\s+[-\d.]+\s*$")


def read_oscillators(path):
    """Oscillator strengths of the singlets from an ORCA output (TDDFT or (ST)EOM): {n: (E_eV, f)}.
    ORCA 6 prints '0-1A -> n-1A E ...'; for (ST)EOM the left–right table is used when present (the right-only one
    otherwise); ORCA 5 prints 'n  cm⁻¹  nm  fosc ...' (energies converted from cm⁻¹)."""
    text = open(path, encoding="utf-8", errors="ignore").read()
    k = text.rfind("SPECTRUM FOR LEFT-RIGHT TRANSITION MOMENTS")
    if k < 0:
        k = text.find("STEOM-CCSD RESULTS (SINGLETS)")
    k = max(k, 0)
    j = text.find("ABSORPTION SPECTRUM VIA TRANSITION ELECTRIC DIPOLE MOMENTS", k)
    if j < 0:
        return {}
    out = {}
    started = False
    for line in text[j:].splitlines()[1:]:
        m = _ABS.match(line)
        m5 = None if m else _ABS5.match(line)
        if m:
            started = True
            if m.group(2) == "1":
                out[int(m.group(1))] = (float(m.group(3)), float(m.group(4)))
        elif m5:
            started = True
            out[int(m5.group(1))] = (float(m5.group(2)) / 8065.54393734921, float(m5.group(3)))
        elif started and line.strip() and not line.strip().startswith("-"):
            break
        elif started and not line.strip():
            break
    return out


def composite(dft_vert, hl_vert, e_s1_dft, e_t1_dft, n_triplets=3):
    """Corrected adiabatic energies (eV above S0) from DFT adiabatic S1/T1 and the vertical energies of both levels at
    one geometry. Returns a dict with E_S1, E_T1, E_T2 … and the corrections."""
    d, h = read_states(dft_vert), read_states(hl_vert)
    if not d["S"] or not h["S"] or not d["T"] or not h["T"]:
        raise ValueError("both vertical calculations need singlets and triplets")
    cs = h["S"][0] - d["S"][0]
    ct = h["T"][0] - d["T"][0]
    out = {"E_S1": e_s1_dft + cs, "E_T1": e_t1_dft + ct, "corr_S1": cs, "corr_T1": ct,
           "dEST_DFT_vert": d["S"][0] - d["T"][0], "dEST_HL_vert": h["S"][0] - h["T"][0],
           "dEST_DFT_adiab": e_s1_dft - e_t1_dft}
    for n in range(2, n_triplets + 1):
        if len(h["T"]) >= n:
            out[f"E_T{n}"] = out["E_T1"] + h["T"][n - 1] - h["T"][0]
    out["dEST"] = out["E_S1"] - out["E_T1"]
    return out


def write_orca_input(fchk_or_xyz, path, method="steom", nroots=5, nproc=16, maxcore=4000, charge=0, mult=1,
                     solvent=None):
    """ORCA input for singlet and triplet excitation energies at the geometry of a fchk (or xyz) file."""
    if fchk_or_xyz.lower().endswith((".fchk", ".fch")):
        from .gaussian_io import read_fchk_hessian
        try:
            g = read_fchk_hessian(fchk_or_xyz)
            sym, X = g["symbols"], g["coords"]
        except ValueError:
            from .gaussian_io import read_geometry
            sym, X = read_geometry(fchk_or_xyz)
    else:
        lines = open(fchk_or_xyz).read().split("\n")
        nat = int(lines[0])
        sym = [l.split()[0] for l in lines[2:2 + nat]]
        X = [[float(v) for v in l.split()[1:4]] for l in lines[2:2 + nat]]
    if method not in STEOM_ROUTES:
        raise ValueError(f"method: {', '.join(STEOM_ROUTES)}")
    route = STEOM_ROUTES[method] + (f" CPCM({solvent})" if solvent else "")
    txt = [route, f"%maxcore {maxcore}", f"%pal nprocs {nproc} end",
           "%mdci", f"  nroots {nroots}", "  DoTriplet true", "end",
           f"* xyz {charge} {mult}"]
    txt += [f"  {s:<2s} {x:14.8f} {y:14.8f} {z:14.8f}" for s, (x, y, z) in zip(sym, X)]
    txt += ["*", ""]
    os.makedirs(os.path.dirname(os.path.abspath(path)), exist_ok=True)
    with open(path, "w", newline="\r\n") as fh:
        fh.write("\n".join(txt))
    return path
