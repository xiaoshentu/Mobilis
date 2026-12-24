# -*- coding: utf-8 -*-
"""Synthetic outputs for the multi-resonance TADF tools (layout of a double-hybrid TDA run; invented numbers)."""
H = 27.211386245988
HOMO = 20                                                      # 42 electrons


def _conf(conf):
    out = ""
    for (k, m), c in conf.items():
        out += f"   {HOMO + k:3d}a -> {HOMO + 1 + m:3d}a  :  {c * c:12.6f} (c= {c:11.8f})\n"
    return out


def dh_output(e0, singlets, triplets, functional="wB2GP-PLYP", header="(D)", name="x", plain=False):
    """States in the order of the TDA roots: (final eV, init eV, {(k, m): c}, (v_ext, v_int, v3) in hartree)."""
    def table(rows, first):
        if plain:
            t = "Contributions to the (D) correction(s) (in eV)\n\nSTATE  Final   Init.   Total   v(ext)   v(int)  v(3)    u\n" \
                "       omega   omega     (D)\n" + "-" * 77 + "\n"
            for k, (f, i, _, v) in enumerate(rows, first):
                w = [H * x for x in v]
                t += f"   {k}   {f:.3f}   {i:.3f}  {f - i:.3f}  " + "  ".join(f"{x:.3f}" for x in (*w, f - i - sum(w))) + "\n"
            return t + "\n(D)-timings\n Total measured time           ...  1234.567 sec\n\n"
        t = f"Contributions to the {header} correction(s) (in eV)\n\nSTATE  Final   Init.   Total   v(ext)   v(int)  " \
            "v(3)   Triples    u\n       omega   omega     (D)\n" + "-" * 88 + "\n"
        for k, (f, i, _, v) in enumerate(rows, first):
            u = (f - i) / H - sum(v)
            t += f"   {k}   {f:.3f}   {i:.3f}  {f - i:.3f}  " + "  ".join(f"{x:.4f}" for x in (*v, sum(v), u)) + "\n"
        return t + "\nUnscaled components T (XE+XI+V3) and U \n"

    def states(rows, first, mult):
        return "".join(f"STATE {first + k:2d}:  E=   {f / H:.6f} au      {f:.3f} eV    {f * 8065.54:.1f} cm**-1 "
                       f"<S**2> =   {'2' if mult == 3 else '0'}.000000 Mult {mult}\n{_conf(c)}\n"
                       for k, (f, _, c, _) in enumerate(rows))
    n = len(singlets)
    line = "-" * 36
    return ("                                 * O   R   C   A *\n"
            f"NAME = {name}.inp\n|  2> ! RIJCOSX {functional} def2-SVP def2/J def2-SVP/C TightSCF\n|  5> %tddft\n"
            f"|  9>   dcorr 1\n Number of Electrons    NEL             ....   {2 * (HOMO + 1)}\n"
            f"MP2 TOTAL ENERGY:    {e0:.9f} Eh\n"
            "----------------------\n(D) DOUBLES CORRECTION\n----------------------\n" + table(singlets, 0)
            + f"{line}\nTD-DFT/TDA EXCITED STATES (SINGLETS)\n{line}\n\n" + states(singlets, 1, 1)
            + "(D) DOUBLES CORRECTION (Triplets)\n----------------------\n" + table(triplets, n if plain else 0)
            + f"{line}\nTD-DFT/TDA EXCITED STATES (TRIPLETS)\n{line}\n\n" + states(triplets, n + 1, 3)
            + f"FINAL SINGLE POINT ENERGY     {e0 + 0.1:.12f}\n")


HL, H1, HL1 = {(0, 0): 0.93, (-1, 0): 0.2}, {(-1, 0): 0.85, (0, 1): 0.3}, {(0, 1): 0.88, (-1, 0): -0.25}
V_S, V_T = (0.0310, 0.0380, -0.0010), (0.0300, 0.0350, -0.0020)


def plain_pair():
    """S1 and T1 geometry of one molecule in the plain layout, TDA root 5 second lowest after (D)."""
    V = V_T
    s = [(3.10, 3.72, HL, V_S), (3.45, 4.08, H1, V_S)]
    a = [(3.05, 2.92, H1, V), (3.20, 3.00, HL1, V), (3.25, 3.04, {(-2, 0): 0.9}, V), (3.28, 3.07, {(0, 2): 0.9}, V),
         (3.08, 3.16, HL, V)]
    b = [(2.80, 2.70, H1, V), (3.15, 2.99, HL1, V), (3.22, 3.02, {(-2, 0): 0.9}, V), (3.33, 3.101, {(0, 2): 0.9}, V),
         (3.12, 3.119, HL, V)]                                  # (D) = 0.001 eV: the unit must come from the whole table
    return dh_output(-100.0, s, a, plain=True), dh_output(-99.988, [(3.15, 3.79, HL, V_S), (3.42, 4.10, H1, V_S)], b, plain=True)


def molecule(gap, swap=False, functional="wB2GP-PLYP", s1=2.85, t2=0.25):
    """{'S0','S1','T1'}: outputs. gap: vertical ΔE_ST at the S1 geometry / eV; swap: at the T1 geometry a local triplet
    (H−1→L) lies below the H→L triplet."""
    S = lambda e: [(e, e + 0.87, HL, V_S), (e + 0.35, e + 1.25, H1, V_S)]  # noqa: E731
    out = {"S0": dh_output(-100.0, S(s1 + 0.08), [(s1 + 0.08 - gap, s1 - gap + 0.15, HL, V_T),
                                                (s1 + t2, s1 + t2 + 0.1, H1, V_T), (s1 + 0.4, s1 + 0.5, HL1, V_T)], functional),
           "S1": dh_output(-99.9990, S(s1), [(s1 - gap, s1 - gap + 0.13, HL, V_T), (s1 - gap + t2, s1 - gap + t2 + 0.1, H1, V_T),
                                             (s1 + 0.4, s1 + 0.5, HL1, V_T)], functional)}
    a, b = s1 - gap - 0.02, s1 - gap + t2
    if swap:
        b = a - 0.15
    out["T1"] = dh_output(-99.9985, S(s1 - 0.02), [(a, a + 0.1, HL, V_T), (b, b + 0.1, H1, V_T), (s1 + 0.4, s1 + 0.5, HL1, V_T)],
                          functional)
    return out


def soc_output(socs, order=(HL, H1, HL1)):
    """SOC run of another functional: its triplets in the given order of characters, socs = cm⁻¹ of T1, T2, T3."""
    line = "-" * 36
    t = ("                                 * O   R   C   A *\n Number of Electrons    NEL             ....   "
         f"{2 * (HOMO + 1)}\n{line}\nTD-DFT/TDA EXCITED STATES (SINGLETS)\n{line}\nSTATE  1:  E=   0.123776 au      3.368 eV    "
         f"27165.6 cm**-1 <S**2> =   0.000000 Mult 1\n{_conf(HL)}\n{line}\nTD-DFT/TDA EXCITED STATES (TRIPLETS)\n{line}\n")
    for k, c in enumerate(order):
        e = 2.8 + 0.1 * k
        t += (f"STATE {k + 2:2d}:  E=   {e / H:.6f} au      {e:.3f} eV    {e * 8065.54:.1f} cm**-1 <S**2> =   2.000000 Mult 3\n"
              f"{_conf(c)}\n")
    d = "      " + "-" * 80 + "\n"
    t += (d + "                      CALCULATED SOCME BETWEEN TRIPLETS AND SINGLETS\n" + d
          + "           Root                          <T|HSO|S>  (Re, Im) cm-1\n"
            "         T      S             Z                     X                     Y\n" + d)
    for k, v in enumerate(socs, 1):
        t += f"         {k}      1    (   0.00 ,   {v:.2f} )    (   0.00 ,    0.00 )    (  -0.00 ,   -0.00 )\n"
    return t + "\nFINAL SINGLE POINT ENERGY     -99.0\n"


def optimization(steps, atoms, kind="td", converged=True, s2=2.02):
    """Optimization in the layout of the Gaussian program: steps = [[(E eV, {(k, m): c}), …] of every step]."""
    t = ""
    for k, st in enumerate(steps):
        t += (" " * 25 + "Standard orientation:\n " + "-" * 69 + "\n Center     Atomic      Atomic             Coordinates "
              "(Angstroms)\n Number     Number       Type             X           Y           Z\n " + "-" * 69 + "\n"
              + "".join(f"{i:7d}{z:11d}           0    {x:12.6f}{y:12.6f}{w:12.6f}\n" for i, (z, x, y, w) in enumerate(atoms, 1))
              + " " + "-" * 69 + f"\n {HOMO + 1} alpha electrons       {HOMO + 1} beta electrons\n"
              f" SCF Done:  E(RwB97XD) =  -100.{k}     A.U. after    9 cycles\n")
        if kind == "uks":
            t += f" S**2 before annihilation     {s2:.4f},   after     2.0001\n"
            continue
        t += " Excitation energies and oscillator strengths:\n\n"
        for n, (e, c) in enumerate(st, 1):
            t += (f" Excited State{n:4d}:      Triplet-A      {e:.4f} eV  {1239.84 / e:.2f} nm  f=0.0000  <S**2>=2.000\n"
                  + "".join(f"     {HOMO + 1 + a:4d} ->{HOMO + 2 + b:3d}        {v:8.5f}\n" for (a, b), v in c.items()))
            if n == 1:
                t += " This state for optimization and/or second-order correction.\n"
            t += "\n"
    return t + (" Optimization completed.\n    -- Stationary point found.\n" if converged else "") + " Normal termination\n"


def ion_output(spins, atoms):
    """atoms: [(symbol, x, y, z)]."""
    line = "-" * 33
    t = (f"                                 * O   R   C   A *\n{line}\nCARTESIAN COORDINATES (ANGSTROEM)\n{line}\n"
         + "".join(f"  {s:3s}{x:12.6f}{y:12.6f}{z:12.6f}\n" for s, x, y, z in atoms) + "\n Multiplicity           Mult            "
         "....    2\n")
    for nm in ("MULLIKEN", "LOEWDIN"):
        t += f"{line}\n{nm} ATOMIC CHARGES AND SPIN POPULATIONS\n{line}\n"
        t += "".join(f" {i:3d} {a[0]:2s}:{0.01:12.6f}{s:12.6f}\n" for i, (a, s) in enumerate(zip(atoms, spins))) + "\n"
    return t


def ring(cx, r=1.40, y=0.0, el="C"):
    import math
    return [(el, cx + r * math.cos(math.pi * k / 3), y + r * math.sin(math.pi * k / 3), 0.0) for k in range(6)]
