# -*- coding: utf-8 -*-
"""v2.11.1: fixes found with real ORCA 6.1 outputs (double-hybrid TDA with dcorr, DOSOC). Only the new parts are
tested, with synthetic files in the layout of ORCA 6.1:
- triplet roots are numbered after the singlets (STATE 6… for nroots 5) → T1…;
- the table 'Contributions to the SCS/SOS-CIS(D) correction(s)' (STATE from 0, Final, Init., Total) is read; the state
  list already holds the corrected energies in the order of the TDA roots, and the states are relabelled by energy;
- 'FINAL SINGLE POINT ENERGY' of a TD-DFT run is the energy of root 1: the ground state is E(SCF), and for a double
  hybrid MP2 TOTAL ENERGY (E(SCF) + scaled MP2 term); a DOSOC run keeps FINAL (ground state with dispersion);
- SOC values close to the print resolution (two decimals) are flagged; dh-energies uses the MP2 ground state."""
import json
import os
import subprocess
import sys
import tempfile

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
sys.path.insert(0, ROOT)
os.environ.setdefault("MOBILIS_LANG", "en")
from mobility_tool import orcaio as O  # noqa: E402
from mobility_tool import dhenergies as DH  # noqa: E402

D = tempfile.mkdtemp()
H = O.HARTREE_EV


def _w(name, text):
    p = os.path.join(D, name)
    with open(p, "w", encoding="utf-8") as fh:
        fh.write(text)
    return p


def dh_output(e_scf, mp2_corr, singlets, triplets):
    """singlets / triplets: [(final eV, init eV)] in the order of the TDA roots."""
    def table(rows):
        return ("Contributions to the SCS/SOS-CIS(D) correction(s) (in eV)\n\n"
                "STATE  Final   Init.   Total   v(ext)   v(int)  v(3)   Triples    u\n"
                "       omega   omega     (D)                                       \n" + "-" * 88 + "\n"
                + "".join(f"   {k}   {f:.3f}   {i:.3f}  {f - i:.3f}  0.0310  0.0380  -0.0010  0.0680  -0.1000\n"
                          for k, (f, i) in enumerate(rows))
                + "\nUnscaled components T (XE+XI+V3) and U \n")

    def states(rows, first, mult):
        return "".join(f"STATE {first + k:2d}:  E=   {f / H:.6f} au      {f:.3f} eV    {f * 8065.54:.1f} cm**-1 "
                       f"<S**2> =   {'2' if mult == 3 else '0'}.000000 Mult {mult}\n   10a -> 11a  :     0.900000 "
                       f"(c= -0.94868330)\n\n" for k, (f, i) in enumerate(rows))
    n = len(singlets)
    return ("                                 * O   R   C   A *\n"
            "|  2> ! RIJCOSX SOS-wPBEPP86 def2-SVP def2/J def2-SVP/C TightSCF\n|  5> %tddft\n|  9>   dcorr 1\n"
            f" RI-MP2 CORRELATION ENERGY:     {mp2_corr:.9f} Eh\n"
            f"MP2 TOTAL ENERGY:    {e_scf + mp2_corr:.9f} Eh\n"
            "----------------------\nSCS DOUBLES CORRECTION\n----------------------\n" + table(singlets)
            + "------------------------------------\nTD-DFT/TDA EXCITED STATES (SINGLETS)\n"
              "------------------------------------\n\n" + states(singlets, 1, 1)
            + "SCS DOUBLES CORRECTION (Triplets)\n----------------------\n" + table(triplets)
            + "------------------------------------\nTD-DFT/TDA EXCITED STATES (TRIPLETS)\n"
              "------------------------------------\n\n" + states(triplets, n + 1, 3)
            + "-----------------------\nCIS/TD-DFT TOTAL ENERGY\n-----------------------\n\n"
            f"    E(SCF)  =  {e_scf:.9f} Eh\n    DE(CIS) =      {singlets[0][0] / H:.9f} Eh (Root  1)\n"
            "    ----------------------------- ---------\n"
            f"    E(tot)  =  {e_scf + singlets[0][0] / H:.9f} Eh\n\n"
            f"FINAL SINGLE POINT ENERGY     {e_scf + singlets[0][0] / H:.12f}\n")


def test_dh_read():
    S = [(2.700, 3.600), (3.050, 3.950), (3.400, 4.250)]
    T = [(2.760, 2.790), (2.950, 2.965), (2.880, 2.920), (2.820, 2.820)]
    p = _w("s0.out", dh_output(-1500.100000000, -3.500000000, S, T))
    r = O.read_excited(p)
    assert r["corrected"] and r["double_hybrid"]
    assert [x["n"] for x in r["T"]] == [1, 2, 3, 4] and [x["root"] for x in r["T"]] == [1, 4, 3, 2]
    assert [round(e, 3) for e in r["E_T"]] == [2.760, 2.820, 2.880, 2.950], r["E_T"]
    assert [round(x["E_TDA_eV"], 3) for x in r["S"]] == [3.600, 3.950, 4.250]
    assert abs(r["E0_Eh"] - (-1500.100000000 - 3.500000000)) < 1e-8, r["E0_Eh"]
    assert "MP2 TOTAL" in r["E0_note"]
    assert any("relabelled" in w for w in r["warnings"]) and not any("no (D)" in w for w in r["warnings"])
    print("double-hybrid read ok")


def test_dh_energies():
    pts = {}
    data = {"S0": (-1500.100000000, -3.500000000, 2.700, 2.760),
            "S1": (-1500.097000000, -3.502000000, 2.620, 2.600),
            "T1": (-1500.095000000, -3.501900000, 2.600, 2.605)}
    for g, (e, c, s1, t1) in data.items():
        p = _w(f"{g}.out", dh_output(e, c, [(s1, s1 + 0.9), (s1 + 0.3, s1 + 1.2)], [(t1, t1 + 0.03), (t1 + 0.25, t1 + 0.3)]))
        pts[g] = DH.read_point(p)
    r = DH.combine(pts, n_triplets=2)
    e0 = {g: (v[0] + v[1]) for g, v in data.items()}
    exp_s1 = min((e0[g] - e0["S0"]) * H + data[g][2] for g in ("S1", "T1"))
    exp_t1 = min((e0[g] - e0["S0"]) * H + data[g][3] for g in ("S1", "T1"))
    assert abs(r["E_S1"] - exp_s1) < 2e-5 and abs(r["E_T1"] - exp_t1) < 2e-5, (r["E_S1"], exp_s1, r["E_T1"], exp_t1)
    assert r["E_from"]["T1"] == "S1"
    print("dh-energies (MP2 ground state) ok", round(r["E_S1"], 4), round(r["E_T1"], 4))


SOC = """                                 * O   R   C   A *
------------------------------------
TD-DFT/TDA EXCITED STATES (SINGLETS)
------------------------------------
STATE  1:  E=   0.123776 au      3.368 eV    27165.6 cm**-1 <S**2> =   0.000000 Mult 1
   10a ->  11a  :     0.980000 (c= -0.98994949)

------------------------------------
TD-DFT/TDA EXCITED STATES (TRIPLETS)
------------------------------------
STATE  2:  E=   0.102898 au      2.800 eV    22583.5 cm**-1 <S**2> =   2.000000 Mult 3
    10a ->  11a  :     0.990000 (c=  0.99498744)
STATE  3:  E=   0.107271 au      2.919 eV    23543.3 cm**-1 <S**2> =   2.000000 Mult 3
     9a ->  11a  :     0.960000 (c=  0.97979590)

      --------------------------------------------------------------------------------
                      CALCULATED SOCME BETWEEN TRIPLETS AND SINGLETS
      --------------------------------------------------------------------------------
           Root                          <T|HSO|S>  (Re, Im) cm-1
         T      S             Z                     X                     Y
      --------------------------------------------------------------------------------
         1      0    (   0.00 ,   -0.00 )    (   0.00 ,    0.25 )    (  -0.00 ,   -0.00 )
         1      1    (   0.00 ,   -0.00 )    (   0.00 ,    0.00 )    (  -0.00 ,    0.00 )
         2      1    (   0.00 ,   -0.01 )    (   0.00 ,   -0.02 )    (  -0.00 ,   -0.00 )

SOC stabilization of the ground state:  -0.0001 cm-1
---------------------------
SOC CIS/TD-DFT TOTAL ENERGY
---------------------------

    E(SCF)        =  -1600.020000000 Eh
    E(SOC CIS)    =      0.102890000 Eh (SOC Root  1)
    ----------------------------- ---------
    E(tot)        =  -1599.917110000 Eh

FINAL SINGLE POINT ENERGY     -1600.001000000000
"""


def test_soc():
    p = _w("soc.out", SOC)
    r = O.read_excited(p)
    assert [x["n"] for x in r["T"]] == [1, 2] and [x["n_orca"] for x in r["T"]] == [2, 3]
    assert abs(r["E0_Eh"] + 1600.001000000000) < 1e-9          # FINAL kept: ground state with dispersion
    t = O.read_soc_full(p)
    assert t[("S1", "T1")]["rss"] == 0 and t[("S1", "T1")]["resolution"] == 0.01
    flags = {(s, tt): (ub, rel) for s, tt, v, ub, rel in O.soc_precision(t)}
    assert ("S1", "T1") in flags and flags[("S1", "T1")][1] is None and ("S1", "T2") in flags
    assert ("S0", "T1") not in flags
    out = subprocess.run([sys.executable, "-m", "mobility_tool", "orca-soc", p, "--out", os.path.join(D, "s.csv")],
                         capture_output=True, text=True, env=dict(os.environ, PYTHONPATH=ROOT, MOBILIS_LANG="en"))
    assert out.returncode == 0 and "printed as 0" in out.stdout, out.stdout + out.stderr
    print("soc ok")


if __name__ == "__main__":
    test_dh_read()
    test_dh_energies()
    test_soc()
    print("test_v171 ok")
