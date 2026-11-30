"""Mixed-level excitation energies (v1.34.0): readers for Gaussian TD, ORCA TDDFT, ORCA STEOM and tables; the
composite scheme; ORCA input; CLI hl-energies → tadf --energies."""
import json
import os
import subprocess
import sys
import tempfile

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, ROOT)

# child processes: UTF-8 output and English messages unless a test asks for Chinese (Windows, GUI language)
os.environ["PYTHONIOENCODING"] = "utf-8"  # _WINENV
os.environ.setdefault("MOBILIS_LANG", "en")
from mobility_tool import hlenergy  # noqa: E402

DEMO = os.path.join(ROOT, "examples", "tvcf_demo")
F = [os.path.join(DEMO, x) for x in ("s0.fchk", "s1.fchk", "t1.fchk")]

G16 = """ Entering Link 1 = C:\\G16W\\l1.exe
 Gaussian 16
 Excited State   1:      Triplet-A      2.5916 eV  478.40 nm  f=0.0000  <S**2>=2.000
 Excited State   2:      Triplet-A      2.6613 eV  465.88 nm  f=0.0000  <S**2>=2.000
 Excited State   3:      Triplet-A      2.8151 eV  440.43 nm  f=0.0000  <S**2>=2.000
 Excited State   4:      Singlet-A      2.8858 eV  429.64 nm  f=0.6410  <S**2>=0.000
 Excited State   5:      Singlet-A      3.1000 eV  399.95 nm  f=0.0100  <S**2>=0.000
"""
ORCA_TD = """                                 * O   R   C   A *
|  5> %tddft nroots 3 triplets true end
---------------------------------
TD-DFT/TDA EXCITED STATES (SINGLETS)
---------------------------------
STATE  1:  E=   0.104000 au      2.830 eV    22825.4 cm**-1 <S**2> =   0.000000
STATE  2:  E=   0.120000 au      3.265 eV    26336.9 cm**-1 <S**2> =   0.000000
---------------------------------
TD-DFT/TDA EXCITED STATES (TRIPLETS)
---------------------------------
STATE  1:  E=   0.097000 au      2.640 eV    21289.0 cm**-1 <S**2> =   2.000000
STATE  2:  E=   0.099000 au      2.694 eV    21728.0 cm**-1 <S**2> =   2.000000
"""
ORCA_STEOM = """                                 * O   R   C   A *
|  3> %mdci
|  4>   nroots 3
|  5>   DoTriplet true
|  6> end
EOM-CCSD RESULTS
IROOT=  1:  0.300000 au     8.163 eV   65842.0 cm**-1
STEOM-CCSD RESULTS
IROOT=  1:  0.102000 au     2.776 eV   22386.0 cm**-1
IROOT=  2:  0.118000 au     3.211 eV   25898.0 cm**-1
STEOM-CCSD RESULTS (TRIPLETS)
IROOT=  1:  0.097500 au     2.653 eV   21398.6 cm**-1
IROOT=  2:  0.100500 au     2.735 eV   22057.0 cm**-1
IROOT=  3:  0.103000 au     2.803 eV   22605.6 cm**-1
"""


def w(d, name, text):
    p = os.path.join(d, name)
    open(p, "w").write(text)
    return p


def main():
    d = tempfile.mkdtemp()
    g = hlenergy.read_states(w(d, "td.log", G16))
    assert g["S"] == [2.8858, 3.1] and g["T"] == [2.5916, 2.6613, 2.8151]
    o = hlenergy.read_states(w(d, "td_orca.out", ORCA_TD))
    assert o["S"] == [2.830, 3.265] and o["T"] == [2.640, 2.694]
    st = hlenergy.read_states(w(d, "steom.out", ORCA_STEOM))
    assert st["S"] == [2.776, 3.211] and st["T"] == [2.653, 2.735, 2.803], st
    t = hlenergy.read_states(w(d, "cc2.txt", "state E/eV\nS1 2.70\nT1 2.58\nT2, 2.66\n"))
    assert t["S"] == [2.70] and t["T"] == [2.58, 2.66]
    r = hlenergy.composite(os.path.join(d, "td.log"), os.path.join(d, "steom.out"), 2.75, 2.45)
    assert abs(r["E_S1"] - (2.75 + 2.776 - 2.8858)) < 1e-12 and abs(r["E_T1"] - (2.45 + 2.653 - 2.5916)) < 1e-12
    assert abs(r["E_T2"] - (r["E_T1"] + 2.735 - 2.653)) < 1e-12 and abs(r["dEST"] - (r["E_S1"] - r["E_T1"])) < 1e-12
    print(f"readers: Gaussian TD, ORCA TDDFT, ORCA STEOM (EOM block ignored), table; composite ΔE_ST "
          f"{1000 * r['dEST_DFT_adiab']:.0f} → {1000 * r['dEST']:.0f} meV")
    inp = hlenergy.write_orca_input(F[0], os.path.join(d, "steom.inp"))
    txt = open(inp).read()
    assert "STEOM-DLPNO-CCSD" in txt and "DoTriplet true" in txt and txt.count("\n") > 15
    out = os.path.join(d, "en.json")
    env = dict(os.environ, MOBILIS_LANG="zh")
    p = subprocess.run([sys.executable, "-m", "mobility_tool", "hl-energies", "--dft-vert", os.path.join(d, "td.log"),
                        "--hl-vert", os.path.join(d, "steom.out"), "--s0", F[0], "--s1", F[1], "--t1", F[2],
                        "--out", out], cwd=ROOT, capture_output=True, text=True, encoding="utf-8", errors="replace", timeout=300, env=env)
    assert p.returncode == 0, p.stderr[-2000:]
    en = json.load(open(out))
    p = subprocess.run([sys.executable, "-m", "mobility_tool", "tadf", "--s0", F[0], "--s1", F[1], "--t1", F[2],
                        "--fosc", "0.02", "--soc", "0.8", "--soc-t2", "1.0", "--energies", out, "--temps", "300",
                        "--out", os.path.join(d, "t.json")], cwd=ROOT, capture_output=True, text=True, encoding="utf-8", errors="replace", timeout=600,
                       env=env)
    assert p.returncode == 0, p.stderr[-2000:]
    js = json.load(open(os.path.join(d, "t.json")))
    assert abs(js["E_S1_eV"] - en["E_S1"]) < 1e-12 and abs(js["E_T2_eV"] - en["E_T2"]) < 1e-12
    print("CLI: hl-gen input, hl-energies → tadf --energies (S1, T1, T2 used)")
    print("test_v59 passed")


if __name__ == "__main__":
    main()
