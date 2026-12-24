"""SOC / NAC readers and multistate (T2, T3) TADF kinetics (v1.33.0): PySOC table and CSV, ORCA SOCME block,
plain table; Gaussian log / fchk, ORCA and plain NAC; multistate kinetics against the S1/T1 solution; the
experimental two-state extraction against the published N[B-N-B]N-2B/4B values; higher triplets on the T1 surface
(no coupling → no change, fast T–T conversion → pre-equilibrium); CLI."""
import json
import os
import subprocess
import sys
import tempfile

import numpy as np

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, ROOT)

# child processes: UTF-8 output and English messages unless a test asks for Chinese (Windows, GUI language)
os.environ["PYTHONIOENCODING"] = "utf-8"  # _WINENV
os.environ.setdefault("MOBILIS_LANG", "en")
from mobility_tool import socnac, tvcf  # noqa: E402

DEMO = os.path.join(ROOT, "examples", "tvcf_demo")

PYSOC = """ Singlet    Triplet     RSS (cm-1)    +1 (cm-1)    0 (cm-1)    -1 (cm-1)
   S0         T1           0.4100      0.2899      0.0000      0.2899
   S1         T1           0.8000      0.5657      0.0000      0.5657
   S1         T2           1.9000      1.3435      0.0001      1.3435
   S1         T3           0.3000      0.2121      0.0000      0.2121
"""
PYSOC_CSV = "S0,T1,0.41,0.2899,0.0,0.2899\nS1,T1,0.8,0.5657,0.0,0.5657\nS1,T2,1.9,1.3435,0.0001,1.3435\n"
ORCA = """
      --------------------------------------------------------------------------------
                         CALCULATED SOCME BETWEEN TRIPLETS AND SINGLETS
      --------------------------------------------------------------------------------
           Root                          <T|HSO|S>  (Re, Im) cm-1
         T      S           Z                     X                     Y
      --------------------------------------------------------------------------------
         1      0    (   0.00 ,    0.30)    (  -0.00 ,    0.40)    (   0.00 ,    0.00)
         1      1    (   0.00 ,    0.00)    (   0.60 ,    0.00)    (   0.00 ,   -0.80)
         2      1    (   1.20 ,    0.00)    (   0.00 ,    0.00)    (   0.00 ,    0.50)

 SOC stabilization of the ground state: -0.000 cm-1
"""


def write(d, name, text):
    p = os.path.join(d, name)
    with open(p, "w", encoding="utf-8") as fh:
        fh.write(text)
    return p


def test_soc(d):
    for name, text in (("pysoc.out", PYSOC), ("pysoc.csv", PYSOC_CSV)):
        t = socnac.read_soc(write(d, name, text))
        assert abs(socnac.soc_value(t, "S1", "T2") - 1.9) < 1e-12 and abs(socnac.soc_value(t, "S0", "T1") - 0.41) < 1e-12
    t = socnac.read_soc(write(d, "orca.out", ORCA))
    assert abs(socnac.soc_value(t, "S0", "T1") - 0.5) < 1e-12
    assert abs(socnac.soc_value(t, "S1", "T1") - 1.0) < 1e-12
    assert abs(socnac.soc_value(t, "S1", "T2") - 1.3) < 1e-12
    t = socnac.read_soc(write(d, "plain.csv", "singlet,triplet,soc\nS1,T1,0.8\nT2,S1,1.9\n"))
    assert socnac.soc_value(t, "s1", "t2") == 1.9 and socnac.soc_value(t, "S1", "T3") is None
    try:
        socnac.read_soc(write(d, "empty.txt", "nothing here\n"))
        raise AssertionError("no error")
    except ValueError:
        pass
    print("SOC readers: PySOC table/CSV, ORCA SOCME (RSS of 6 components), plain table")


def test_nac(d):
    v = np.loadtxt(os.path.join(DEMO, "nac.txt"))
    n = len(v)
    log = " Entering Link 1 = C:\\G16W\\l1.exe\n Gaussian 16:  ES64W-G16RevC.01\n" \
          " ... excited states ...\n  Ground to excited state non-adiabatic coupling (au):\n" \
          " -------------------------------------------\n Center  Atomic        Forces (Hartrees/Bohr)\n" \
          " Number  Number          X              Y              Z\n -------------------------------------------\n" + \
          "".join(f" {i + 1:6d} {6:8d} {x:15.9f}{y:15.9f}{z:15.9f}\n" for i, (x, y, z) in enumerate(v)) + \
          " -------------------------------------------\n Normal termination of Gaussian 16\n"
    a = socnac.read_nac(write(d, "nac.log", log), n)
    assert np.abs(a - v).max() < 1e-8
    vals = v.ravel()
    fchk = f"title\nFreq      RTD-B3LYP\nNumber of atoms                            I               {n}\n" + \
        f"Nonadiabatic coupling                      R   N=          {3 * n}\n" + \
        "".join(f"{x:16.8E}" + ("\n" if (i + 1) % 5 == 0 else "") for i, x in enumerate(vals)) + "\n" + \
        "Other array                                R   N=           2\n  1.0E+00  2.0E+00\n"
    b = socnac.read_nac(write(d, "nac.fchk", fchk), n)
    assert np.abs(b - v).max() < 1e-7
    c = socnac.read_nac(os.path.join(DEMO, "nac.txt"), n)
    assert np.abs(c - v).max() < 1e-15
    try:
        socnac.read_nac(write(d, "nac_bad.fchk", "t\nNumber of atoms   I   3\nX  R   N= 3\n 1 2 3\n"), 3)
        raise AssertionError("no error")
    except ValueError as e:
        assert "fchk" in str(e)
    print(f"NAC readers: Gaussian log and fchk, plain table ({n} atoms)")


def test_kinetics():
    k = dict(k_rS=1.4e8, k_icS=2e6, k_isc=2.3e8, k_risc=1.0e5, k_rT=10.0, k_nrT=1e3)
    a = tvcf.tadf_kinetics(**k)
    m = tvcf.multistate_kinetics(["S1", "T1"], {("S1", "S0"): k["k_rS"] + k["k_icS"], ("S1", "T1"): k["k_isc"],
                                                ("T1", "S1"): k["k_risc"], ("T1", "S0"): k["k_rT"] + k["k_nrT"]},
                                 k["k_rS"], k_p={"T1": k["k_rT"]})
    for key in ("tau_prompt_s", "tau_delayed_s", "PLQY_total"):
        assert abs(m[key] / a[key] - 1) < 1e-9, (key, m[key], a[key])
    assert abs(m["PLQY_prompt"] / a["PLQY_prompt"] - 1) < 1e-3 and abs(m["PLQY_delayed"] / a["PLQY_delayed"] - 1) < 2e-3
    assert m["RISC_share"] == {"T1": 1.0}
    # experimental extraction recovers the input of an ideal two-state emitter (no non-radiative S1 decay)
    m2 = tvcf.multistate_kinetics(["S1", "T1"], {("S1", "S0"): 1.4e8, ("S1", "T1"): 2.3e8, ("T1", "S1"): 1.0e5},
                                  1.4e8)
    ap = tvcf.apparent_rates(m2["tau_prompt_s"], m2["tau_delayed_s"], m2["PLQY_prompt"], m2["PLQY_delayed"])
    assert abs(ap["k_r_app"] / 1.4e8 - 1) < 2e-3 and abs(ap["k_RISC_app"] / 1.0e5 - 1) < 3e-3, ap
    # the published rates of N[B-N-B]N-2B and -4B (toluene; Table 1 of Nat. Commun. 2026) from τ and Φ
    for tp, td, phi, phip, kr, krisc in ((2.67e-9, 24.2e-6, 0.98, 0.39, 1.46e8, 1.02e5),
                                         (3.86e-9, 15.6e-6, 0.99, 0.41, 1.06e8, 1.54e5)):
        ap = tvcf.apparent_rates(tp, td, phip, phi - phip)
        assert abs(ap["k_r_app"] / kr - 1) < 0.01 and abs(ap["k_RISC_app"] / krisc - 1) < 0.01, ap
    print("multistate kinetics = S1/T1 solution; extraction reproduces k_r and k_RISC of N[B-N-B]N-2B/4B")


def test_emitter():
    f = [os.path.join(DEMO, x) for x in ("s0.fchk", "s1.fchk", "t1.fchk")]
    base = tvcf.Emitter(*f, soc=0.8, fosc=0.02, soc_t1s0=0.3)
    r0 = base.rates(300.0)
    e_t1 = base.e_t1
    off = tvcf.Emitter(*f, soc=0.8, fosc=0.02, soc_t1s0=0.3, triplets=[{"name": "T2", "e": e_t1 + 0.15, "soc": 0.0}])
    r1 = off.rates(300.0)
    ms = r1["multistate"]
    assert abs(r1["k_RISC"] / r0["k_RISC"] - 1) < 1e-12 and r1["k_RISC_T2S1"] == 0.0
    # the triplet population is shared with T2 by its Boltzmann weight, which slows the delayed fluorescence by it
    w = np.exp(-0.15 / (tvcf.KB_EV * 300.0))
    assert abs(ms["tau_delayed_s"] / r0["tau_delayed_s"] - (1 + w)) < 2e-3 and ms["RISC_share"]["T1"] > 0.999
    gap = base.e_s1 - e_t1
    on = tvcf.Emitter(*f, soc=0.8, fosc=0.02, soc_t1s0=0.3, k_tt=1e13,
                      triplets=[{"name": "T2", "e": e_t1 + 0.6 * gap, "soc": 3.0}])
    r2 = on.rates(300.0)
    m2 = r2["multistate"]
    # fast T–T conversion: the T2 share of the RISC flux is its Boltzmann-weighted share of the rates
    w2 = np.exp(-0.6 * gap / (tvcf.KB_EV * 300.0))
    share = w2 * r2["k_RISC_T2S1"] / (r2["k_RISC"] + w2 * r2["k_RISC_T2S1"])
    assert r2["k_RISC_T2S1"] > r2["k_RISC"] and abs(m2["RISC_share"]["T2"] - share) < 0.02, (m2["RISC_share"], share)
    assert abs(m2["k_RISC_app"] / m2["k_RISC_eq"] - 1) < 0.05, (m2["k_RISC_app"], m2["k_RISC_eq"])
    assert m2["tau_delayed_s"] < r0["tau_delayed_s"]
    slow = tvcf.Emitter(*f, soc=0.8, fosc=0.02, soc_t1s0=0.3, k_tt=1e3,
                        triplets=[{"name": "T2", "e": e_t1 + 0.6 * gap, "soc": 3.0}]).rates(300.0)["multistate"]
    assert slow["RISC_share"]["T2"] < m2["RISC_share"]["T2"]
    nac = tvcf.Emitter(*f, soc=0.8, fosc=0.02, nac=os.path.join(DEMO, "nac.txt")).rates(300.0)
    assert nac["k_IC_S1"] > 0
    print(f"T2 on the T1 surface: no SOC → unchanged; SOC 3 cm⁻¹ at 60% of ΔE_ST → T2 carries "
          f"{100 * m2['RISC_share']['T2']:.0f}% of RISC, k_RISC(app) {m2['k_RISC_app']:.2e} ≈ "
          f"pre-equilibrium {m2['k_RISC_eq']:.2e} s⁻¹; slow T–T conversion lowers the T2 share to "
          f"{100 * slow['RISC_share']['T2']:.0f}%")
    return base


def test_cli(d, base):
    soc = write(d, "soc.csv", "S0,T1,0.3,0.2,0.0,0.2\nS1,T1,0.8,0.5,0.0,0.5\nS1,T2,3.0,2.1,0.0,2.1\n")
    out = os.path.join(d, "tadf.json")
    e_t2 = base.e_t1 + 0.6 * (base.e_s1 - base.e_t1)
    cmd = [sys.executable, "-m", "mobility_tool", "tadf", "--s0", os.path.join(DEMO, "s0.fchk"),
           "--s1", os.path.join(DEMO, "s1.fchk"), "--t1", os.path.join(DEMO, "t1.fchk"), "--fosc", "0.02",
           "--soc-file", soc, "--e-t2", f"{e_t2:.6f}", "--k-tt", "1e13", "--temps", "300", "--out", out]
    r = subprocess.run(cmd, cwd=ROOT, capture_output=True, text=True, encoding="utf-8", errors="replace", timeout=900,
                       env=dict(os.environ, MOBILIS_LANG="zh"))
    print(r.stdout[-900:])
    assert r.returncode == 0, r.stderr[-2000:]
    js = json.load(open(out, encoding="utf-8"))
    assert js["SOC_cm-1"] == 0.8 and js["SOC_T1S0_cm-1"] == 0.3
    ms = js["results"][0]["multistate"]
    assert ms["RISC_share"]["T2"] > 0.1 and "k_RISC_app" in ms
    assert "RISC" in r.stdout and "T2" in r.stdout
    r = subprocess.run(cmd[:cmd.index("--soc-file")] + ["--temps", "300"], cwd=ROOT, capture_output=True, text=True, encoding="utf-8", errors="replace",
                       timeout=300)
    assert r.returncode != 0 and "SOC" in (r.stdout + r.stderr)
    print("CLI: tadf --soc-file (PySOC CSV) --e-t2 --k-tt")


def main():
    d = tempfile.mkdtemp()
    test_soc(d)
    test_nac(d)
    test_kinetics()
    base = test_emitter()
    test_cli(d, base)
    print("test_v56 passed")


if __name__ == "__main__":
    main()
