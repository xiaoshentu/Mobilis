"""v1.42.0: job status (states, error reasons, imaginary frequencies, next steps, merging two computers), ORCA 6
parsers on real outputs (cclib excerpts), emitter-report (exp and STEOM modes, uncertainty intervals)."""
import json
import os
import shutil
import subprocess
import sys
import tempfile
import time

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, ROOT)

# child processes: UTF-8 output and English messages unless a test asks for Chinese (Windows, GUI language)
os.environ["PYTHONIOENCODING"] = "utf-8"  # _WINENV
os.environ.setdefault("MOBILIS_LANG", "en")
from mobility_tool import emitreport as ER  # noqa: E402
from mobility_tool import hlenergy as HL  # noqa: E402
from mobility_tool import jobstatus as JS  # noqa: E402
from mobility_tool import socnac as SN  # noqa: E402

DEMO = os.path.join(ROOT, "examples", "tvcf_demo")
DATA = os.path.join(ROOT, "tests", "data")


def cli(*args):
    r = subprocess.run([sys.executable, "-m", "mobility_tool", *args], cwd=ROOT, capture_output=True, text=True,
                       encoding="utf-8", errors="replace")
    assert r.returncode == 0, r.stdout + r.stderr
    return r.stdout


def gjf(path, route):
    with open(path, "w", newline="\r\n") as fh:
        fh.write(f"%chk={os.path.basename(path)[:-4]}.chk\n{route}\n\ntitle\n\n0 1\n C 0 0 0\n\n")


FREQ = (" Harmonic frequencies (cm**-1), IR intensities (KM/Mole)\n"
        "                      1                      2                      3\n"
        " Frequencies --    {0}                {1}                {2}\n - Thermochemistry -\n")
END = " Elapsed time:       0 days  2 hours 30 minutes  0.0 seconds.\n Normal termination of Gaussian 16 at x.\n"


def g_out(path, kind):
    t = " Entering Gaussian System\n"
    if kind == "done":
        t += " Step number  12 out of a maximum of 300\n" + END + FREQ.format(25.1, 30.2, 51.0) + END
    elif kind == "imag":
        t += END + FREQ.format(-35.4, 30.2, 51.0) + END
    elif kind == "mem":
        t += " galloc:  could not allocate memory.\n Error termination via Lnk1e in /g16/l1.exe at x.\n"
    elif kind == "l9999":
        t += " Step number 300 out of a maximum of 300\n Error termination via Lnk1e in /g16/l9999.exe at x.\n"
    elif kind == "partial":
        t += " Step number   7 out of a maximum of 300\n"
    open(path, "w").write(t)


def orca_out(path, kind, body=""):
    t = "                                 * O   R   C   A *\n" + body
    if kind == "done":
        t += "\n                             ****ORCA TERMINATED NORMALLY****\nTOTAL RUN TIME: 0 days 3 hours 0 " \
             "minutes 0 seconds 0 msec\n"
    elif kind == "scf":
        t += "\n   SCF NOT CONVERGED AFTER 125 CYCLES\nORCA finished by error termination in SCF\n"
    open(path, "w").write(t)


TD06 = """ Entering Gaussian System, Link 0=g16
 Excited State   1:      Triplet-A      2.2000 eV  563.57 nm  f=0.0000  <S**2>=2.000
 Excited State   2:      Singlet-A      2.6000 eV  476.86 nm  f=0.2000  <S**2>=0.000
 Excited State   3:      Triplet-A      2.7000 eV  459.20 nm  f=0.0000  <S**2>=2.000
 Excited State   4:      Triplet-A      2.9000 eV  427.53 nm  f=0.0000  <S**2>=2.000
 Excited State   5:      Singlet-A      3.1000 eV  399.95 nm  f=0.0100  <S**2>=0.000
 Normal termination of Gaussian 16 at x.
"""
STEOM = """
STEOM-CCSD RESULTS (SINGLETS)
IROOT=  1:  0.100000 au     2.7211 eV   21947.5 cm**-1
IROOT=  2:  0.120000 au     3.2654 eV   26337.0 cm**-1

----------------------------------------------------------------------------------------------------
                     ABSORPTION SPECTRUM VIA TRANSITION ELECTRIC DIPOLE MOMENTS
----------------------------------------------------------------------------------------------------
     Transition      Energy     Energy  Wavelength fosc(D2)      D2        DX        DY        DZ
                      (eV)      (cm-1)    (nm)                 (au**2)    (au)      (au)      (au)
----------------------------------------------------------------------------------------------------
  0-1A  ->  1-1A    2.721100   21947.5   455.6   0.150000000   2.30000   1.50000   0.10000   0.00000
  0-1A  ->  2-1A    3.265400   26337.0   379.7   0.010000000   0.10000   0.30000   0.10000   0.00000

STEOM-CCSD RESULTS (TRIPLETS)
IROOT=  1:  0.095000 au     2.5851 eV   20850.1 cm**-1
IROOT=  2:  0.101000 au     2.7484 eV   22167.0 cm**-1
IROOT=  3:  0.108000 au     2.9388 eV   23703.3 cm**-1
"""
SOCME = """
      --------------------------------------------------------------------------------
                      CALCULATED SOCME BETWEEN TRIPLETS AND SINGLETS
      --------------------------------------------------------------------------------
           Root                          <T|HSO|S>  (Re, Im) cm-1
         T      S             Z                    X                    Y
      --------------------------------------------------------------------------------
         1      0    (   0.00 ,    0.00)    (   0.00 ,    3.00)    (   0.00 ,    4.00)
         1      1    (   0.00 ,    0.30)    (   0.00 ,    0.00)    (   0.00 ,    0.40)
         2      1    (   0.00 ,    1.20)    (   0.00 ,    1.60)    (   0.00 ,    0.00)
         3      1    (   0.00 ,    0.10)    (   0.00 ,    0.00)    (   0.00 ,    0.00)
"""


def main():
    # ---- ORCA 6 parsers on real outputs (excerpts of the cclib test data)
    st = HL.read_states(os.path.join(DATA, "orca6_steom_dvb_excerpt.out"))
    assert st == {"S": [4.616, 7.385], "T": []}, st
    osc = HL.read_oscillators(os.path.join(DATA, "orca6_steom_dvb_excerpt.out"))
    assert abs(osc[1][1] - 0.000595105) < 1e-12 and abs(osc[2][0] - 7.384637) < 1e-9   # left-right table
    st = HL.read_states(os.path.join(DATA, "orca6_tddft_dvb_excerpt.out"))
    assert st["S"][:2] == [5.352, 5.731] and st["T"][0] == 3.129, st
    osc = HL.read_oscillators(os.path.join(DATA, "orca6_tddft_dvb_excerpt.out"))
    assert abs(osc[2][1] - 1.170940055) < 1e-12 and len(osc) == 5                     # triplet rows skipped
    for f in ("orca6_steom_dvb_excerpt.out", "orca6_tddft_dvb_excerpt.out"):
        r = JS.orca_state(os.path.join(DATA, f))
        assert r["state"] == "done" and r["elapsed_s"]
    with tempfile.TemporaryDirectory() as d:
        # ---- status
        mol = os.path.join(d, "MOL")
        os.makedirs(mol)
        for s, tag, route in (("01", "S0", "#p opt freq wb97xd/6-31g(d)"),
                              ("02", "S1", "#p opt freq td(nstates=5,root=1) wb97xd/6-31g(d)"),
                              ("03", "T1", "#p opt freq td(triplets,nstates=5,root=1) wb97xd/6-31g(d)")):
            gjf(os.path.join(mol, f"MOL_{s}_{tag}_optfreq.gjf"), route)
        gjf(os.path.join(mol, "MOL_06_S1geom_soc.gjf"), "#p td(50-50,nstates=10) wb97xd/6-31g(d) geom=check")
        g_out(os.path.join(mol, "MOL_01_S0_optfreq.out"), "done")
        g_out(os.path.join(mol, "MOL_02_S1_optfreq.out"), "mem")
        g_out(os.path.join(mol, "MOL_03_T1_optfreq.out"), "partial")
        old = time.time() - 5 * 3600
        os.utime(os.path.join(mol, "MOL_03_T1_optfreq.out"), (old, old))
        open(os.path.join(mol, "MOL_14_S1geom_steom.inp"), "w").write("! STEOM-DLPNO-CCSD\n")
        orca_out(os.path.join(mol, "MOL_14_S1geom_steom.out"), "scf")
        mol2 = os.path.join(d, "MOL2")
        os.makedirs(mol2)
        gjf(os.path.join(mol2, "MOL2_01_S0_optfreq.gjf"), "#p opt=(maxcycles=300)\n# freq wb97xd/6-31g(d)")
        g_out(os.path.join(mol2, "MOL2_01_S0_optfreq.out"), "imag")
        gjf(os.path.join(mol2, "MOL2_02_S1_optfreq.gjf"), "#p opt freq td wb97xd/6-31g(d)")
        g_out(os.path.join(mol2, "MOL2_02_S1_optfreq.out"), "l9999")
        assert JS.expected_terminations(os.path.join(mol2, "MOL2_01_S0_optfreq.gjf")) == 2   # route over two lines
        g = JS.scan(d)
        by = {r["job"]: r for recs in g.values() for r in recs}
        assert by["MOL_01_S0_optfreq"]["state"] == "done" and not by["MOL_01_S0_optfreq"]["fchk"]
        assert abs(by["MOL_01_S0_optfreq"]["elapsed_s"] - 2 * 9000) < 1
        assert by["MOL_02_S1_optfreq"]["state"] == "error" and "内存" in by["MOL_02_S1_optfreq"]["detail"]
        assert by["MOL_03_T1_optfreq"]["state"] == "stopped" and "第 7 步" in by["MOL_03_T1_optfreq"]["detail"]
        assert by["MOL_06_S1geom_soc"]["state"] == "pending"
        assert by["MOL_14_S1geom_steom"]["state"] == "error" and "SCF" in by["MOL_14_S1geom_steom"]["detail"]
        assert by["MOL2_01_S0_optfreq"]["state"] == "imag" and by["MOL2_01_S0_optfreq"]["imaginary"] == 1
        assert "步数" in by["MOL2_02_S1_optfreq"]["detail"]
        hints = " ".join(t for _, t in JS.next_steps(g))
        assert "formchk MOL_01_S0_optfreq.chk" in hints and "虚频" in hints
        o = cli("status", d)
        assert "MOL2_01_S0_optfreq" in o and os.path.exists(os.path.join(d, "job_status.csv"))
        # the second computer finished 02 and 03 (and has the fchk): merge
        other = os.path.join(d, "..", os.path.basename(d) + "_B")
        try:
            os.makedirs(os.path.join(other, "MOL"))
            for s, tag in (("02", "S1"), ("03", "T1")):
                g_out(os.path.join(other, "MOL", f"MOL_{s}_{tag}_optfreq.out"), "done")
                shutil.copy(os.path.join(DEMO, "s1.fchk"), os.path.join(other, "MOL", f"MOL_{s}_{tag}_optfreq.fchk"))
            g_out(os.path.join(other, "MOL", "MOL_01_S0_optfreq.out"), "partial")      # older, incomplete copy
            cp, sk = JS.merge_outputs(other, d, dry=True)
            assert len(cp) == 2 and not os.path.exists(os.path.join(mol, "MOL_02_S1_optfreq.fchk"))
            o = cli("status", d, "--merge-from", other)
            assert os.path.exists(os.path.join(mol, "MOL_02_S1_optfreq.fchk"))
            assert "Normal termination" in open(os.path.join(mol, "MOL_01_S0_optfreq.out")).read()   # kept
            shutil.copy(os.path.join(DEMO, "s0.fchk"), os.path.join(mol, "MOL_01_S0_optfreq.fchk"))
            hints = " ".join(t for _, t in JS.next_steps(JS.scan(d)))
            assert "batch2-gen" not in hints                      # 06 exists already
            os.remove(os.path.join(mol, "MOL_06_S1geom_soc.gjf"))
            hints = " ".join(t for _, t in JS.next_steps(JS.scan(d)))
            assert "batch2-gen" in hints
        finally:
            shutil.rmtree(other, ignore_errors=True)

        # ---- emitter-report, measured levels (placeholder) mode
        em = os.path.join(d, "EM")
        os.makedirs(em)
        for s, tag, src in (("01", "S0", "s0"), ("02", "S1", "s1"), ("03", "T1", "t1")):
            shutil.copy(os.path.join(DEMO, f"{src}.fchk"), os.path.join(em, f"EM_{s}_{tag}_optfreq.fchk"))
        exp = "k_r=5e7,k_ISC=1e8,k_RISC=1e5,tau_p_ns=5,tau_d_us=30,PLQY=0.95,peak_nm=480,fwhm_nm=30"
        cli("emitter-report", em, "--levels", "S1=2.60,T1=2.45", "--t2-gap", "0.1", "--soc", "S1T1=0.3,S1T2=1.5",
            "--fosc", "0.2", "--e-vert", "2.8", "--unc-samples", "20", "--exp", exp)
        rep = json.load(open(os.path.join(em, "EM_report.json"), encoding="utf-8"))
        assert rep["mode"] == "exp" and abs(rep["energies"]["E_T2"] - 2.70) < 1e-9
        rows = {r["key"]: r for r in rep["comparison"]}
        assert rows["k_RISC"]["interval"] and rows["k_RISC"]["exp"] == 1e5 and "log10_ratio" in rows["k_RISC"]
        lo, hi = rows["tau_d_us"]["interval"]
        assert lo <= hi and rows["tau_d_us"]["calc"] > 0
        assert os.path.exists(os.path.join(em, "EM_report.md")) and os.path.exists(os.path.join(em, "EM_report.png"))
        # ---- STEOM mode: 06 (TD 50-50) + STEOM at the S1 geometry, ORCA SOC (job 15)
        open(os.path.join(em, "EM_06_S1geom_soc.out"), "w").write(TD06)
        orca_out(os.path.join(em, "EM_S1geom_steom.out"), "done", STEOM)
        orca_out(os.path.join(em, "EM_15_S1geom_soc_orca.out"), "done", SOCME)
        soc = SN.read_soc(os.path.join(em, "EM_15_S1geom_soc_orca.out"))
        assert abs(soc[("S1", "T1")]["rss"] - 0.5) < 1e-9 and abs(soc[("S0", "T1")]["rss"] - 5.0) < 1e-9
        f = ER.discover(em)
        pl = ER.plan(f)
        assert pl["mode"] == "steom" and "--soc-file" in pl["tadf"] and "0.150000" in pl["tadf"]
        # STEOM vertical gaps applied to the DFT adiabatic energies: ΔE_ST(vert) = 2.7211 − 2.5851
        assert abs(pl["energies"]["dEST_HL_vert"] - 0.136) < 1e-3, pl["energies"]
        o = cli("emitter-report", em, "--unc-samples", "20", "--out", os.path.join(d, "em_steom"))
        rep = json.load(open(os.path.join(d, "em_steom.json"), encoding="utf-8"))
        assert rep["mode"] == "steom" and "STEOM" in rep["sources"]["fosc"] and "ORCA" in rep["sources"]["soc"]
        # no SOC and no STEOM → clear message
        os.remove(os.path.join(em, "EM_15_S1geom_soc_orca.out"))
        try:
            ER.plan(ER.discover(em), mode="exp", levels={"S1": 2.6, "T1": 2.45}, fosc=0.2)
            raise AssertionError("missing SOC accepted")
        except ValueError as e:
            assert "SOC" in str(e)
    print("test_v75 ok")


if __name__ == "__main__":
    main()
