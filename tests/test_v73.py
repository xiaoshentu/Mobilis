"""v1.41.0: ω tuning (omega-gen / omega-read), solvent and tuned ω through batch1-gen → batch2-gen → ORCA inputs,
ORCA SOC inputs (15/16), STEOM with CPCM, and the variable-temperature comparison (Arrhenius)."""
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
from mobility_tool import omegatune as OT  # noqa: E402
from mobility_tool import tempcmp as TC  # noqa: E402

H = 27.211386245988
BENZ = os.path.join(ROOT, "examples", "benzene.xyz")


def cli(*args):
    r = subprocess.run([sys.executable, "-m", "mobility_tool", *args], cwd=ROOT, capture_output=True, text=True,
                       encoding="utf-8", errors="replace")
    assert r.returncode == 0, r.stdout + r.stderr
    return r.stdout


def section(q, m, E, occ_a, occ_b=None):
    def eig(spin, occ):
        s = f" {spin}  occ. eigenvalues --" + "".join(f"{v:10.5f}" for v in occ) + "\n"
        return s + f" {spin} virt. eigenvalues --   0.50000   0.60000\n"
    t = (f"\n Initial command:\n /g16/l1.exe\n Charge = {q:2d} Multiplicity = {m}\n"
         f" SCF Done:  E(UwB97XD) =  {E:.8f}     A.U. after   12 cycles\n")
    t += eig("Alpha", occ_a) + (eig("Beta", occ_b) if occ_b else "")
    return t + " Normal termination of Gaussian 16\n"


def fake_tuning(folder, name, w_star=0.16):
    """Model: IP fixed, ε_HOMO(N) = −IP + 4(ω − ω*), anion HOMO = −EA − 3(ω − ω*) → J = 5|ω − ω*| (eV)."""
    IP, EA, E0 = 7.0, 1.0, -230.0
    for w in OT_grid:
        d = w - w_star
        eh = (-IP + 4 * d) / H
        ea = (-EA - 3 * d) / H
        txt = (section(0, 1, E0, [-0.6, eh]) + section(1, 2, E0 + IP / H, [-0.7, -0.5], [-0.7])
               + section(-1, 2, E0 - EA / H, [-0.3, ea], [-0.3]))
        open(os.path.join(folder, f"{name}_w{int(round(w * 1e4)):04d}.out"), "w").write(txt)


OT_grid = [0.10, 0.12, 0.14, 0.16, 0.18, 0.20, 0.22]


def main():
    with tempfile.TemporaryDirectory() as d:
        # ---- ω tuning
        o = cli("omega-gen", BENZ, "--name", "bz", "--outdir", d, "--omegas", "0.10:0.22:0.02", "--nproc", "8")
        files = sorted(f for f in os.listdir(os.path.join(d, "bz")) if f.endswith(".gjf"))
        assert len(files) == 7 and files[0] == "bz_w1000.gjf", files
        g = open(os.path.join(d, "bz", "bz_w1600.gjf")).read()
        assert g.count("--Link1--") == 2 and "iop(3/107=0160000000,3/108=0160000000)" in g
        assert "\n0 1\n" in g.replace("\r", "") and "\n1 2\n" in g.replace("\r", "") and "\n-1 2\n" in g.replace("\r", "")
        assert "#p uwb97xd/6-31g(d)" in g and "#p wb97xd/6-31g(d)" in g
        assert os.path.exists(os.path.join(d, "run_g16_windows.bat"))
        fake_tuning(os.path.join(d, "bz"), "bz", 0.16)
        rows = OT.read_omega(os.path.join(d, "bz"))
        assert all(r["complete"] for r in rows) and len(rows) == 7
        r16 = next(r for r in rows if abs(r["omega"] - 0.16) < 1e-9)
        assert abs(r16["IP_eV"] - 7.0) < 1e-4 and abs(r16["EA_eV"] - 1.0) < 1e-4 and r16["J"] < 1e-3   # eigenvalues printed to 1e-5 Ha
        r20 = next(r for r in rows if abs(r["omega"] - 0.20) < 1e-9)
        assert abs(r20["J"] - 0.2) < 1e-3                              # 5 × 0.04
        best = OT.optimal_omega(rows)
        assert abs(best["omega"] - 0.16) < 0.006 and best["interior"]
        o = cli("omega-read", os.path.join(d, "bz"))
        assert "0.16" in o and "iop(3/107=" in o and os.path.exists(os.path.join(d, "bz", "omega_tuning.png"))
        js = json.load(open(os.path.join(d, "bz", "omega_tuning.json")))
        assert abs(js["best"]["omega"] - 0.16) < 0.006
        # parsing of glued eigenvalues
        sec = OT._parse_section(" Charge =  0 Multiplicity = 1\n SCF Done:  E(RB3LYP) =  -1.0  A.U.\n"
                                " Alpha  occ. eigenvalues --  -10.20000-10.10000  -0.25017\n"
                                " Alpha virt. eigenvalues --   0.01000\n")
        assert abs(sec["homo"] + 0.25017) < 1e-9

        # ---- solvent and tuned ω through the batches
        iop = OT.omega_iop(0.16)
        cli("batch1-gen", BENZ, "--name", "bz", "--outdir", os.path.join(d, "jobs"), "--states", "S0,S1,T1",
            "--method", f"wb97xd/6-31g(d) {iop}", "--solvent", "toluene")
        g1 = open(os.path.join(d, "jobs", "bz", "bz_01_S0_optfreq.gjf")).read()
        assert iop in g1 and "scrf=(pcm,solvent=toluene)" in g1
        from mobility_tool import batch2 as B2
        r = B2.method_of(B2.read_gjf(os.path.join(d, "jobs", "bz", "bz_01_S0_optfreq.gjf"))["route"])
        assert r[0] == "wb97xd/6-31g(d)" and iop in r[1] and "solvent=toluene" in r[2]
        kw, blocks = B2.orca_options(f"#p wb97xd/6-31g(d) {iop} scrf=(pcm,solvent=toluene)")
        assert kw == " CPCM(toluene)" and "  RangeSepMu 0.1600" in blocks
        # finished S1 / T1 (fchk) → batch2 writes 06/07 with ω and solvent, the NAC and the ORCA SOC inputs
        sys.path.insert(0, os.path.join(ROOT, "tests"))
        from fake_fchk import write_fake_fchk
        L = open(BENZ).read().split("\n")
        atoms = [(l.split()[0], *map(float, l.split()[1:4])) for l in L[2:2 + int(L[0])]]
        for step in ("02_S1_optfreq", "03_T1_optfreq"):
            write_fake_fchk(os.path.join(d, "jobs", "bz", f"bz_{step}.fchk"), atoms)
        o = cli("batch2-gen", os.path.join(d, "jobs"))
        g6 = open(os.path.join(d, "jobs", "bz", "bz_06_S1geom_soc.gjf")).read()
        assert iop in g6 and "solvent=toluene" in g6 and "td(50-50" in g6
        for f in ("bz_13_S1_nac.inp", "bz_15_S1geom_soc_orca.inp", "bz_16_T1geom_soc_orca.inp"):
            t = open(os.path.join(d, "jobs", "bz", f)).read()
            assert "! wB97X-D3 6-31G(D) TightSCF CPCM(toluene)" in t and "RangeSepMu 0.1600" in t, (f, t[:300])
        t = open(os.path.join(d, "jobs", "bz", "bz_15_S1geom_soc_orca.inp")).read()
        assert "dosoc true" in t and "nroots 10" in t and t.count("\n  C ") == 6
        # STEOM with CPCM
        cli("hl-gen", "--geom", BENZ, "--solvent", "toluene", "--out", os.path.join(d, "st.inp"))
        assert "CPCM(toluene)" in open(os.path.join(d, "st.inp")).read().split("\n")[0]

        # ---- variable temperature
        exp = os.path.join(d, "expT.csv")
        T = np.array([200.0, 250.0, 300.0])
        Ea = 0.070
        k = 1e7 * np.exp(-Ea / (TC.KB_EV * T))
        with open(exp, "w") as fh:
            fh.write("T (K), kRISC (s-1), tau_d (us), PLQY\n")
            for t_, k_ in zip(T, k):
                fh.write(f"{t_:.0f}, {k_:.4e}, {1e6 / k_:.4f}, 0.95\n")
        e = TC.read_exp_temp(exp)
        assert set(e) == {"T", "k_risc", "tau_d", "plqy"} and abs(e["tau_d"][0] - 1 / k[0]) / e["tau_d"][0] < 1e-3
        fit = TC.arrhenius(T, k)
        assert abs(fit["Ea_meV"] - 70) < 0.1 and fit["r2"] > 0.9999
        res = [{"T_K": t_, "multistate": {"k_RISC_app": 2 * k_, "tau_delayed_s": 1 / k_, "PLQY_total": 0.9}}
               for t_, k_ in zip(T, k)]
        cmp_ = TC.compare(res, e)
        assert abs(cmp_["k_risc"]["arrhenius_calc"]["Ea_meV"] - 70) < 0.1
        assert abs(cmp_["k_risc"]["rms_log10"] - np.log10(2)) < 1e-3 and cmp_["tau_d"]["rms_log10"] < 1e-3
        assert TC.figure(cmp_, os.path.join(d, "arr.png")) and os.path.getsize(os.path.join(d, "arr.png")) > 10000
    print("test_v73 ok")


if __name__ == "__main__":
    main()
