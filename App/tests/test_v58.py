"""Second-order spin-vibronic coupling (v1.34.0): T1–T2 linear vibronic coupling from the triplet gaps of the ht-gen
jobs (synthetic LVC energies printed with 4 decimals, as Gaussian), spin-vibronic table V(S1,T2)λ/Δ, and the TADF
rates with HT + spin-vibronic terms (no term → HT, random signs → range, detailed balance kept); CLI."""
import math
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
from mobility_tool import htderiv, tvcf  # noqa: E402

DEMO = os.path.join(ROOT, "examples", "tvcf_demo")
F = [os.path.join(DEMO, x) for x in ("s0.fchk", "s1.fchk", "t1.fchk")]


def td_out(path, t1, t2):
    with open(path, "w") as fh:
        fh.write(" Entering Link 1\n"
                 f" Excited State   1:      Triplet-A     {t1:9.4f} eV  {1239.84 / t1:7.2f} nm  f=0.0000  <S**2>=2.000\n"
                 f" Excited State   2:      Triplet-A     {t2:9.4f} eV  {1239.84 / t2:7.2f} nm  f=0.0000  <S**2>=2.000\n"
                 f" Excited State   3:      Singlet-A     {t2 + 0.2:9.4f} eV  {1239.84 / (t2 + 0.2):7.2f} nm  f=0.5000  <S**2>=0.000\n"
                 " Normal termination of Gaussian\n")


def main():
    d = tempfile.mkdtemp()
    jd = os.path.join(d, "hts")
    man = htderiv.write_jobs(F[1], jd, "soc", modes="all")
    n = man["n_modes"]
    rng = np.random.default_rng(11)
    d0, e1 = 0.12, 2.60
    lam = np.where(rng.random(n) < 0.5, rng.uniform(0.05, 0.2, n), 0.0)       # eV per √amu·a0
    kap = rng.uniform(-0.05, 0.05, n)
    v12, v11 = 1.5, 0.2

    def write(name, Q):
        dia = d0 + kap @ Q
        cpl = lam @ Q if np.count_nonzero(Q) else 0.0
        gap = math.sqrt(dia ** 2 + 4 * cpl ** 2)
        mid = e1 + d0 / 2
        td_out(os.path.join(jd, name + ".out"), mid - gap / 2, mid + gap / 2)
        with open(os.path.join(jd, name + "_soc.csv"), "w") as fh:
            fh.write(f"S1,T1,{v11},0,0,0\nS1,T2,{v12},0,0,0\n")
    write(man["reference"], np.zeros(n))
    for j in man["jobs"]:
        for sgn, nm in ((1, j["plus"]), (-1, j["minus"])):
            Q = np.zeros(n)
            Q[j["mode"] - 1] = sgn * j["dQ_amu"]
            write(nm, Q)
    res = htderiv.read_jobs(jd)
    got = res["lambda_T1T2"]
    for j in man["jobs"]:
        k = j["mode"] - 1
        h = j["dQ_amu"]
        tol = 2.5e-4 / (h * max(lam[k], 1e-3)) * 0.5 + 0.02 * lam[k] + 1e-4 / h
        assert abs(got[k] - lam[k]) < tol, (k, got[k], lam[k], tol)
    assert abs(res["T1T2_gap_eV"] - d0) < 2e-4 and res["SOC_S1T2"] == v12
    assert np.allclose(res["sv_values"], v12 * got / res["T1T2_gap_eV"])
    tab = os.path.join(jd, "ht_sv.csv")
    htderiv.write_sv_table(res, tab)
    print(f"LVC: λ(T1,T2) of {np.count_nonzero(lam)} coupled modes recovered from 4-decimal gaps "
          f"(max error {np.abs(got - lam).max():.3g} eV/√amu·a0)")
    # rates
    zero = np.zeros((n, 1))
    a = tvcf.Emitter(*F, soc=0.8, fosc=0.02, ht_soc=zero).rates(300.0)
    b = tvcf.Emitter(*F, soc=0.8, fosc=0.02, ht_soc=zero, ht_sv=zero).rates(300.0)
    assert abs(b["k_ISC"] / a["k_ISC"] - 1) < 1e-9 and abs(b["k_RISC"] / a["k_RISC"] - 1) < 1e-9
    c = tvcf.Emitter(*F, soc=0.8, fosc=0.02, ht_sv=tab, sv_samples=6).rates(300.0)
    lo, hi = c["k_RISC_range"]
    assert lo <= c["k_RISC"] <= hi and hi > lo and c["k_RISC"] > a["k_RISC"]
    # the coupling on the T1 modes (used for RISC) equals the projection of the same Cartesian field on them
    pa = tvcf.Pair.from_fchk(F[1], F[2])
    pb = tvcf.Pair.from_fchk(F[2], F[1])
    cvec = np.random.default_rng(1).standard_normal(3 * len(pa.masses)) * 0.01
    g_t = pa.swapped().J.T @ pa.project_cartesian(cvec)
    assert np.abs(g_t - pb.project_cartesian(cvec)).max() < 3e-3 * np.abs(g_t).max()
    print(f"spin-vibronic: k_RISC {a['k_RISC']:.2e} → {c['k_RISC']:.2e} ({lo:.2e}–{hi:.2e}) s⁻¹; T1-mode coupling = "
          f"direct projection")
    p = subprocess.run([sys.executable, "-m", "mobility_tool", "ht-read", jd], cwd=ROOT, capture_output=True, text=True, encoding="utf-8", errors="replace",
                       timeout=600, env=dict(os.environ, MOBILIS_LANG="zh"))
    assert p.returncode == 0 and "ht_sv.csv" in p.stdout, p.stderr[-2000:]
    p = subprocess.run([sys.executable, "-m", "mobility_tool", "tadf", "--s0", F[0], "--s1", F[1], "--t1", F[2],
                        "--fosc", "0.02", "--soc", "0.8", "--ht-sv", tab, "--sv-samples", "4", "--temps", "300"],
                       cwd=ROOT, capture_output=True, text=True, encoding="utf-8", errors="replace", timeout=900, env=dict(os.environ, MOBILIS_LANG="zh"))
    assert p.returncode == 0 and "自旋–振动" in p.stdout, p.stderr[-2000:]
    print("CLI: ht-read writes ht_sv.csv; tadf --ht-sv")
    print("test_v58 passed")


if __name__ == "__main__":
    main()
