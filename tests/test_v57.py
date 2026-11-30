"""Vibronic spectra and Herzberg–Teller derivatives (v1.33.0): fluorescence and absorption of a displaced oscillator
against the Poisson progression; FWHM, nm/eV conversion, comparison with a measured band; spectrum CLI; ht-gen
inputs; ht-read on synthetic outputs (linear dipole with random state signs, SOC from |V|²); HT-SOC in the TADF rates
(no derivative → FC, detailed balance with HT); bat file encoding."""
import json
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
from mobility_tool import htderiv, spectra, tvcf  # noqa: E402

DEMO = os.path.join(ROOT, "examples", "tvcf_demo")
F = [os.path.join(DEMO, x) for x in ("s0.fchk", "s1.fchk", "t1.fchk")]


def poisson_ref(E, e00, w, S, tau, sign, power):
    """Lines at e00 ∓ nω with weights e^{−S}Sⁿ/n!, broadened by the damping e^{−(t/τ)²}."""
    I = np.zeros_like(E)
    for n in range(40):
        En = e00 - sign * n * w
        I += math.exp(-S) * S ** n / math.factorial(n) * np.exp(-((E - En) * tau) ** 2 / 4)
    I *= E ** power
    return I / I.max()


def test_bands():
    w, S, e00 = 0.17, 0.8, 2.7
    p = tvcf.Pair.displaced([w / tvcf.CM_EV], [S])
    tau = 120.0 / tvcf.HBAR_FS
    E, I = spectra.band(p, 0.0, e00, kind="emission", damping_fs=120.0)
    ref = poisson_ref(E, e00, w, S, tau, +1, 3)
    assert np.abs(I - ref).max() < 2e-3, np.abs(I - ref).max()
    Ea, Ia = spectra.band(p.swapped(), 0.0, -e00, kind="absorption", damping_fs=120.0)
    refa = poisson_ref(Ea, e00, w, S, tau, -1, 1)
    assert np.abs(Ia - refa).max() < 2e-3, np.abs(Ia - refa).max()
    # FWHM of a Gaussian and the nm conversion
    x = np.linspace(2.0, 3.0, 4001)
    g = np.exp(-0.5 * ((x - 2.5) / 0.02) ** 2)
    pk, fw = spectra.peak_fwhm(x, g)
    assert abs(pk - 2.5) < 1e-3 and abs(fw - 2.354820045 * 0.02) < 1e-4
    lam, gl = spectra.to_nm(x, g)
    s = spectra.summarize(x, g)
    assert abs(s["peak_nm"] - spectra.HC / 2.5) < 0.2 and abs(s["fwhm_nm"] - spectra.HC / 2.5 ** 2 * fw) < 0.2
    # broadening adds in quadrature
    gb = spectra.broaden(x, g, 60.0)
    assert abs(spectra.peak_fwhm(x, gb)[1] - math.hypot(fw, 0.060)) < 5e-4
    c = spectra.compare(x, g, x, np.exp(-0.5 * ((x - 2.51) / 0.02) ** 2), shift=True)
    assert abs(c["d_peak_meV"] + 10) < 0.5 and c["overlap"] > 0.9999 and abs(c["d_fwhm_meV"]) < 0.2
    print(f"bands: Poisson progression reproduced (fluorescence, absorption); FWHM, nm conversion, broadening, "
          f"comparison")


def test_spectrum_cli(d):
    em = tvcf.Pair.from_fchk(F[1], F[0])
    E, I = spectra.band(em, 300.0, em.dE_fchk)
    lam, Il = spectra.to_nm(E + 0.02, spectra.broaden(E, I, 40.0))
    exp = os.path.join(d, "pl.txt")
    np.savetxt(exp, np.c_[lam, Il], header="nm intensity")
    Ex, Ix = spectra.read_spectrum(exp)
    assert abs(spectra.summarize(Ex, Ix)["peak_eV"] - spectra.summarize(E + 0.02, I)["peak_eV"]) < 3e-3
    out = os.path.join(d, "sp")
    r = subprocess.run([sys.executable, "-m", "mobility_tool", "spectrum", "--s0", F[0], "--s1", F[1], "--t1", F[2],
                        "--temps", "300", "--exp-fl", exp, "--broaden", "40", "--out", out], cwd=ROOT,
                       capture_output=True, text=True, encoding="utf-8", errors="replace", timeout=900, env=dict(os.environ, MOBILIS_LANG="zh"))
    print(r.stdout[-700:])
    assert r.returncode == 0, r.stderr[-2000:]
    assert os.path.exists(out + "_300K.csv") and os.path.exists(out + "_300K.png")
    js = json.load(open(out + "_summary.json", encoding="utf-8"))[0]
    c = js["fluorescence"]["compare"]
    assert abs(c["d_peak_meV"] + 20) < 3 and abs(c["d_fwhm_meV"]) < 3, c
    assert "phosphorescence" in js and "absorption" in js
    print("spectrum CLI: fluorescence against a shifted 'measured' band: Δpeak −20 meV, ΔFWHM ≈ 0")


def fake_td(path, mu):
    with open(path, "w") as fh:
        fh.write(" Entering Link 1\n Ground to excited state transition electric dipole moments (Au):\n"
                 "       state          X           Y           Z        Dip. S.      Osc.\n"
                 f"         1    {mu[0]:12.4f}{mu[1]:12.4f}{mu[2]:12.4f}{(mu @ mu):12.4f}      0.1000\n"
                 "         2        0.0001      0.0000      0.0000      0.0000      0.0000\n Normal termination\n")


def test_ht(d):
    rng = np.random.default_rng(7)
    # dipole
    dd = os.path.join(d, "htd")
    man = htderiv.write_jobs(F[1], dd, "dipole", modes="all")
    n = man["n_modes"]
    assert len(man["jobs"]) == n and len(os.listdir(dd)) >= 2 * n + 3
    txt = open(os.path.join(dd, "run_ht.bat"), "rb").read().decode("gbk")
    assert "g16" in txt and "\r\n" in txt
    mu0 = np.array([1.2, -0.3, 0.05])
    G = rng.standard_normal((n, 3)) * 0.02
    fake_td(os.path.join(dd, man["reference"] + ".out"), mu0)
    for j in man["jobs"]:
        for sgn, nm in ((1, j["plus"]), (-1, j["minus"])):
            mu = mu0 + sgn * j["dQ_amu"] * G[j["mode"] - 1]
            fake_td(os.path.join(dd, nm + ".out"), mu * rng.choice([-1, 1]))       # arbitrary state sign
    res = htderiv.read_jobs(dd)
    # Gaussian prints the transition dipole with 4 decimals: error ≤ 1e-4 / (2 ΔQ) per mode
    bound = np.array([1e-4 / (2 * j["dQ_amu"]) for j in man["jobs"]])
    err = np.abs(res["values"] - G).max(1)
    assert (err <= bound * 1.01).all(), (err / bound).max()
    tab = os.path.join(dd, "ht_dipole.csv")
    htderiv.write_table(res, tab)
    assert np.abs(tvcf._mode_table(tab, n, 3) - res["values"]).max() < 1e-8
    # SOC (three complex sublevel components, only |V| is written, as PySOC's RSS)
    ds = os.path.join(d, "hts")
    man = htderiv.write_jobs(F[1], ds, "soc", modes="auto", top=8)
    assert len(man["jobs"]) == 8
    V0 = np.array([0.20 + 0.05j, 0.0, 0.20 - 0.05j])
    Gs = (rng.standard_normal((n, 3)) + 1j * rng.standard_normal((n, 3))) * 0.05

    def rss(v):
        return float(np.sqrt((np.abs(v) ** 2).sum()))
    with open(os.path.join(ds, man["reference"] + "_soc.csv"), "w") as fh:
        fh.write(f"S1,T1,{rss(V0)},0,0,0\n")
    for j in man["jobs"]:
        for sgn, nm in ((1, j["plus"]), (-1, j["minus"])):
            v = V0 + sgn * j["dQ_amu"] * Gs[j["mode"] - 1]
            with open(os.path.join(ds, nm + "_soc.csv"), "w") as fh:
                fh.write(f"S0,T1,0.1,0,0,0\nS1,T1,{rss(v)},0,0,0\n")
    res = htderiv.read_jobs(ds)
    for j in man["jobs"]:
        g = Gs[j["mode"] - 1]
        want = math.copysign(np.sqrt((np.abs(g) ** 2).sum()), (np.conj(V0) * g).real.sum())
        assert abs(res["values"][j["mode"] - 1] - want) < 1e-6 * max(1, abs(want)), (res["values"][j["mode"] - 1], want)
    st = htderiv.ht_strength(res, F[1])
    assert st["ratio"] > 0 and len(st["modes"]) == 8
    print(f"ht-gen/ht-read: dipole derivatives of {n} modes recovered despite random state signs; SOC |g| and sign "
          f"from |V|² for 8 out-of-plane modes")
    return n


def test_tadf_ht(d, n):
    base = tvcf.Emitter(*F, soc=0.8, fosc=0.02)
    zero = tvcf.Emitter(*F, soc=0.8, fosc=0.02, ht_soc=np.zeros((n, 1)), ht_mu=np.zeros((n, 3)))
    r0, rz = base.rates(300.0), zero.rates(300.0)
    for k in ("k_ISC", "k_RISC", "k_r_S1"):
        assert abs(rz[k] / r0[k] - 1) < 1e-9, (k, rz[k], r0[k])
    g = np.random.default_rng(3).standard_normal((n, 1)) * 0.05
    r = tvcf.Emitter(*F, soc=0.8, fosc=0.02, ht_soc=g).rates(300.0)
    assert r["k_ISC"] != r0["k_ISC"]
    ratio_ht = 3 * r["k_RISC"] / r["k_ISC"]
    ratio_fc = 3 * r0["k_RISC"] / r0["k_ISC"]
    assert abs(ratio_ht / ratio_fc - 1) < 2e-3, (ratio_ht, ratio_fc)
    tab = os.path.join(d, "ht_soc.csv")
    with open(tab, "w") as fh:
        fh.write("mode,dSOC\n" + "".join(f"{k + 1},{v:.10e}\n" for k, v in enumerate(g[:, 0])))
    cmd = [sys.executable, "-m", "mobility_tool", "tadf", "--s0", F[0], "--s1", F[1], "--t1", F[2], "--fosc", "0.02",
           "--soc", "0.8", "--ht-soc", tab, "--temps", "300"]
    p = subprocess.run(cmd, cwd=ROOT, capture_output=True, text=True, encoding="utf-8", errors="replace", timeout=900, env=dict(os.environ, MOBILIS_LANG="zh"))
    assert p.returncode == 0 and "Herzberg–Teller" in p.stdout, p.stderr[-2000:]
    print(f"HT-SOC: zero table = FC; with derivatives k_ISC {r0['k_ISC']:.3e} → {r['k_ISC']:.3e} s⁻¹, detailed balance "
          f"kept ({ratio_ht:.4e} vs {ratio_fc:.4e}); CLI tadf --ht-soc")


def main():
    d = tempfile.mkdtemp()
    test_bands()
    test_spectrum_cli(d)
    n = test_ht(d)
    test_tadf_ht(d, n)
    print("test_v57 passed")


if __name__ == "__main__":
    main()
