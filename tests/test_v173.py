# -*- coding: utf-8 -*-
"""v2.13.0: rates averaged over the ΔE_ST / SOC distribution of a film (tadf-ens), excited states on film snapshots
(tadf-snap), SOC per site and the stretched exponent in tadf --disorder, and the MR-TADF / INVEST reference set with
k_RISC calibration (photo-bench). Only the new parts are tested.

Independent checks: the Marcus rates obey k_ISC / k_RISC = 3 e^{ΔE/k_BT}; the analytic Gaussian average of the Marcus
factor equals numerical quadrature; the mean rate equals the rate at the mean gap for σ = 0 and exceeds it for σ > 0
(uphill step); the two-level S1/T1 solution integrates to the steady-state yield; a stretched exponential with known
β is recovered; identical molecules give β ≈ 1 and the true k_RISC from the experimental formulas; averaging the
frames of each molecule removes the non-exponentiality of fast fluctuations; a measured decay equal to the computed
one gives zero error; ORCA 6 absorption tables skip the triplet roots; every reference row carries a DOI and a grade,
and none of the excluded molecules appears in it."""
import csv
import json
import math
import os
import subprocess
import sys
import tempfile

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
sys.path.insert(0, ROOT)
os.environ["PYTHONIOENCODING"] = "utf-8"
os.environ.setdefault("MOBILIS_LANG", "en")
os.environ.setdefault("MPLBACKEND", "Agg")
from mobility_tool import tadfens as E  # noqa: E402
from mobility_tool import tadfsnap as TS  # noqa: E402
from mobility_tool import photobench as P  # noqa: E402

D = tempfile.mkdtemp()
DATA = os.path.join(HERE, "data")
DEMO = os.path.join(ROOT, "examples", "tvcf_demo")
KT = E.KB * 300.0


def run(*args, lang="en"):
    p = subprocess.run([sys.executable, "-m", "mobility_tool"] + list(args), capture_output=True, text=True, cwd=D,
                       env=dict(os.environ, MOBILIS_LANG=lang, PYTHONPATH=ROOT))
    assert p.returncode == 0, p.stdout + p.stderr
    return p.stdout


def test_marcus():
    g = np.array([-0.05, 0.0, 0.1, 0.2])
    ki, kr, _ = E.rates_marcus(g, np.full(4, 0.7), 0.12, 300.0)
    assert np.allclose(ki / kr, 3 * np.exp(g / KT), rtol=1e-10)
    # analytic Gaussian average vs quadrature
    for mu, s in ((0.15, 0.03), (-0.02, 0.05)):
        x = np.linspace(mu - 8 * s, mu + 8 * s, 20001)
        w = np.exp(-(x - mu) ** 2 / (2 * s * s))
        num = np.trapezoid(E.fc_marcus(x, 0.12, 300.0) * w, x) / np.trapezoid(w, x)
        assert abs(num / E.fc_gauss_avg(mu, s, 0.12, 300.0) - 1) < 1e-6
    print("marcus ok")


def test_two_level():
    kr, kic, kisc, krisc, kt = 5e7, 1e6, 2e7, 3e5, 1e3
    c = E.components(kr, kic, kisc, krisc, kt)
    yld = sum(a / r for r, a in c)
    kS = kr + kic + kisc
    exact = kr / (kS - kisc * krisc / (krisc + kt))
    assert abs(yld / exact - 1) < 1e-9, (yld, exact)
    # electrical start 25/75 integrates to 0.25 Φ(S1) + 0.75 Φ(T1)
    ce = E.components(kr, kic, kisc, krisc, kt, (0.25, 0.75))
    phi_t = krisc / (krisc + kt) * exact
    assert abs(sum(a / r for r, a in ce) / (0.25 * exact + 0.75 * phi_t) - 1) < 1e-9
    print("two-level ok")


def test_kww():
    t = np.linspace(0, 200e-6, 3000)
    y = 3.0 * np.exp(-(t / 20e-6) ** 0.55)
    k = E.kww_fit(t, y, t0=0.0, floor=1e-4)
    assert abs(k["beta"] - 0.55) < 0.01 and abs(k["tau_K_s"] / 20e-6 - 1) < 0.03, k
    assert abs(k["tau_mean_s"] - 20e-6 / 0.55 * math.gamma(1 / 0.55)) / k["tau_mean_s"] < 0.05
    print("kww ok")


def test_ensemble():
    n = 300
    same = {"site": np.arange(n, dtype=float), "gap": np.full(n, 0.15), "V": np.full(n, 0.2)}
    r, cur = E.ensemble(same, lam=0.15, kr=5e7, k_ic=0.0)
    assert abs(r["jensen_ratio"] - 1) < 1e-9 and abs(r["kww"]["beta"] - 1) < 0.02, r["kww"]
    assert abs(r["k_RISC_app"] / r["k_RISC_mean"] - 1) < 0.05, (r["k_RISC_app"], r["k_RISC_mean"])
    rng = np.random.default_rng(1)
    dis = {"site": np.arange(n, dtype=float), "gap": rng.normal(0.12, 0.04, n), "V": np.full(n, 0.6)}
    r2, _ = E.ensemble(dis, lam=0.15, kr=5e7)
    assert r2["jensen_ratio"] > 1.3 and r2["kww"]["beta"] < 0.85, (r2["jensen_ratio"], r2["kww"])
    # the Marcus sample mean agrees with the analytic Gaussian value
    assert abs(r2["k_RISC_mean"] / r2["k_RISC_gauss_analytic"] - 1) < 0.25
    # the same fluctuations as frames of few molecules (fast exchange): almost exponential again
    fr = dict(dis, site=np.repeat(np.arange(n // 30, dtype=float), 30))
    r3, _ = E.ensemble(fr, lam=0.15, kr=5e7)
    assert r3["n_molecules"] == n // 30 and r3["kww"]["beta"] > r2["kww"]["beta"] + 0.1, (r3["kww"], r2["kww"])
    assert r3["gap_sigma_dynamic_eV"] > 0.03
    # nominal mode: the reference rate is reproduced at the reference gap
    nom = {"gap": 0.15, "soc": 0.2, "k_RISC": 1e5, "k_ISC": 1e7, "k_r": 5e7, "k_IC": 0.0, "k_T": 0.0}
    r4, _ = E.ensemble(same, lam=0.15, nominal=nom)
    assert abs(r4["k_RISC_mean"] / 1e5 - 1) < 1e-9 and r4["model"] == "nominal"
    # TRPL comparison: the computed curve as "measured" data → no error
    t, I = cur["t_s"], cur["I"]
    m = t > 0
    exp = {"t": t[m] * 1e9, "y": I[m] / I[m].max() * 1e4}
    c = E.compare_trpl(t, I, exp, r["kww"]["t0_s"])
    assert c["rms_log10"] < 0.02 and abs(c["kww_exp"]["beta"] - c["kww_calc"]["beta"]) < 0.03, c["rms_log10"]
    print("ensemble ok")


TDA = """                                 * O   R   C   A *
------------------------------------
TD-DFT/TDA EXCITED STATES (SINGLETS)
------------------------------------
STATE  1:  E=   0.110000 au      {s1:.3f} eV    24142.2 cm**-1 <S**2> =   0.000000 Mult 1
    10a ->  11a  :     0.980000 (c= -0.98994949)

------------------------------------
TD-DFT/TDA EXCITED STATES (TRIPLETS)
------------------------------------
STATE  2:  E=   0.100000 au      {t1:.3f} eV    21947.5 cm**-1 <S**2> =   2.000000 Mult 3
    10a ->  11a  :     0.990000 (c=  0.99498744)
STATE  3:  E=   0.120000 au      3.265 eV    26337.0 cm**-1 <S**2> =   2.000000 Mult 3
     9a ->  11a  :     0.960000 (c=  0.97979590)

----------------------------------------------------------------------------------------------------
                     ABSORPTION SPECTRUM VIA TRANSITION ELECTRIC DIPOLE MOMENTS
----------------------------------------------------------------------------------------------------
     Transition      Energy     Energy  Wavelength fosc(D2)      D2        DX        DY        DZ
                      (eV)      (cm-1)    (nm)                 (au**2)    (au)      (au)      (au)
----------------------------------------------------------------------------------------------------
  0-1A  ->  1-3A    2.700000   21777.0   459.2   0.000000000   0.00000   0.00000   0.00000   0.00000
  0-1A  ->  1-1A    {s1:.6f}   24142.2   414.2   0.012300000   0.10000   0.10000   0.00000   0.00000

---------------------------------------------------------------------------------
                CALCULATED SOCME BETWEEN TRIPLETS AND SINGLETS
---------------------------------------------------------------------------------
     Root                          <T|HSO|S>  (Re, Im) cm-1
    T      S           Z                     X                     Y
---------------------------------------------------------------------------------
    1      0    (   0.00 ,    1.20)    (   0.00 ,   -3.00)    (   0.00 ,    4.00)
    1      1    (   {v:.2f} ,    0.00)    (   0.00 ,    0.40)    (   0.00 ,    0.00)
    2      1    (   0.00 ,    2.00)    (   1.00 ,    0.00)    (   0.00 ,   -2.00)

****ORCA TERMINATED NORMALLY****
"""


def _film():
    """Two frames of a 2×2×2 lattice: two pyridine-like emitters (EMT) in benzene (HST)."""
    a = np.arange(6) * np.pi / 3
    benz = [("C", 1.39 * math.cos(x), 1.39 * math.sin(x), 0.0) for x in a] + \
        [("H", 2.48 * math.cos(x), 2.48 * math.sin(x), 0.0) for x in a]
    emt = [("N",) + benz[0][1:]] + benz[1:6] + benz[7:]
    for nm, at in (("HST", benz), ("EMT", emt)):
        with open(os.path.join(D, nm + ".xyz"), "w") as fh:
            fh.write(f"{len(at)}\n\n" + "".join(f"{s} {x:.4f} {y:.4f} {z:.4f}\n" for s, x, y, z in at))
    rng = np.random.default_rng(0)
    txt = ""
    for fr in range(2):
        lines, n = [], 0
        pos = [(x, y, z) for x in (0.6, 1.8) for y in (0.6, 1.8) for z in (0.6, 1.8)]
        for k, c in enumerate(pos):
            nm = "EMT" if k in (0, 7) else "HST"
            R = np.linalg.qr(rng.normal(size=(3, 3)))[0]
            for s, x, y, z in (emt if nm == "EMT" else benz):
                n += 1
                p = np.array(c) + R @ np.array([x, y, z]) / 10
                lines.append(f"{k + 1:5d}{nm:<5s}{s:>5s}{n:5d}{p[0]:8.3f}{p[1]:8.3f}{p[2]:8.3f}")
        txt += f"t={fr}\n{n}\n" + "\n".join(lines) + "\n   2.40000   2.40000   2.40000\n"
    with open(os.path.join(D, "film.gro"), "w") as fh:
        fh.write(txt)


def test_snap():
    assert TS.orca_fosc(TDA.format(s1=3.0, t1=2.7, v=0.3)) == {1: 0.0123}       # the triplet row is skipped
    _film()
    out = run("tadf-snap", "--gro", "film.gro", "--species", "EMT=EMT.xyz", "HST=HST.xyz", "--res", "EMT",
              "--embed", "11", "--gas", "--export", "jobs")
    assert "4 snapshot jobs" in out, out
    inp = open(os.path.join(D, "jobs", "snap_0000", "emb.inp")).read()
    assert "dosoc true" in inp and '%pointcharges "emb.pc"' in inp and inp.count("\n") > 15
    pc = open(os.path.join(D, "jobs", "snap_0000", "emb.pc")).read().split("\n")
    assert int(pc[0]) == len([l for l in pc[1:] if l.strip()]) > 0
    assert os.path.exists(os.path.join(D, "jobs", "snap_0000", "gas.inp"))
    rng = np.random.default_rng(3)
    for j in range(4):
        for kind, sh in (("emb", 0.02), ("gas", 0.0)):
            with open(os.path.join(D, "jobs", f"snap_{j:04d}", kind + ".out"), "w") as fh:
                fh.write(TDA.format(s1=3.0 + rng.normal(0, 0.03) + sh, t1=2.75 + rng.normal(0, 0.02),
                                    v=0.3 + 0.05 * j))
    out = run("tadf-snap", "--read", "jobs", "--json", "st.json")
    st = json.load(open(os.path.join(D, "st.json")))
    assert st["emb"]["n"] == 4 and st["gas"]["n"] == 4 and "environment" in st
    rows = list(csv.DictReader(open(os.path.join(D, "jobs", "snapshots_states.csv"))))
    v = sorted(float(r["soc_s1t1"]) for r in rows)
    assert abs(v[0] - math.sqrt(0.3 ** 2 + 0.4 ** 2)) < 1e-6 and abs(float(rows[0]["fosc"]) - 0.0123) < 1e-9
    assert {r["site"] for r in rows} == {"0", "7"}                          # the same two molecules in both frames
    out = run("tadf-ens", os.path.join("jobs", "snapshots_states.csv"), "--gap-mean", "0.08", "--out", "ens")
    r = json.load(open(os.path.join(D, "ens.json"), encoding="utf-8"))
    assert abs(r["gap_mean_eV"] - 0.08) < 1e-9 and r["n_molecules"] == 2 and "jensen_ratio" in r
    assert os.path.exists(os.path.join(D, "ens_transient.csv")) and os.path.exists(os.path.join(D, "ens.png"))
    print("snap ok")


def test_tadf_disorder_soc():
    from mobility_tool import disorder as DS
    from mobility_tool import tvcf as TV
    p = os.path.join(D, "dis.csv")
    rng = np.random.default_rng(2)
    with open(p, "w") as fh:
        fh.write("dS1,dT1,soc\n" + "".join(f"{a:.4f},{b:.4f},{c:.3f}\n" for a, b, c in
                                         zip(rng.normal(0, .03, 60), rng.normal(0, .02, 60), rng.uniform(.2, 1.2, 60))))
    sh = DS.load(p, center=True)
    assert sh.shape == (60, 4) and abs(sh[:, :3].mean(0)).max() < 1e-12 and sh[:, 3].min() > 0.19
    f = [os.path.join(DEMO, n) for n in ("s0.fchk", "s1.fchk", "t1.fchk")]
    em = TV.Emitter(*f, soc=1.0, fosc=0.05, e_s1=2.90, e_t1=2.80)
    nom = em.rates(300.0)
    dz = em.disorder(300.0, sh, nominal=nom)
    dz0 = em.disorder(300.0, sh[:, :3], nominal=nom)
    assert dz["soc_cv"] > 0.3 and "kww" in dz and dz["kww"]["beta"] <= dz0["kww"]["beta"] + 0.02
    assert len(dz["transient"]["t_s"]) == len(dz["transient"]["I"])
    print("tadf disorder soc ok")


def test_reference():
    ref = P.load_reference(grades="ABC")
    assert len(ref) >= 40
    for r in ref:
        assert r["doi"].startswith("10.") and r["grade"] in "ABC" and r["source"], r["name"]
        assert r["role"] in ("core", "gap_only", "ref_only")
    names = {P.norm(r["name"]) for r in ref}
    for bad in ("mCP", "CBP", "TAPC", "NPB", "MTDATA", "PCNBN", "PMCNBN", "DPA-B3", "DPA-B4", "MCNBN", "4CzIPN"):
        assert P.norm(bad) not in names, bad
    c = P.counts(P.load_reference())
    assert c["k_risc"] >= 25 and c["INVEST"] >= 4
    inv = [r for r in ref if r["class"] == "INVEST" and r["dEST_eV"] is not None]
    assert sum(r["dEST_eV"] < 0 for r in inv) >= 4
    # FWHM in meV from nm: DiKTa 27 nm at 453 nm ≈ 163 meV
    dk = [r for r in ref if r["name"] == "DiKTa" and r["medium"] == "solution"][0]
    assert abs(dk["fwhm_meV"] - 163.1) < 1.0
    # computed = measured → zero error
    calc = [{"name": r["name"], "host": r["host"], "k_risc": r["k_risc"], "peak_nm": r["peak_nm"]}
            for r in ref if r["k_risc"] and r["peak_nm"]][:6]
    cmp_ = P.compare(P.match(ref, calc))
    assert cmp_["k_risc"]["mae"] < 1e-12 and cmp_["peak_nm"]["mae"] < 1e-12
    print("reference ok")


def test_calibration():
    rows, feats = P.build_table(P.load_reference(), "marcus", new=[{"name": "demo", "dEST_eV": 0.05}])
    rep = P.calibrate(rows, feats, log=lambda m: None)
    raw, sel = rep["models"]["raw"]["loo"]["mae"], rep["models"][rep["selected"]]["loo"]["mae"]
    assert rep["n_train"] >= 25 and sel < raw, (raw, sel)
    p = rep["predictions"][0]
    assert p["lo"] < p["mu_pred"] < p["hi"]
    out = run("photo-bench", "--list", "--write", "ref.csv")
    assert "Aizawa" in out and os.path.exists(os.path.join(D, "ref.csv"))
    with open(os.path.join(D, "new.csv"), "w") as fh:
        fh.write("name,dEST_eV,medium\nnew-emitter,0.04,film\n")
    out = run("photo-bench", "--calibrate", "--predict", "new.csv", "--out", "pb")
    r = json.load(open(os.path.join(D, "pb.json"), encoding="utf-8"))
    assert r["quantity"] == "k_RISC" and r["predictions"][0]["name"] == "new-emitter"
    out_zh = run("photo-bench", "--calibrate", "--out", "pb2", lang="zh")
    assert "留一法" in out_zh
    # the calibration centre recognises the photo-bench model and counts the built-in reference set
    from mobility_tool import calibhub as CH
    ent = CH.recognise(r, os.path.join(D, "pb.json"))
    assert ent and ent[0]["key"] == "rates" and ent[0]["kind"] == "calibrated", ent
    refs = CH.builtin_references()
    assert any(lab == "photo-bench" for lab, n in refs["rates"]["sets"]), refs["rates"]
    calc = [{"name": "DiKTa", "host": "toluene", "k_risc": 4.6e5, "peak_nm": 453}]
    m = P.metrics(P.match(P.load_reference(), calc))
    e2 = CH.recognise({"metrics": m}, "x.json")
    assert {e["key"] for e in e2} == {"rates", "spectra"} and abs([e for e in e2 if e["key"] == "rates"][0]["value"]
                                                                  - 10.0) < 1e-6, e2
    print("calibration ok")


def test_cli_sigma():
    out = run("tadf-ens", "sigma:mean=0.12,gap=0.03,soc=0.5", "--samples", "400", "--exp-trpl", "", "--out", "sg")
    r = json.load(open(os.path.join(D, "sg.json"), encoding="utf-8"))
    assert r["n_molecules"] == 400 and r["jensen_ratio"] > 1 and r["notes"] == ["one_frame"]
    rows = list(csv.reader(open(os.path.join(D, "sg_transient.csv"))))
    assert rows[0] == ["t_ns", "I_ensemble", "I_mean_parameters"] and len(rows) > 100
    # a measured decay: two exponentials in µs columns
    t = np.linspace(0, 100, 400)
    y = 1e4 * (np.exp(-t / 0.02) + 0.05 * np.exp(-t / 8.0)) + 5
    with open(os.path.join(D, "trpl.csv"), "w") as fh:
        fh.write("time (us),counts\n" + "".join(f"{a:.5f},{b:.2f}\n" for a, b in zip(t, y)))
    out = run("tadf-ens", "sigma:mean=0.12,gap=0.03,soc=0.5", "--samples", "400", "--exp-trpl", "trpl.csv",
              "--out", "sg2")
    r = json.load(open(os.path.join(D, "sg2.json"), encoding="utf-8"))
    assert r["trpl_compare"]["kww_exp"]["beta"] > 0.8                    # one delayed exponential → β ≈ 1
    print("cli sigma ok")


if __name__ == "__main__":
    test_marcus()
    test_two_level()
    test_kww()
    test_ensemble()
    test_snap()
    test_tadf_disorder_soc()
    test_reference()
    test_calibration()
    test_cli_sigma()
    print("test_v173 passed")
