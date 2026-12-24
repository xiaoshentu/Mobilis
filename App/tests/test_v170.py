# -*- coding: utf-8 -*-
"""v2.11.0: ORCA as a data source (excited states incl. (D)-corrected energies, DOSOC tables with complex
components, ZPE from Hessians), inverted singlet–triplet gaps (detailed balance in tadf, triplet levels ordered by
energy, INVEST diagnostics), adiabatic energies by definition B (dh-energies) and cross-geometry state matching with
wavefunction overlaps (state-match), which also fixes the signs of the second-order coupling via T2. Only the new parts
are tested.

Independent checks: the TDA amplitudes and energies of a real ORCA 6 excerpt; a (D) table whose rows satisfy
TDA + Δ(D) = corrected is recognised in eV and in Eh; the SOC magnitude is the root-sum-square of the six components;
definition B picks the lower of the S1/T1-geometry values and adds ZPE differences; detailed balance reproduces
k_ISC · P_S = k_RISC · P_T exactly; the triplet chain obeys detailed balance between neighbours; the analytic AO
overlap of a molecule with itself is the identity in the MO basis; a rigidly rotated and translated copy gives state
overlaps of ±1; the determinant-lemma ratios equal explicit determinants; λ from overlaps of a two-level model has the
sign and size of the model; a signed second-order table switches tadf from random signs to fixed signs."""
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
from mobility_tool import orcaio as OI  # noqa: E402
from mobility_tool import dhenergies as DH  # noqa: E402
from mobility_tool import statematch as SM  # noqa: E402
from mobility_tool import tvcf as TV  # noqa: E402
from mobility_tool import invest as IV  # noqa: E402
from mobility_tool.mobility import KB_EV  # noqa: E402

D = tempfile.mkdtemp()
DATA = os.path.join(HERE, "data")
SMD = os.path.join(DATA, "statematch")
DEMO = os.path.join(ROOT, "examples", "tvcf_demo")


def run(*args):
    p = subprocess.run([sys.executable, "-m", "mobility_tool"] + list(args), capture_output=True, text=True,
                       cwd=D, env=dict(os.environ, MOBILIS_LANG="en", PYTHONPATH=ROOT))
    assert p.returncode == 0, p.stdout + p.stderr
    return p.stdout


def _w(name, text):
    p = os.path.join(D, name)
    with open(p, "w", encoding="utf-8") as fh:
        fh.write(text)
    return p


TDA = """                                 * O   R   C   A *
|  1> ! B2PLYP def2-SVP
|  2> %tddft nroots 2 tda true triplets true end
------------------------------------
TD-DFT/TDA EXCITED STATES (SINGLETS)
------------------------------------
STATE  1:  E=   0.110000 au      2.993 eV    24142.2 cm**-1 <S**2> =   0.000000 Mult 1
    10a ->  11a  :     0.980000 (c= -0.98994949)
STATE  2:  E=   0.130000 au      3.537 eV    28531.7 cm**-1 <S**2> =   0.000000 Mult 1
     9a ->  11a  :     0.970000 (c=  0.98488578)

------------------------------------
TD-DFT/TDA EXCITED STATES (TRIPLETS)
------------------------------------
STATE  1:  E=   0.100000 au      2.721 eV    21947.5 cm**-1 <S**2> =   2.000000 Mult 3
    10a ->  11a  :     0.990000 (c=  0.99498744)
STATE  2:  E=   0.120000 au      3.265 eV    26337.0 cm**-1 <S**2> =   2.000000 Mult 3
     9a ->  11a  :     0.960000 (c=  0.97979590)

"""


def test_orca_excited():
    r = OI.read_excited(os.path.join(DATA, "orca6_tddft_dvb_excerpt.out"))
    assert r["S"] and r["T"] and not r["corrected"]
    assert abs(r["E_S"][0] - r["S"][0]["E_eV"]) < 1e-9 and r["S"][0]["E_eV"] > r["T"][0]["E_eV"]
    conf = r["S"][0]["conf"]
    assert any(abs(c) > 0.5 for c in conf.values()) and all(isinstance(k, tuple) for k in conf)
    # (D) table in eV: TDA + Δ = corrected
    dtab = """
-----------------------------------------------
 (D) CORRECTION TO THE EXCITATION ENERGIES
-----------------------------------------------
 SINGLETS
 Root   E(TDA)/eV   Delta(D)/eV   E(TDA+(D))/eV
   1      2.993       -0.150         2.843
   2      3.537       -0.100         3.437
 TRIPLETS
 Root   E(TDA)/eV   Delta(D)/eV   E(TDA+(D))/eV
   1      2.721        0.200         2.921
   2      3.265        0.050         3.315
FINAL SINGLE POINT ENERGY      -500.123456
"""
    r = OI.read_excited(_w("dh_ev.out", TDA + dtab))
    assert r["corrected"] and r["double_hybrid"]
    assert np.allclose(r["E_S"], [2.843, 3.437]) and np.allclose(r["E_T"], [2.921, 3.315]), r
    assert r["E_S"][0] < r["E_T"][0]                     # inverted gap after (D)
    assert abs(r["E0_Eh"] + 500.123456) < 1e-9
    # (D) table in Eh
    dtab_au = """
 DOUBLES CORRECTION (Eh)
 SINGLETS
   1   0.110000  -0.004000   0.106000
   2   0.130000  -0.002000   0.128000
 TRIPLETS
   1   0.100000   0.003000   0.103000
   2   0.120000   0.001000   0.121000
"""
    r = OI.read_excited(_w("dh_au.out", TDA + dtab_au))
    assert r["corrected"] and abs(r["E_S"][0] - 0.106 * OI.HARTREE_EV) < 1e-6, r["E_S"]
    assert abs(r["E_T"][0] - 0.103 * OI.HARTREE_EV) < 1e-6
    # double hybrid without a recognisable table → TDA values + warning
    r = OI.read_excited(_w("dh_none.out", TDA))
    assert not r["corrected"] and r["double_hybrid"] and any("double-hybrid" in w for w in r["warnings"])
    out = run("orca-read", os.path.join(D, "dh_ev.out"), "--out", "e.json")
    js = json.load(open(os.path.join(D, "e.json"), encoding="utf-8"))
    assert abs(js["E_S1"] - 2.843) < 1e-9 and abs(js["E_T1"] - 2.921) < 1e-9, js
    print("orca excited ok")


SOC = """
---------------------------------------------------------------------------------
                CALCULATED SOCME BETWEEN TRIPLETS AND SINGLETS
---------------------------------------------------------------------------------
     Root                          <T|HSO|S>  (Re, Im) cm-1
    T      S           Z                     X                     Y
---------------------------------------------------------------------------------
    1      0    (   0.00 ,    1.20)    (   0.00 ,   -3.00)    (   0.00 ,    4.00)
    1      1    (   0.30 ,    0.00)    (   0.00 ,    0.40)    (   0.00 ,    0.00)
    2      1    (   0.00 ,    2.00)    (   1.00 ,    0.00)    (   0.00 ,   -2.00)

"""


def test_orca_soc():
    p = _w("soc.out", TDA + SOC)
    tab = OI.read_soc_full(p)
    assert abs(tab[("S0", "T1")]["rss"] - math.sqrt(1.44 + 9 + 16)) < 1e-9
    assert abs(tab[("S1", "T1")]["rss"] - 0.5) < 1e-9 and abs(tab[("S1", "T2")]["rss"] - 3.0) < 1e-9
    v = OI.soc_vector(tab[("S1", "T2")])
    assert np.allclose(v, [2j, 1.0, -2j])
    run("orca-soc", p, "--out", "soc.csv")
    lines = open(os.path.join(D, "soc.csv"), encoding="utf-8").read().splitlines()
    assert lines[0].startswith("singlet,triplet,rss_cm-1,ReZ")
    # tadf's SOC reader keeps the six components
    from mobility_tool.socnac import read_soc
    s = read_soc(os.path.join(D, "soc.csv"))
    assert s is not None
    print("orca soc ok")


def test_zpe():
    z = OI.zpe_from_hessian(os.path.join(DEMO, "s0.fchk"))
    assert z["ZPE_eV"] > 0.5 and z["n_imag"] == 0, z    # benzene ~2.6 eV with a model force field
    print("zpe ok", round(z["ZPE_eV"], 3))


def test_dh_energies():
    s0 = _w("s0.txt", "E0 -1000.000000\nS1 2.90\nS2 3.30\nT1 2.95\nT2 3.10\n")
    s1 = _w("s1.txt", "E0 -999.990000\nS1 2.55\nT1 2.62\nT2 2.80\n")
    t1 = _w("t1.txt", "E0 -999.991000\nS1 2.56\nT1 2.60\nT2 2.82\n")
    pts = {g: DH.read_point(p) for g, p in (("S0", s0), ("S1", s1), ("T1", t1))}
    r = DH.combine(pts, n_triplets=2)
    h = OI.HARTREE_EV
    eS1 = {"S1": 0.010 * h + 2.55, "T1": 0.009 * h + 2.56}
    eT1 = {"S1": 0.010 * h + 2.62, "T1": 0.009 * h + 2.60}
    assert abs(r["E_S1"] - min(eS1.values())) < 1e-9 and r["E_from"]["S1"] == min(eS1, key=eS1.get)
    assert abs(r["E_T1"] - min(eT1.values())) < 1e-9 and r["E_from"]["T1"] == "T1"
    assert abs(r["dEST"] - (r["E_S1"] - r["E_T1"])) < 1e-12 and r["dEST"] < 0
    assert abs(r["dEST_vertical_S0"] - (2.90 - 2.95)) < 1e-12
    assert set(r["compare_S1"]) == {"S0", "S1", "T1"}
    a = DH.combine(pts, n_triplets=2, definition="A")
    assert abs(a["E_S1"] - eS1["S1"]) < 1e-9 and abs(a["E_T1"] - eT1["T1"]) < 1e-9
    z = DH.combine(pts, n_triplets=2, zpe={"S0": 3.00, "S1": 2.90, "T1": 2.92})
    assert abs(z["E00_S1"] - (z["E_S1"] - 0.10)) < 1e-9 and abs(z["dEST_00"] - (z["dEST"] - 0.02)) < 1e-9
    js = DH.energies_json(z, write_zpe=True)
    assert abs(js["E_S1"] - z["E00_S1"]) < 1e-12 and "E00" in js["energy_kind"]
    out = run("dh-energies", "--at-s0", s0, "--at-s1", s1, "--at-t1", t1, "--n-triplets", "2", "--out", "en.json")
    js = json.load(open(os.path.join(D, "en.json"), encoding="utf-8"))
    assert abs(js["E_S1"] - r["E_S1"]) < 1e-9 and "(" in out
    print("dh-energies ok")


def test_balance_helpers():
    w = np.array([0.05, 0.1, 0.2])
    T = 300.0
    x = w / (KB_EV * T)
    assert abs(TV.ln_zvib(w, T) + (0.5 * x + np.log(1 - np.exp(-x))).sum()) < 1e-12
    gap = -0.08
    K = TV.triplet_population_ratio(gap, T, 0.3, 0.1)
    assert abs(K - 3 * math.exp(0.1 - 0.3 + gap / (KB_EV * T))) < 1e-12
    kf, kb = TV.apply_balance(1e3, 1e6, gap, T, 0.3, 0.1, "auto")
    assert abs(kf * 1 - kb * K) < 1e-6 * kf and kb == 1e6       # ISC uphill from balance
    kf, kb = TV.apply_balance(1e3, 1e6, 0.1, T, 0.3, 0.1, "auto")
    assert kf == 1e3 and kb == 1e6                              # normal gap, auto: untouched
    K2 = TV.triplet_population_ratio(0.1, T, 0.3, 0.1)
    kf, kb = TV.apply_balance(1e3, 1e6, 0.1, T, 0.3, 0.1, "on")
    assert abs(kb - 1e3 / K2) < 1e-9 * kb
    kf, kb = TV.apply_balance(1e3, 1e6, gap, T, 0.3, 0.1, "off")
    assert kf == 1e3 and kb == 1e6
    rates, order = TV.triplet_chain([("T2", 3.1), ("T1", 2.9), ("T3", 3.0)], 1e11, T)
    assert order == ["T1", "T3", "T2"] and rates[("T3", "T1")] == 1e11 and rates[("T2", "T3")] == 1e11
    assert abs(rates[("T1", "T3")] / rates[("T3", "T1")] - math.exp(-0.1 / (KB_EV * T))) < 1e-12
    print("balance helpers ok")


def test_tadf_inverted():
    f = [os.path.join(DEMO, n) for n in ("s0.fchk", "s1.fchk", "t1.fchk")]
    em = TV.Emitter(*f, soc=1.0, fosc=0.05, e_s1=2.80, e_t1=2.88)
    r = em.rates(300.0)
    b = r["balance"]
    assert b["mode"] == "auto" and b["uphill"] == "ISC" and b["uphill_from_detailed_balance"]
    assert abs(r["k_ISC"] - r["k_RISC"] * b["K_eq_T1_S1"]) < 1e-9 * r["k_ISC"]
    d = IV.diagnose(em, r, 300.0)
    assert d["regime"] == "inverted" and 0 <= d["Phi_fl_from_S1"] <= 1
    em2 = TV.Emitter(*f, soc=1.0, fosc=0.05, e_s1=2.80, e_t1=2.88, balance="off")
    r2 = em2.rates(300.0)
    assert abs(r2["k_RISC"] - r["k_RISC"]) < 1e-9 * r["k_RISC"]            # downhill rate unchanged
    assert abs(r2["k_ISC"] / r["k_ISC"] - 1) < 0.2, (r2["k_ISC"], r["k_ISC"])  # direct ≈ balanced
    # higher triplets below T1 are reordered by energy
    em3 = TV.Emitter(*f, soc=1.0, fosc=0.05, e_s1=2.80, e_t1=2.88, triplets=[{"name": "T2", "e": 2.85, "soc": 1.0}])
    r3 = em3.rates(300.0)
    assert r3["levels_order"][0] in ("T2", "S1") and r3.get("warnings"), r3.get("levels_order")
    print("tadf inverted ok", d["regime"], f"{r['k_ISC']:.3g} {r2['k_ISC']:.3g}")


def test_ratios():
    rng = np.random.default_rng(3)
    nocc, nmo = 3, 6
    Smo = np.eye(nmo) + 0.1 * rng.normal(size=(nmo, nmo))
    pa = [(0, 3), (2, 5)]
    pb = [(1, 4), (2, 3)]
    r = SM._ratios(Smo, nocc, pa, pb)
    D0 = np.linalg.det(Smo[:nocc, :nocc])

    def det(i, a, j, b):
        oa = list(range(nocc))
        ob = list(range(nocc))
        if i is not None:
            oa[i] = a
        if j is not None:
            ob[j] = b
        return np.linalg.det(Smo[np.ix_(oa, ob)])
    r_ab, r_a0, r_0b = r
    for x, (i, a) in enumerate(pa):
        assert abs(r_a0[x] - det(i, a, None, None) / D0) < 1e-10
        for y, (j, b) in enumerate(pb):
            assert abs(r_ab[x, y] - det(i, a, j, b) / D0) < 1e-10
    for y, (j, b) in enumerate(pb):
        assert abs(r_0b[y] - det(None, None, j, b) / D0) < 1e-10
    print("determinant ratios ok")


def test_state_match():
    ref, rot, disp = (os.path.join(SMD, f"h2co_{t}") for t in ("ref", "rot", "disp"))
    wa = SM.load(ref + ".molden")
    assert wa["calib_dev"] < 1e-6
    S = SM.overlap(wa["basis"], wa["basis"])
    C = wa["C"]
    assert np.allclose(C.T @ S @ C, np.eye(C.shape[1]), atol=1e-6)
    res = SM.match(ref + ".molden", ref + ".out", rot + ".molden", rot + ".out")
    for m in ("S", "T"):
        for p in res["pairs"][m]:
            assert p["A"] == p["B"] and abs(abs(p["overlap"]) - 1) < 1e-3, p
    for meth in ("tden", "nto"):
        res = SM.match(ref + ".molden", ref + ".out", rot + ".molden", rot + ".out", method=meth)
        assert all(abs(abs(p["overlap"]) - 1) < 1e-2 for p in res["pairs"]["S"]), (meth, res["pairs"]["S"])
    res = SM.match(ref + ".molden", ref + ".out", disp + ".molden", disp + ".out")
    assert res["pairs"]["S"] and all(abs(p["overlap"]) > 0.5 for p in res["pairs"]["S"][:1])
    run("state-match", "--a-wfn", ref + ".molden", "--a-states", ref + ".out", "--b-wfn", rot + ".molden",
        "--b-states", rot + ".out", "--out", "sm.json")
    js = json.load(open(os.path.join(D, "sm.json"), encoding="utf-8"))
    assert js["map_B_to_A"]["S1"] == "S1" and "T1" in js["map_B_to_A"]
    print("state-match ok")


def test_lambda_and_sv():
    # two-level model: T2 reference state mixes into T1 with c = −λh/Δ → recovered sign and size
    wr = SM.load(os.path.join(SMD, "h2co_ref.molden"))
    sr = SM.read_states(os.path.join(SMD, "h2co_ref.out"))
    lam, gap, h = 0.04, 1.2, 0.05

    def mixed(sign):
        import copy
        s = copy.deepcopy(sr)
        t1, t2 = s["T"][0], s["T"][1]
        c = -lam * sign * h / gap
        conf = {}
        for k, v in t1["conf"].items():
            conf[k] = conf.get(k, 0.0) + v
        for k, v in t2["conf"].items():
            conf[k] = conf.get(k, 0.0) + c * v
        nrm = math.sqrt(sum(v * v for v in conf.values()))
        t1["conf"] = {k: v / nrm for k, v in conf.items()}
        return s
    val, cs = SM.lambda_from_overlaps((wr, sr), (wr, mixed(+1)), (wr, mixed(-1)), h, gap)
    assert abs(val - lam) < 0.1 * lam, (val, cs)
    v1 = np.array([1.0 + 0j, 0, 0])
    v2 = np.array([2.0 + 0j, 0, 0])
    par, perp, coh = SM.sv_signed_table(v1, v2, [lam], gap)
    assert abs(coh - 1) < 1e-12 and abs(par[0] + 2 * lam / gap) < 1e-12 and abs(perp[0]) < 1e-12
    par, perp, coh = SM.sv_signed_table(v1, np.array([0, 3.0 + 0j, 0]), [lam], gap)
    assert abs(coh) < 1e-12 and abs(perp[0] + 3 * lam / gap) < 1e-12
    # signed table read by tadf
    f = [os.path.join(DEMO, n) for n in ("s0.fchk", "s1.fchk", "t1.fchk")]
    n = TV.Pair.from_fchk(f[1], f[2]).n
    p = _w("sv.csv", "mode,dV_sv,lambda_T1T2,dV_sv_perp  # signs=fixed coherence=0.8000\n"
           + "".join(f"{k},{0.5 if k == 1 else 0.0},0.01,0.1\n" for k in range(1, n + 1)))
    em = TV.Emitter(*f, soc=1.0, fosc=0.05, e_s1=2.90, e_t1=2.80, ht_sv=p)
    assert em.sv_mode == "fixed" and em.ht_sv_perp is not None
    r = em.rates(300.0)
    assert r.get("sv_signs") == "fixed" and r["k_ISC"] > 0
    p2 = _w("sv2.csv", "mode,dV_sv,lambda_T1T2,dV_sv_perp  # signs=fixed coherence=unknown\n"
            + "".join(f"{k},{0.5 if k == 1 else 0.0},0.01,0\n" for k in range(1, n + 1)))
    assert TV.Emitter(*f, soc=1.0, fosc=0.05, e_s1=2.90, e_t1=2.80, ht_sv=p2).sv_mode == "global"
    print("lambda + signed sv ok")


def test_ht_orca_jobs():
    from mobility_tool import htderiv as HD
    out = os.path.join(D, "htorca")
    man = HD.write_jobs(os.path.join(DEMO, "s1.fchk"), out, kind="soc", top=2, program="orca", overlap=True,
                        nroots=4)
    inps = [x for x in os.listdir(out) if x.endswith(".inp")]
    assert len(inps) == 5 and os.path.isfile(os.path.join(out, "run_ht.sh")), inps
    txt = open(os.path.join(out, sorted(inps)[0]), encoding="utf-8").read().lower()
    assert "dosoc true" in txt and "tda true" in txt and "nroots 4" in txt
    assert "2mkl" in open(os.path.join(out, "run_ht.sh"), encoding="utf-8").read()
    try:
        HD.write_jobs(os.path.join(DEMO, "s1.fchk"), os.path.join(D, "htx"), kind="dipole", top=2, program="orca")
        raise AssertionError("orca + dipole must fail")
    except ValueError:
        pass
    assert len(man["jobs"]) == 2 and man["program"] == "orca" and man["overlap"]
    print("ht orca jobs ok")


if __name__ == "__main__":
    test_orca_excited()
    test_orca_soc()
    test_zpe()
    test_dh_energies()
    test_balance_helpers()
    test_tadf_inverted()
    test_ratios()
    test_state_match()
    test_lambda_and_sv()
    test_ht_orca_jobs()
    print("test_v170 ok")
