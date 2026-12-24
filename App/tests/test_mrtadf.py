# -*- coding: utf-8 -*-
"""v2.25: tools for multi-resonance TADF series. Synthetic outputs with known answers:
- the (D) table under the plain header 'Contributions to the (D) correction(s)' is read (it was skipped: (D) taken as
  absent and uncorrected triplets reported), other headers unchanged;
- (D) terms in eV add up to the correction;
- several functionals: definition B gaps, differences, errors against experiment, gaps inverted with one method only,
  H→L triplet against lowest triplet, following by character;
- risc-rank: SOC assigned by character, constant shift keeps the order by ΔE_ST, random errors, figures;
- triplet minima, input check, spin shares, carrier figure, loss waterfall, tracking figure."""
import csv
import json
import os
import subprocess
import sys
import tempfile

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
sys.path[:0] = [ROOT, HERE]
os.environ["MOBILIS_LANG"] = "en"
os.environ.setdefault("MPLBACKEND", "Agg")
import mrtadf_data as X  # noqa: E402
from mobility_tool import dhcheck, dhmethods as M, orcaio as O, riscsets as R, spinfrag, tripletmin  # noqa: E402

D = os.environ.get("MRTADF_KEEP") or tempfile.mkdtemp()


def w(name, text):
    p = os.path.join(D, name)
    os.makedirs(os.path.dirname(p), exist_ok=True)
    with open(p, "w", encoding="utf-8") as fh:
        fh.write(text)
    return p


def cli(*a, ok=True, lang="en"):
    env = dict(os.environ, PYTHONPATH=ROOT, MOBILIS_LANG=lang, PYTHONIOENCODING="utf-8")
    r = subprocess.run([sys.executable, "-m", "mobility_tool", *map(str, a)], cwd=D, env=env, capture_output=True, text=True,
                       encoding="utf-8")
    assert (r.returncode == 0) == ok, r.stdout + r.stderr
    return r.stdout + r.stderr


def test_header():
    S = [(2.90, 3.77, X.HL, X.V_S), (3.25, 4.15, X.H1, X.V_S)]
    T = [(3.05, 2.95, X.HL, X.V_T), (2.88, 3.02, X.H1, X.V_T)]               # (D) reorders the triplets
    e = {}
    for h in ("(D)", "SCS/SOS-CIS(D)", "CIS(D)", "SCS-CIS(D)"):
        r = O.read_excited(w("h.out", X.dh_output(-100.0, S, T, header=h)))
        assert r["corrected"] is True, h
        assert not any("no (D)" in x for x in r["warnings"]), (h, r["warnings"])
        assert [x["root"] for x in r["T"]] == [2, 1], h
        e[h] = [round(x, 4) for x in r["E_T"]]
        assert [round(x["E_TDA_eV"], 3) for x in r["T"]] == [3.02, 2.95], h
    assert len({tuple(v) for v in e.values()}) == 1 and e["(D)"] == [2.88, 3.05], e
    # without any table the state must not be called corrected
    t = X.dh_output(-100.0, S, T).replace("Contributions to the", "Nothing about")
    assert O.read_excited(w("h.out", t))["corrected"] is not True


def test_decomposition():
    p = w("dec.out", X.molecule(0.05)["S1"])
    r = O.read_d_decomposition(p)
    for m in ("S", "T"):
        for x in r[m]:
            assert abs(sum(x["terms"].values()) - x["D"]) < 4e-3, x
    assert abs(r["S"][0]["terms"]["v_ext"] - X.V_S[0] * X.H) < 1e-6      # hartree → eV
    d = M.decompose([("A", p)])[0]
    assert abs(d["dEST"] - 0.05) < 1e-4 and abs(d["dEST_TDA"] - (0.87 - 0.13 + 0.05)) < 2e-3
    assert abs(sum(d["dterms"].values()) - d["dD"]) < 6e-3
    o = cli("dh-decomp", f"A={p}", "--out", "dec")
    assert "A: ΔE_ST +790 meV before → +50 meV" in o, o
    rows = list(csv.DictReader(open(os.path.join(D, "dec.csv"), encoding="utf-8-sig")))
    assert len(rows) >= 2 and os.path.getsize(os.path.join(D, "dec.png")) > 5000 and os.path.exists(os.path.join(D, "dec.pdf"))


def test_plain_layout():
    """Layout of a finished wB2GP-PLYP run: terms in eV, no Triples column, triplets as STATE 5 … 9."""
    a, b = (w(f"pl/P_{g}geom_wB2GP.out", t) for g, t in zip(("S1", "T1"), X.plain_pair()))
    r = O.read_excited(a)
    assert r["corrected"] is True and not any("missing" in x for x in r["warnings"]), r["warnings"]
    assert [x["root"] for x in r["T"]] == [1, 5, 2, 3, 4]
    assert [round(x["E_TDA_eV"], 2) for x in r["T"]] == [2.92, 3.16, 3.00, 3.04, 3.07]
    d = O.read_d_decomposition(b)
    assert d["unit_printed"] == "eV" and len(d["T"]) == 5 and not d["warnings"], d["warnings"]
    for m in ("S", "T"):
        for x in d[m]:
            assert abs(sum(x["terms"].values()) - x["D"]) < 3e-3 and 0.5 < x["terms"]["v_ext"] < 1.0, x
    assert O.read_d_decomposition(w("dec.out", X.molecule(0.05)["S1"]))["unit_printed"] == "Eh"
    # neither unit fits: warning
    q = O.read_d_decomposition(w("bad.out", X.plain_pair()[0].replace("  0.844  ", "  1.044  ")))
    assert any("sum of terms" in x for x in q["warnings"]), q["warnings"]
    # no S0 single point: ΔE_ST from the S1 and T1 geometries
    c = M.compare([{"molecule": "P", "method": "wB2GP", "s1": a, "t1": b}], 3)
    x = c["molecules"]["P"]["methods"]["wB2GP"]
    assert x["zero"] == "S1" and abs(x["dEST"] - (3.10 - min(3.05, 0.012 * X.H + 2.80))) < 1e-3, x["dEST"]
    assert x["dEST_vertical_S0"] is None and "no single point at the S0" in M.markdown(c)
    weak = {k: X.dh_output(-100.0, [(3.55, 4.2, X.HL, X.V_S)], [(3.45, 3.44, X.HL1, X.V_T), (3.61, 3.5, {(0, 0): 0.3, (-2, 0): 0.6}, X.V_T)],
                           plain=True) for k in ("s1", "t1")}
    c = M.compare([{"molecule": "Q", "method": "m", **{k: w(f"wk_{k}.out", t) for k, t in weak.items()}}], 2)
    assert c["kinds"]["HL"]["Q"] == {} and "only 9% H→L" in M.markdown(c)      # no gap from a triplet that is not H→L
    o = cli("dh-energies", "--methods", "pl", "--figure", "--out", "pl.json")
    assert "NaN" not in open(os.path.join(D, "pl.json"), encoding="utf-8").read() and "+50" in o, o


GAPS = {"M1": (0.12, 0.03, 0.10, 8e3), "M2": (0.10, -0.01, 0.07, 3e4), "M3": (0.15, 0.06, 0.13, 2e3), "M4": (0.08, 0.0, 0.05, 6e4)}


def table():
    rows = []
    for n, (g1, g2, ex, k) in GAPS.items():
        for m, g in (("wB2GP-PLYP", g1), ("SOS-wPBEPP86", g2)):
            f = {q.lower(): w(f"mm/{n}_{q}geom_{m}.out", t) for q, t in X.molecule(g, swap=n == "M4", functional=m).items()}
            order = (X.H1, X.HL, X.HL1) if n == "M2" else (X.HL, X.H1, X.HL1)
            soc = w(f"mm/{n}_S1geom_soc.out", X.soc_output((0.9, 0.1, 0.4) if n == "M2" else (0.1, 0.9, 0.4), order))
            rows.append({"molecule": n, "method": m, **f, "soc": soc, "dest_exp": ex, "k_exp": k, "series": "A"})
    return M.write_table(os.path.join(D, "t.csv"), rows)


def test_methods():
    c = M.compare(M.read_table(table()), 3)
    for n, (g1, g2, ex, _) in GAPS.items():
        for m, g in (("wB2GP-PLYP", g1), ("SOS-wPBEPP86", g2)):
            r = c["molecules"][n]["methods"][m]
            hl = r["character"]["HL"]
            de = {"S1": 0.0010 * X.H, "T1": 0.0015 * X.H}
            e_s1 = min(de["S1"] + 2.85, de["T1"] + 2.83)
            e_hl = min(de["S1"] + 2.85 - g, de["T1"] + 2.83 - g)
            assert abs(r["E_S1"] - e_s1) < 2e-3 and abs(hl["E"] - e_hl) < 2e-3, (n, m)
            if n == "M4":                                     # local triplet lowest at the T1 geometry
                assert not hl["is_lowest"] and hl["state"]["T1"] == "T2"
                assert abs(r["E_T1"] - (e_hl - 0.15)) < 2e-3
                t = r["character"]["tracked"]
                assert t[0]["at"] == {"S1": "T2", "T1": "T1"} and t[0]["overlap"] > 0.99, t[0]
            else:
                assert hl["is_lowest"]
    p = [x for x in c["pairs"]["HL"] if x["n"] == 4][0]
    assert abs(abs(p["mean"]) - 0.0925) < 2e-3 and abs(p["sd"] - 0.0126) < 2e-3, p
    er = c["errors"]["lowest"]
    assert er, c["errors"]
    inv = c["inversion"]["HL"]
    assert inv["M2"]["status"] == "some" and inv["M1"]["status"] == "none", inv
    md = M.markdown(c)
    assert "the sign depends on the functional" in md and "contradicts experiment" in md, md
    o = cli("dh-energies", "--methods", "t.csv", "--figure", "--out", "cmp.json")
    for f in ("cmp.json", "cmp.csv", "cmp.md", "cmp_gap.png", "cmp_gap_HL.png", "cmp_levels.png"):
        assert os.path.exists(os.path.join(D, f)), (f, o)
    # folder instead of table; wrong table entries give a clear message
    o = cli("dh-energies", "--methods", "mm", "--out", "scan.json")
    assert "8 sets" in o, o
    w("bad.csv", "molecule,method,s0,s1\nA,B,nofile.out,\n")
    o = cli("dh-energies", "--methods", "bad.csv", ok=False)
    assert "line 2, column s0" in o and "Traceback" not in o, o


def test_tabulated():
    """ΔE_ST values without outputs, mixed basis sets named in the report."""
    p = w("tab.csv", "molecule,method,basis,dest_calc,dest_exp\nA,m1,TZ,0.10,0.16\nA,m2,SV,0.30,0.16\nB,m1,SV,0.04,0.12\nB,m2,SV,0.23,0.12\n")
    c = M.compare(M.read_table(p))
    e = {x["method"]: x for x in c["errors"]["lowest"]}
    assert abs(e["m1"]["mae"] - 0.07) < 1e-9 and abs(e["m2"]["mean"] - 0.125) < 1e-9 and abs(e["average"]["mean"] - 0.0275) < 1e-9
    assert abs(c["pairs"]["lowest"][0]["mean"] + 0.195) < 1e-9 and c["basis_mixed"]["m1"] == {"TZ": ["A"], "SV": ["B"]}
    o = cli("dh-energies", "--methods", "tab.csv", "--figure", "--figure-note", "Draft", "--out", "tab.json")
    assert "basis sets differ" in o and os.path.exists(os.path.join(D, "tab_gap.png")), o


def test_single_and_reference():
    f = [os.path.join(D, "mm", f"M4_{g}geom_wB2GP-PLYP.out") for g in ("S0", "S1", "T1")]
    o = cli("dh-energies", "--at-s0", f[0], "--at-s1", f[1], "--at-t1", f[2], "--by-character", "--out", "e.json")
    assert "is not the lowest triplet" in o, o
    e = json.load(open(os.path.join(D, "e.json")))
    assert e["E_T_HL"] > e["E_T1"] + 0.1
    assert "--at-s0" in cli("dh-energies", ok=False)
    # high-level reference given as a table of vertical energies
    w("ref_s1.csv", "S1 2.80\nT1 2.70\n")
    rows = M.read_table(os.path.join(D, "t.csv"))[:2] + [{"molecule": "M1", "method": "REF", "s1": os.path.join(D, "ref_s1.csv")}]
    c = M.compare(rows, 3, "REF")
    r = c["reference"]["deviations"]["wB2GP-PLYP"]["by_molecule"]["M1"]
    assert abs(r["S1"] - 0.05) < 2e-3 and abs(r["T1"] - 0.03) < 2e-3, r
    assert "REF" in M.markdown(c)


def test_rank():
    js = json.load(open(os.path.join(D, "cmp.json"), encoding="utf-8"))
    sets, kexp, _ = R.sets_from_methods(js)
    for n, x in {m["name"]: m for m in sets["wB2GP-PLYP"]}.items():
        lab = x["source"]["labels"]
        hl = next(k for k in lab if lab[k].startswith("H→L ") and lab[k].split()[0] == "H→L")
        assert abs(x["socs"][hl] - 0.1) < 1e-6, (n, x)          # by character, also where the SOC run orders them otherwise
    sc = R.scan(sets, kexp, [0.0, 0.1, 0.3], (0.1,), noise=0.03, n_mc=200)
    for m, r in sc["sets"].items():
        assert abs(r["rho_gap"]) <= 1 and len(r["rho"]["0.1"]) == 3
        n = r["noise"]["0.1"]
        assert n["p05"] <= n["median"] <= n["p95"]
    assert abs(sc["p_min"] - 1 / 24) < 1e-9
    o = cli("risc-rank", "--methods", "cmp.json", "--shift", "0", "0.3", "0.1", "--noise", "0.013", "--figure", "--exclude",
            "M4=two triplet minima", "--out", "rk")
    assert "two triplet minima" in o and "0.167" in o, o
    for f in ("rk_shift.png", "rk_order.png", "rk_channels.png", "rk.json", "rk.md"):
        assert os.path.exists(os.path.join(D, f)), f
    # single set without the comparison JSON: old call and new options
    w("lv.csv", "S1 2.85\nT1 2.73\nT2 2.90\n")
    w("so.csv", "S1, T1, 0.1\nS1, T2, 0.9\n")
    a = ["risc-rank"] + sum((["--mol", n, "lv.csv", "so.csv"] for n in "ABC"), [])
    cli(*a, "--out", "r1")
    cli(*a, "--k-exp", "A=1e4", "B=2e4", "C=3e4", "--shift", "0", "0.2", "0.1", "--out", "r2")
    assert "at least 3" in cli(*a, "--k-exp", "A=1e4", "--shift", "0", "0.2", ok=False)
    assert "--mol" in cli("risc-rank", ok=False)


def test_minima():
    at = [(6, 0.0, 0.0, 0.0), (6, 1.4, 0.0, 0.0), (8, 2.1, 1.1, 0.0), (1, -0.6, 0.9, 0.0)]
    a2 = [(6, 0.0, 0.0, 0.0), (6, 1.5, 0.0, 0.0), (8, 2.2, 1.1, 0.0), (1, -0.6, 0.9, 0.0)]
    u = w("u.log", X.optimization([0, 0], at, "uks"))
    st = [[(2.9, X.HL), (3.1, X.H1)], [(2.8, X.HL), (3.0, X.H1)], [(2.7, X.H1), (2.9, X.HL)]]
    t = w("t.log", X.optimization(st, a2))
    m = X.molecule(0.12, swap=True)
    r = tripletmin.compare("A", u, t, w("su.out", m["T1"]), w("st.out", m["S1"]))
    d = (0.0010 * X.H + 2.73) - (0.0015 * X.H + 2.56)
    assert r["lower"] == "uks" and abs(r["dE_td_minus_uks_eV"] - d) < 2e-3, r
    assert 0.01 < r["rmsd_heavy_A"] < 0.08 and len(r["track"]) == 3
    assert r["track"][-1]["overlap_first"] < 0.6
    assert any("changed character" in x for x in r["warnings"]), r["warnings"]
    o = cli("triplet-minima", "--mol", "A", u, t, "su.out", "st.out", "--out", "tm")
    assert "UKS geometry is lower" in o and os.path.exists(os.path.join(D, "tm.png")), o
    o = cli("triplet-minima", "--mol", "A", u, t, "--out", "tm2")
    assert "must not be subtracted" in o, o


def test_check():
    geo = "* xyz 0 1\n" + "C 0 0 0\nH 0 0 1.1\nH 1 0 0\nH 0 1 0\nH 0 0 -1\n" * 20 + "*\n"
    good = "! SOS-wPBEPP86 def2-SVP def2/J def2-SVP/C TightSCF\n%maxcore 4000\n%pal nprocs 48 end\n%tddft\n nroots 5\n triplets true\n tda true\nend\n"
    g = w("chk/a.inp", good + geo)
    # Check the full-size estimate under controlled free-space conditions.
    from unittest.mock import patch
    import shutil
    disk=shutil.disk_usage(D)
    with patch.object(shutil,"disk_usage",return_value=disk._replace(free=100*10**9)):
        r = dhcheck.check(g)
    with patch.object(shutil,"disk_usage",return_value=disk._replace(free=5*10**9)):
        assert any(level=="error" and "GB" in msg for level,msg in dhcheck.check(g)["issues"])
    assert not r["issues"], r["issues"]
    assert r["n_o"] == 80 and r["nbf"] == 20 * (14 + 20) and r["n_v"] == 680 - 100
    assert abs(r["iajb_GB"] - (80 * 580) ** 2 * 8 / 1e9) < 1e-6
    # CLI runs against real disk space. Keep the clean fixture small.
    geo = geo.replace(("C 0 0 0\nH 0 0 1.1\nH 1 0 0\nH 0 1 0\nH 0 0 -1\n") * 18, "", 1)
    w("chk/a.inp",good+geo)
    b = w("chk/b.inp.inp", good.replace("SOS-wPBEPP86", "wB2GPPLYP") + geo)
    w("chk/b_job.tmp.3", "x")
    w("chk/b.out", "started")
    q = " ".join(x[1] for x in dhcheck.check(b)["issues"])
    assert "wB2GP-PLYP" in q and "doubled extension" in q and "b_job.tmp.3" in q and "b.out" in q, q
    assert any("multiplicity" in x[1] for x in dhcheck.check(w("chk/c.inp", good + geo.replace("0 1\n", "1 1\n", 1)))["issues"])
    o = cli("dh-check", "chk", "--out", "chk.json")
    assert "3 inputs, 2 with errors" in o and os.path.exists(os.path.join(D, "chk/b_job.tmp.3")), o
    # the reference molecule of the built-in estimate reproduces its own time
    f = dhcheck.REF
    assert abs(dhcheck.estimate(f["n_o"], f["n_v"], f["n_aux"], f["nroots"], f["nprocs"]) - f["seconds"]) < 1e-6


def test_spin():
    at = X.ring(-4.3) + X.ring(0.0) + X.ring(4.3)                      # three rings joined by single bonds
    s = [0.15] * 6 + [0.01] * 6 + [0.04 / 6] * 6
    p = w("an.out", X.ion_output(s, at))
    r = spinfrag.analyse(p)
    sh = r["populations"]["loewdin"]["share"]
    assert len(sh) == 3 and abs(sum(sh.values()) - 1) < 1e-5, sh
    assert abs(max(sh.values()) - 0.90) < 1e-6 and r["populations"]["loewdin"]["N_eff"] < 1.3
    o = cli("spin-frag", f"anion={p}", "--frag", "left=1-6", "core=7-12", "right=13-18", "--out", "sf")
    assert "left 0.90" in o and "right 0.04" in o and "left = 1-6" in o, o
    assert os.path.exists(os.path.join(D, "sf.png"))


def test_figures():
    c = os.path.join(D, "carrier.csv")
    if os.path.exists(c):
        os.remove(c)
    cli("carrier-fig", "carrier.csv", "--template")
    assert "not overwritten" in cli("carrier-fig", "carrier.csv", "--template", ok=False)
    with open(c, "a", encoding="utf-8") as fh:
        fh.write("M1,0.12,0.15,5.61,2.10,0.89,0.06,0.52,0.47,88\nM2,0.10,0.18,5.72,2.25,0.51,0.48,0.90,0.05,96\n"
                 "M3,0.14,,5.55,1.98,,,0.49,0.50,101\n")
    cli("carrier-fig", "carrier.csv", "--out", "carrier.png")
    assert os.path.getsize(os.path.join(D, "carrier.png")) > 10000
    from mobility_tool import series as SR
    js = {"name": "M1", "exp_eqe": 14.0, "eqe": {"q_eff": 0.8, "chi": 1.0, "gamma": 0.9, "eqe": 0.8 * 0.9 * 0.25},
          "optics": {"eta_out": 0.25, "F": 1.1}}
    st = SR.waterfall_steps(js)
    assert abs(st[-1]["after"] - 0.18) < 1e-9
    rt = {"k_r": 1e8, "k_nrS": 1e7, "k_isc": 5e7, "k_risc": 1e5, "k_nrT": 1e3}
    js2 = {"name": "M2", "eqe": {"gamma": 1.0, "rates": rt, "singlet_fraction": 0.25}, "optics": {"eta_out": 0.25, "F": 1.1}}
    from mobility_tool.outcoupling import eta_exc
    e = eta_exc(rt["k_r"], rt["k_nrS"], rt["k_isc"], rt["k_risc"], rt["k_nrT"], 1.1, 0.25)[0]
    assert abs(SR.waterfall_steps(js2)[-1]["after"] - 0.25 * e) < 1e-9
    SR.waterfall_plot([w("M1_oc.json", json.dumps(js)), w("M2_oc.json", json.dumps(js2))], os.path.join(D, "wf.png"))
    cli("state-track", "t.log", "--color-overlap", "--out", "trk")
    assert os.path.exists(os.path.join(D, "trk_overlap.png"))


def test_language():
    from mobility_tool._mrtadf_text import TEXT
    import re
    for k, (zh, en) in TEXT.items():
        assert set(re.findall(r"\{(\w+)", zh)) == set(re.findall(r"\{(\w+)", en)), k
        assert not re.search("[\u4e00-\u9fff]", en), k
    assert "最低三重态" in cli("dh-energies", "--methods", "t.csv", "--out", "zh.json", lang="zh")


if __name__ == "__main__":
    for k, f in list(globals().items()):
        if k.startswith("test_"):
            f()
            print(k, "ok")
