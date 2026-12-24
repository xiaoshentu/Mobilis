# -*- coding: utf-8 -*-
"""v2.3.0: hopping units, reorganization energy and induction.
(1) capped unit fragments (H on every cut bond, X–H length);
(2) unit λ from the atom decomposition: a charge spread over two units gives factors λ_unit/λ_mol = share/p²
    (2, 2 for an even split); a unit without charge takes the factor of an equivalent unit;
(3) apply_unit_lambda: equal λ keep the residue name and scale the film-lambda λ (quantum / classical split kept);
    different λ relabel the units RES_u1, RES_u2 in sites and pairs and copy the gas-phase levels;
(4) film-units --induction on the mCP case (two units): the static part equals the permanent-charge localization
    term of the run without induction; the induction part of a localized charge is negative on average;
(5) film-units --unit-lambda writes <out>_lambda.json that film-kmc reads; --induction with --no-loc is refused."""
import csv
import json
import os
import subprocess
import sys
import tempfile

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
sys.path.insert(0, ROOT)
CASE = os.path.join(ROOT, "mobility_tool", "cases", "mcp")
REF = os.path.join(CASE, "reference")


def run(args, cwd, ok=True):
    r = subprocess.run([sys.executable, "-m", "mobility_tool"] + args, cwd=cwd, capture_output=True, text=True,
                       encoding="utf-8", env=dict(os.environ, MOBILIS_LANG="en", PYTHONPATH=ROOT,
                                                  PYTHONIOENCODING="utf-8", OPENBLAS_NUM_THREADS="1"), timeout=1200)
    if ok:
        assert r.returncode == 0, r.stdout[-2000:] + r.stderr[-2000:]
    return r


def fragments(d):
    from mobility_tool import filmunits as FU
    from mobility_tool.bench import molecule_from_file
    sym, Y = molecule_from_file(os.path.join(HERE, "data", "TAPC_S0_B3LYP.xyz"))
    sym, Y = list(sym), np.asarray(Y)
    us = FU.auto_units(sym, Y)
    B = FU.bonds(sym, Y)
    for idx in us:
        cut = sum(1 for i in idx for j in np.where(B[i])[0] if j not in set(idx))
        s2, X2, n = FU.cap_fragment(sym, Y, idx)
        assert n == cut >= 1 and len(s2) == len(idx) + n and s2[-n:] == ["H"] * n
        for k in range(n):
            dmin = np.min(np.linalg.norm(X2[:len(idx)] - X2[len(idx) + k], axis=1))
            assert abs(dmin - 1.09) < 1e-6, dmin
    files = FU.export_fragments(os.path.join(d, "frag"), {"TAPC": {"symbols": sym, "Y": Y}}, {"TAPC": us})
    assert len(files) == 2 and all(os.path.exists(f) for f in files)


def decomp():
    from mobility_tool import filmunits as FU
    import mobility_tool.decomposition as DEC
    import mobility_tool.gaussian_io as GIO
    sym = ["C"] * 4 + ["N"] * 2
    Y = np.array([[0, 0, 0], [1.4, 0, 0], [5, 0, 0], [6.4, 0, 0], [0.7, 1.2, 0], [5.7, 1.2, 0]], float)
    us = [[0, 1, 4], [2, 3, 5]]
    lam_atoms = {"even": np.array([10, 10, 10, 10, 5, 5.0]), "loc": np.array([20, 20, 0, 0, 10, 0.0])}
    orig = (DEC.decompose_reorg, GIO.read_fchk_hessian)
    try:
        for case, dq in (("even", [0.2, 0.2, 0.2, 0.2, 0.1, 0.1]), ("loc", [0.4, 0.4, 0, 0, 0.2, 0])):
            la = lam_atoms[case]
            atoms = [{"element": s, "lambda_meV": x / 2} for s, x in zip(sym, la)]
            DEC.decompose_reorg = lambda n, i: {"neutral": {"atoms": atoms}, "ion": {"atoms": atoms}}
            GIO.read_fchk_hessian = lambda p: {"coords": Y}
            sp = {"name": "X", "symbols": sym, "Y": Y, "dq": {"cation": np.array(dq)}}
            r = FU.unit_lambda_decomp(sp, us, "n.fchk", "c.fchk", "cation", res="X")
            assert abs(r["lambda_harm_meV"] - la.sum()) < 1e-9
            if case == "even":
                assert np.allclose(r["factors"], [2.0, 2.0]) and np.allclose(r["p"], [0.5, 0.5])
            else:
                assert np.allclose(r["factors"], [1.0, 1.0]) and len(r["notes"]) == 1 and "equivalent" in r["notes"][0]
    finally:
        DEC.decompose_reorg, GIO.read_fchk_hessian = orig


def apply():
    from mobility_tool import filmunits as FU
    units = {"M": [[0], [1]]}
    sites = [{"frame": 0, "res": "M", "mol": k, "unit": k % 2, "parent": k // 2, "pos": np.zeros(3)} for k in range(4)]
    pairs = [{"i": 0, "j": 1, "res_i": "M", "res_j": "M"}, {"i": 1, "j": 2, "res_i": "M", "res_j": "M"}]
    LJ = {"kmc": {"hole": {"lam": {"M": {"q": 0.08, "cl": 0.03, "hw": 0.18}}, "lam_out": 0.05,
                           "gas": {"M": {"IP": 5.5}}}}}
    out = FU.apply_unit_lambda([dict(s) for s in sites], [dict(p) for p in pairs], LJ, {"M": {"factors": [2.0, 2.0]}},
                               units, ["hole"])
    lam = out["kmc"]["hole"]["lam"]["M"]
    assert abs(lam["q"] - 0.16) < 1e-12 and abs(lam["cl"] - 0.06) < 1e-12 and lam["hw"] == 0.18
    assert out["kmc"]["hole"]["lam_out"] == 0.05 and LJ["kmc"]["hole"]["lam"]["M"]["q"] == 0.08
    s2, p2 = [dict(s) for s in sites], [dict(p) for p in pairs]
    out = FU.apply_unit_lambda(s2, p2, LJ, {"M": {"values": [0.20, 0.30]}}, units, ["hole"])
    lam = out["kmc"]["hole"]["lam"]
    assert set(lam) == {"M_u1", "M_u2"} and abs(lam["M_u2"]["q"] + lam["M_u2"]["cl"] - 0.30) < 1e-12
    assert out["kmc"]["hole"]["gas"]["M_u1"]["IP"] == 5.5
    assert [s["res"] for s in s2] == ["M_u1", "M_u2", "M_u1", "M_u2"] and p2[1]["res_i"] == "M_u2"
    out = FU.apply_unit_lambda([dict(s) for s in sites], [dict(p) for p in pairs], None,
                               {"M": {"values": [0.2]}}, units, ["hole"])
    assert out["kmc"]["hole"]["lam"] == {"M": 0.2}


def mcp_spec():
    from mobility_tool import filmexc as FE, filmunits as FU
    sp = FE.load_species(os.path.join(CASE, "mCP"))
    B = FU.bonds(sp["symbols"], sp["Y"])
    nidx = [i for i, x in enumerate(sp["symbols"]) if x == "N"]
    heavy = [i for i, x in enumerate(sp["symbols"]) if x != "H"]
    benz = min(FU._components([i for i in heavy if i not in nidx], B), key=len)
    lab = -np.ones(len(sp["symbols"]), int)
    for u, g in enumerate(sorted(FU._components([i for i in heavy if i not in benz], B), key=min)):
        lab[g] = u
    lab[benz] = 0
    for i, s in enumerate(sp["symbols"]):
        if s == "H":
            lab[i] = lab[int(np.argmax(B[i]))]
    return ";".join(",".join(f"{i + 1}" for i in np.where(lab == u)[0]) for u in range(2))


def cli(d):
    for src, dst in ((os.path.join(REF, "mcp_sd_sites.csv"), "s.csv"), (os.path.join(REF, "mcp_cpl_pairs.csv"), "p.csv")):
        rows = list(csv.DictReader(open(src, encoding="utf-8-sig")))
        last = max(int(r["frame"]) for r in rows)
        w = csv.DictWriter(open(os.path.join(d, dst), "w", newline=""), fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows([dict(r, frame="0") for r in rows if int(r["frame"]) == last])
    g = ["film-units", "--gro", os.path.join(CASE, "md", "mCP_bulk_frames.gro"), "--frames", "1", "--species",
         "mCP=" + os.path.join(CASE, "mCP"), "--sites", "s.csv", "--pairs", "p.csv", "--carriers", "hole",
         "--z-period", "box", "--quiet", "--units", "mCP=" + mcp_spec(), "--radius", "12"]
    run(g + ["--out", "a"], d)
    r = run(g + ["--induction", "--induction-inner", "6", "--unit-lambda", "mCP=0.20,0.26", "--out", "b"], d)
    ra = json.load(open(os.path.join(d, "a.json"), encoding="utf-8"))["report"]["mCP:hole"]
    jb = json.load(open(os.path.join(d, "b.json"), encoding="utf-8"))
    rb = jb["report"]["mCP:hole"]
    assert jb["induction"] and abs(rb["sigma_E_loc_static_meV"] - ra["sigma_E_loc_meV"]) < 0.02 * ra["sigma_E_loc_meV"] + 0.5, \
        (rb, ra)
    assert rb["mean_E_ind_meV"] < 0, rb
    assert "induction of the localized charge" in r.stdout
    lj = json.load(open(os.path.join(d, "b_lambda.json"), encoding="utf-8"))
    assert set(lj["kmc"]["hole"]["lam"]) == {"mCP_u1", "mCP_u2"} and lj["kmc"]["hole"]["gas"]["mCP_u1"]["IP"] == 0.0
    res = {row["res"] for row in csv.DictReader(open(os.path.join(d, "b_sites.csv"), encoding="utf-8"))}
    assert res == {"mCP_u1", "mCP_u2"}
    k = run(["film-kmc", "--sites", "b_sites.csv", "--pairs", "b_pairs.csv", "--lambda-json", "b_lambda.json",
             "--lam-out", "0.02", "--carriers", "hole", "--out", "kb"], d)
    kj = json.load(open(os.path.join(d, "kb.json"), encoding="utf-8"))
    assert kj["parameters"]["hole"]["lam"] == {"mCP_u1": 0.2, "mCP_u2": 0.26}, kj["parameters"]
    r = run(g + ["--induction", "--no-loc", "--out", "c"], d, ok=False)
    assert r.returncode != 0 and "--no-loc" in (r.stdout + r.stderr)
    r = run(g + ["--unit-lambda", "mCP=0.2,0.3,0.4", "--out", "c"], d, ok=False)
    assert r.returncode != 0 and "3 values for 2 units" in (r.stdout + r.stderr)


def main():
    decomp()
    apply()
    with tempfile.TemporaryDirectory() as d:
        fragments(d)
        cli(d)
    print("test_v163 OK")


if __name__ == "__main__":
    main()
