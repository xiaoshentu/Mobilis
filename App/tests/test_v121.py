# -*- coding: utf-8 -*-
"""v1.71.0: screen (rule-based screening), bench-ref (literature reference data) and the screened ω tuning
(omega-gen --eps, omega-read --j-form).

Independent checks: derived ΔE_ST, EL estimate and near-triplet flag; rules with unknown quantities are reported
and fail only with --strict; the tadf-single-layer preset selects the expected molecules; JSON outputs of ct-number
and multipole are collected by name. The reference data of Mondal 2021 satisfy IE_tot = IE0 + ΔIE_elec − IE_ind − 2σ
and EA_tot = EA0 + ΔEA_elec + EA_ind + 2σ within 0.011 eV for all 12 materials; feeding the published simulation
back gives zero error against it and the published statistics against experiment (IE: R² ≈ 0.9 with UPS/PESA).
omega-gen --eps writes a generic PCM with Eps / EpsInf after the geometry; omega-read --j-form l1 uses |J_IP| + |J_EA|."""
import csv
import json
import os
import subprocess
import sys
import tempfile
from pathlib import Path

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
sys.path.insert(0, ROOT)
sys.path.insert(0, HERE)
os.environ["PYTHONIOENCODING"] = "utf-8"  # _WINENV
os.environ.setdefault("MOBILIS_LANG", "en")
os.environ.setdefault("MPLBACKEND", "Agg")
TMP = Path(tempfile.mkdtemp())


def _run(args, lang="en", cwd=None):
    env = dict(os.environ, MOBILIS_LANG=lang, PYTHONIOENCODING="utf-8", MPLBACKEND="Agg")
    p = subprocess.run([sys.executable, "-m", "mobility_tool"] + args, cwd=cwd or ROOT, capture_output=True, text=True,
                       encoding="utf-8", env=env, timeout=600)
    return p

from mobility_tool import benchref as BR  # noqa: E402
from mobility_tool import screen as SC  # noqa: E402


def table(path):
    rows = [
        ["name", "IE", "EA", "S1", "T1", "T2", "CT_S1", "CT_T1", "CT_T2", "dipole"],
        ["good", 5.9, 2.3, 2.60, 2.55, 2.65, 0.95, 0.90, 0.20, 0.1],
        ["noTn", 5.9, 2.3, 2.60, 2.55, 3.20, 0.95, 0.90, 0.20, 0.1],
        ["bigST", 5.8, 2.4, 2.80, 2.40, 2.75, 0.90, 0.10, 0.10, 0.2],
        ["deepIE", 6.6, 2.3, 2.60, 2.56, 2.62, 0.95, 0.95, 0.10, 0.0],
        ["polar", 5.9, 2.3, 2.60, 2.55, 2.62, 0.95, 0.90, 0.20, 5.0],
        ["partial", 5.9, "", 2.60, 2.55, "", 0.95, 0.20, "", ""],
    ]
    with open(path, "w", newline="") as fh:
        csv.writer(fh).writerows(rows)
    return path


def test_screen():
    rows = SC.read_table(table(TMP / "mols.csv"))
    for r in rows.values():
        SC.derive(r, 0.266, 0.1, 0.5)
    assert abs(rows["good"]["dest"] - 0.05) < 1e-9 and rows["good"]["tn_ok"] == 1.0
    assert rows["noTn"]["tn_ok"] == 0.0 and abs(rows["good"]["el_nm"] - 1239.84198 / 2.334) < 1e-6
    rules = [SC.parse_rule(x) for x in SC.PRESETS["tadf-single-layer"]]
    res = {r["name"]: r for r in SC.apply_rules(rows, rules)}
    assert res["good"]["pass"] and not res["noTn"]["pass"] and not res["bigST"]["pass"]
    assert not res["deepIE"]["pass"] and not res["polar"]["pass"]
    assert res["partial"]["pass"] and "ea" in res["partial"]["unknown"]
    strict = {r["name"]: r for r in SC.apply_rules(rows, rules, strict=True)}
    assert not strict["partial"]["pass"]
    ranked = SC.rank(list(res.values()), "dest")
    assert ranked[0]["pass"]
    try:
        SC.parse_rule("IE=6")
        raise AssertionError("bad rule accepted")
    except ValueError:
        pass
    # collect JSON outputs by name
    d = TMP / "js"
    d.mkdir(exist_ok=True)
    json.dump({"states": [{"label": "S1", "E_eV": 2.5, "CT": 0.9, "f": 0.01},
                          {"label": "T1", "E_eV": 2.45, "CT": 0.85}]}, open(d / "molA_ct.json", "w"))
    json.dump({"dipole_D": 0.3, "theta_normal_DA": -12.0}, open(d / "molA_multipole.json", "w"))
    c = SC.collect([str(d)])
    assert c["molA"]["s1"] == 2.5 and c["molA"]["ct_t1"] == 0.85 and c["molA"]["dipole"] == 0.3
    print("screen ok")


def test_benchref():
    d = BR.DATASETS["mondal2021"]["data"]
    for i in range(12):
        ie = d["IE0"][i] + d["dIE_elec"][i] - d["IE_ind"][i] - 2 * d["sigma_h_sim"][i]
        ea = d["EA0"][i] + d["dEA_elec"][i] + d["EA_ind"][i] + 2 * d["sigma_e_sim"][i]
        assert abs(ie - d["IE_tot_sim"][i]) < 0.011 and abs(ea - d["EA_tot_sim"][i]) < 0.011, i
    names = BR.DATASETS["mondal2021"]["names"]
    res = {BR.norm(n): (n, {"IE_solid": d["IE_tot_sim"][k], "sigma_h": d["sigma_h_sim"][k]}) for k, n in enumerate(names)}
    cmp = BR.compare("mondal2021", res)
    assert cmp["IE_solid"]["vs_lit_sim"]["MAE"] < 1e-12
    assert cmp["IE_solid"]["vs_exp"]["n"] == 12 and cmp["IE_solid"]["vs_exp"]["pearson"] > 0.9
    assert cmp["sigma_h"]["vs_exp"]["n"] == 9
    s = BR.DATASETS["scherer2024"]["data"]
    from scipy.stats import pearsonr
    assert pearsonr(s["dn_exp"], s["dn_sim"])[0] > 0.8
    print(f"bench-ref: IE published vs exp. Pearson {cmp['IE_solid']['vs_exp']['pearson']:.3f}")


def fake_omega_out(path, w):
    # J minimal near ω = 0.02 for l1 by construction
    def sec(q, m, e, homo):
        return (f"\n Initial command:\n Charge = {q} Multiplicity = {m}\n SCF Done:  E(RwB97XD) =  {e:.8f}     A.U.\n"
                f" Alpha  occ. eigenvalues --   -0.50000  {homo:.5f}\n Alpha virt. eigenvalues --    0.10000\n"
                " Normal termination of Gaussian 16\n")
    ip = 6.0 / 27.211386245988
    ea = 2.5 / 27.211386245988
    d = (w - 0.02) * 2.0
    txt = sec(0, 1, -1000.0, -ip + d) + sec(1, 2, -1000.0 + ip, -0.6) + sec(-1, 2, -1000.0 - ea, -ea - d)
    Path(path).write_text(txt)


def test_omega():
    from mobility_tool import omegatune as OT
    sym = ["H", "H"]
    X = np.array([[0, 0, 0], [0, 0, 0.74]])
    files = OT.write_omega(str(TMP / "om"), "h2", sym, X, [0.01, 0.02], eps=3.0)
    txt = (TMP / "om" / "h2" / files[0]).read_text()
    assert "scrf=(pcm,solvent=generic,read)" in txt and "eps=3\nepsinf=3\n" in txt
    assert txt.count("--Link1--") == 2 and txt.count("eps=3") == 3
    plain = OT.write_omega(str(TMP / "om2"), "h2", sym, X, [0.01])
    assert "eps=" not in (TMP / "om2" / "h2" / plain[0]).read_text()
    d = TMP / "omr"
    d.mkdir(exist_ok=True)
    for w in (0.00, 0.01, 0.02, 0.03, 0.04):
        fake_omega_out(d / f"h2_w{int(round(w * 1e4)):04d}.log", w)
    r1 = OT.read_omega(str(d), j_form="l1")
    r2 = OT.read_omega(str(d))
    k = [x["omega"] for x in r1].index(0.02)
    assert abs(r1[k]["J"] - (abs(r1[k]["J_IP"]) + abs(r1[k]["J_EA"]))) < 1e-12
    assert abs(r2[k]["J"] - np.hypot(r2[k]["J_IP"], r2[k]["J_EA"])) < 1e-12
    best = OT.optimal_omega(r1)
    assert abs(best["omega"] - 0.02) < 0.006, best
    p = _run(["omega-read", str(d), "--j-form", "l1", "--out", str(TMP / "omr_out")])
    assert p.returncode == 0, p.stderr
    p = _run(["omega-gen", str(Path(ROOT) / "examples" / "benzene.xyz"), "--name", "bz", "--eps", "3",
              "--omegas", "0.01,0.02", "--outdir", str(TMP / "omg")])
    assert p.returncode == 0, p.stderr
    assert "generic" in p.stdout
    print("omega --eps / --j-form ok")


def test_cli():
    p = _run(["screen", "--table", str(table(TMP / "m2.csv")), "--preset", "tadf-single-layer", "--el-shift", "0.266",
              "--out", str(TMP / "sc")])
    assert p.returncode == 0, p.stderr
    rows = list(csv.DictReader(open(TMP / "sc.csv")))
    assert {r["name"] for r in rows if r["pass"] == "1"} == {"good", "partial"} and (TMP / "sc.png").exists()
    res = TMP / "mine.csv"
    res.write_text("name,IE_solid,sigma_h\nCBP,6.2,0.10\nNPB,5.4,0.09\nTCTA,5.7,0.12\nmCP,6.0,0.13\n")
    p = _run(["bench-ref", "--results", str(res), "--out", str(TMP / "br")])
    assert p.returncode == 0, p.stderr
    assert "IE_solid" in p.stdout and (TMP / "br.png").exists()
    p = _run(["bench-ref", "--list", "--write", str(TMP / "refs")])
    assert p.returncode == 0 and (TMP / "refs" / "ref_mondal2021.csv").exists()
    z = _run(["--lang", "zh", "screen", "--table", str(TMP / "m2.csv"), "--preset", "tadf-single-layer",
              "--out", str(TMP / "scz")])
    assert z.returncode == 0 and "通过" in z.stdout, z.stdout + z.stderr
    bad = _run(["screen", "--table", str(TMP / "m2.csv"), "--preset", "nope"])
    assert bad.returncode != 0
    print("screen / bench-ref commands ok")


def main():
    test_screen()
    test_benchref()
    test_omega()
    test_cli()


if __name__ == "__main__":
    main()
    print("test_v121 ok")
