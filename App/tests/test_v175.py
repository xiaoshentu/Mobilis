# -*- coding: utf-8 -*-
"""v2.14.0 crystal-benchmark upgrades. Only the new parts are tested:
- frontier check: lone-pair σ HOMO replaced by the π orbital (pyrazine), near-degenerate π orbitals give an
  effective coupling (benzene), plain HOMO/LUMO unchanged for an ordinary acene;
- CIF disorder: variants and occupancies of a disordered CIF, dimer ensemble ⟨J⟩ / √⟨J²⟩ / σ_st, main variant equal to
  the main-component couplings;
- adaptive EHT scale: built-in = benchmark factors, fit recovers an element coefficient, model JSON accepted;
- ml-calib --cv group and --monotone; crystal-bench D_eff / group columns and the ensemble path;
- cif-audit (English and Chinese, --export-calib) and eht-scale-fit commands."""
import csv
import json
import math
import os
import re
import subprocess
import sys
import tempfile

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
sys.path.insert(0, ROOT)
os.environ.setdefault("MOBILIS_LANG", "en")
D = tempfile.mkdtemp()
HAN = re.compile(r"[一-鿿]")
PENT = os.path.join(ROOT, "examples", "pentacene.cif")


def cli(*args, lang="en"):
    env = dict(os.environ, MOBILIS_LANG=lang, PYTHONIOENCODING="utf-8", MPLBACKEND="Agg")
    r = subprocess.run([sys.executable, "-m", "mobility_tool", *args], cwd=D, capture_output=True, text=True,
                       encoding="utf-8", env=dict(env, PYTHONPATH=ROOT), timeout=900)
    assert r.returncode == 0, r.stderr
    return r.stdout


def ring(elems, r=1.39, rh=2.47, shift=(0, 0, 0)):
    at = []
    for k, e in enumerate(elems):
        a = math.pi / 3 * k
        at.append((e, r * math.cos(a) + shift[0], r * math.sin(a) + shift[1], shift[2]))
        if e == "C":
            at.append(("H", rh * math.cos(a) + shift[0], rh * math.sin(a) + shift[1], shift[2]))
    return at


def disordered_cif():
    """examples/pentacene.cif with H1 disordered between H (0.7, group 1) and F (0.3, group 2) of assembly A."""
    lines = open(PENT, encoding="utf-8").read().splitlines()
    out = []
    for ln in lines:
        out.append(ln)
        if ln.strip() == "_atom_site_occupancy":
            out += ["_atom_site_disorder_assembly", "_atom_site_disorder_group"]
    text = []
    for ln in out:
        t = ln.split()
        if len(t) == 8 and t[-2] in ("Uani", "Uiso"):
            if t[0] == "H1":
                text.append(" ".join(t[:-1] + ["0.70", "A", "1"]))
                text.append(" ".join(["F1", "F"] + t[2:-1] + ["0.30", "A", "2"]))
                continue
            ln = ln + " . ."
        text.append(ln)
    p = os.path.join(D, "pent_dis.cif")
    open(p, "w", encoding="utf-8").write("\n".join(text) + "\n")
    return p


def test_frontier():
    from mobility_tool.eht import auto_couplings, frontier_check, monomer
    pz = ring(["N", "C", "C", "N", "C", "C"])
    m = monomer([a[0] for a in pz], [a[1:] for a in pz])
    c = frontier_check(m, [a[0] for a in pz], [a[1:] for a in pz])
    assert c["hole"]["lone_pair"] and c["hole"]["shift"] == -1 and c["hole"]["pi_char_selected"] > 0.9
    assert not c["electron"]["lone_pair"] and c["electron"]["shift"] == 0
    assert c["electron"]["weights"]["N"] > 0.3
    B = [(a[0], a[1] + 0.8, a[2] + 0.3, a[3] + 3.5) for a in pz]
    assert abs(auto_couplings(pz, B)["hole"]) > 10 * abs(auto_couplings(pz, B, mode="plain")["hole"])
    bz = ring(["C"] * 6)
    m = monomer([a[0] for a in bz], [a[1:] for a in bz])
    c = frontier_check(m, [a[0] for a in bz], [a[1:] for a in bz])
    assert len(c["hole"]["set"]) == 2 and len(c["electron"]["set"]) == 2
    B = [(a[0], a[1] + 0.8, a[2] + 0.3, a[3] + 3.5) for a in bz]
    r = auto_couplings(bz, B)
    assert r["hole_n_orb"] == 2 and r["electron_n_orb"] == 2
    # ordinary acene: auto = plain HOMO/LUMO coupling
    from mobility_tool.crystal import find_molecules, read_cif
    from mobility_tool.workflow import eht_couplings_for_crystal
    crys = read_cif(PENT)
    mols = find_molecules(crys)
    _, old = eht_couplings_for_crystal(crys, mols, 4.0)
    res, new = eht_couplings_for_crystal(crys, mols, 4.0, frontier="auto")
    for g in old:
        for car in ("hole", "electron"):
            assert abs(old[g][car] - new[g][car]) < 1e-6, (g, car)
        assert new[g]["d_min"] > 2.5
    assert res["frontier_notes"] == []
    print("frontier ok")


def test_disorder():
    from mobility_tool import cifdisorder as CD
    from mobility_tool.crystal import find_molecules, read_cif
    from mobility_tool.workflow import eht_couplings_for_crystal
    p = disordered_cif()
    c = read_cif(p)
    assert "F" not in c["symbols"]
    info = c["disorder_info"]
    assert len(info) == 1 and info[0]["assembly"] == "A" and abs(info[0]["groups"]["2"] - 0.3) < 1e-9
    v = CD.variants(info)
    assert [x["label"] for x in v] == ["A1", "A2"] and abs(v[1]["p"] - 0.3) < 1e-9
    c2 = read_cif(p, disorder={"A": "2"})
    assert c2["symbols"].count("F") == c["symbols"].count("H") - c2["symbols"].count("H")
    assert CD.variants(info, min_minor=0.35) == []
    ens = CD.ensemble_couplings(p, frontier="plain")
    _, main = eht_couplings_for_crystal(c, find_molecules(c), 4.0)
    assert set(ens["groups"]) == set(main)
    changed = 0
    for g, r in ens["groups"].items():
        for car in ("hole", "electron"):
            assert abs(r[car + "_main"] - main[g][car]) < 1e-6
            assert r[car + "_rms"] >= abs(r[car]) - 1e-9
            assert abs(r[car + "_rms"] ** 2 - r[car] ** 2 - r[car + "_sd"] ** 2) < 1e-6
            changed += r[car + "_sd"] > 1e-3
    assert changed > 0
    top = max(ens["groups"].values(), key=lambda r: r["hole_rms"])          # one H → F: small change, no sign flip
    assert top["hole_sd"] < 0.1 * top["hole_rms"] and top["hole"] * top["hole_main"] > 0
    assert CD.ensemble_couplings(PENT) is None
    print("disorder ok")


def test_ehtscale():
    from mobility_tool import ehtscale as ES
    k = ES.model_scale(ES.ADAPTIVE_HC4)                 # the built-in model before v2.14.1 (v2.14.1: test_v176)
    assert abs(k["hole"] - 2.87) < 1e-3 and abs(k["electron"] - 2.14) < 1e-3 and not ES.is_unit(k)
    assert abs(ES.factor(k, "hole", {"S": 0.3}, 3.2) - 2.87) < 1e-3
    rng = np.random.default_rng(3)
    rows = []
    for n in range(6):
        for _ in range(6):
            rho = rng.uniform(0, 0.4)
            je = rng.uniform(5, 50)
            jd = je * math.exp(1.0 + 1.5 * rho) * math.exp(rng.normal(0, 0.02))
            rows.append({"name": f"c{n}", "carrier": "hole", "J_eht": je, "J_dft": jd, "weights": {"S": rho, "C": 1 - rho},
                         "d_min": 3.5})
    m = ES.fit(rows, ridge=1e-3, use_distance=False)
    assert abs(m["carriers"]["hole"]["a"]["S"] - 1.5) < 0.1 and abs(m["carriers"]["hole"]["a0"] - 1.0) < 0.05
    assert m["cv"]["hole"]["rmse_ln_cv_group"] < m["cv"]["hole"]["rmse_ln_cv_constant"]
    assert m["cv"]["electron"]["n"] == 0
    path = os.path.join(D, "m.json")
    json.dump(m, open(path, "w"))
    k = ES.parse(path)
    assert abs(ES.factor(k, "hole", {"S": 0.2}) - math.exp(m["carriers"]["hole"]["a0"] + 0.2 * m["carriers"]["hole"]["a"]["S"])) < 1e-9
    coup = {1: {"hole": 10.0, "electron": 5.0, "weights": {"hole": {"S": 0.2}, "electron": {}}, "d_min": 3.6}}
    ES.apply(coup, k)
    assert abs(coup[1]["hole"] - 10.0 * ES.factor(k, "hole", {"S": 0.2})) < 1e-9 and "k_used" in coup[1]
    assert "adaptive" in ES.label(k)
    print("ehtscale ok")


def test_mlcalib():
    from mobility_tool import mlcalib as M
    rng = np.random.default_rng(5)
    path = os.path.join(D, "t.csv")
    with open(path, "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["name", "mu_exp", "mu_calc", "D_eff", "group"])
        for g in range(5):
            off = rng.normal(0, 0.4)
            for i in range(3):
                d = rng.uniform(2, 6)
                calc = 10 ** rng.uniform(-1, 1)
                w.writerow([f"m{g}{i}", calc * 10 ** (off + 0.2 * (d - 4) + rng.normal(0, 0.05)), calc, d, f"F{g}"])
    rep = M.run(path, models=["raw", "scale", "linear", "ridge"], cv="group", monotone="D_eff:+", log=lambda *a: None)
    assert rep["cv"] == "group" and len(set(rep["groups"])) == 5
    for r in rep["models"].values():
        assert "group_cv" in r and r["group_cv"]["rmse"] >= 0
    rep2 = M.run(path, models=["ridge"], monotone="D_eff:-", log=lambda *a: None)
    assert rep2["models"]["ridge"]["params"]["w"][1] <= 0.0
    rep3 = M.run(path, models=["ridge"], monotone="D_eff:+", log=lambda *a: None)
    assert rep3["models"]["ridge"]["params"]["w"][1] > 0.0
    neg = os.path.join(D, "neg.csv")                        # measured values anti-correlated with the calculation
    with open(neg, "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["name", "mu_exp", "mu_calc"])
        for i in range(8):
            w.writerow([f"n{i}", 10 ** (-0.8 * i / 7 + rng.normal(0, 0.05)), 10 ** (i / 7)])
    msgs = []
    rep4 = M.run(neg, models=["raw", "scale", "linear"], log=msgs.append)
    assert rep4["models"]["linear"]["params"]["a"] < 0 and rep4["models"]["linear"].get("unphysical")
    assert rep4["selected"] != "linear" and any("slope" in m for m in msgs)
    try:
        M.run(path, monotone="foo:+", log=lambda *a: None)
        raise AssertionError("unknown column accepted")
    except ValueError:
        pass
    out = cli("ml-calib", path, "--cv", "group", "--models", "raw,scale,linear,ridge", "--out", "g")
    assert "leave-one-family-out" in out
    out = cli("ml-calib", path, "--cv", "group", "--models", "raw,scale", "--out", "g2", lang="zh")
    assert "按家族留出交叉验证" in out
    print("mlcalib ok")


def test_crystalbench():
    from mobility_tool import crystalbench as CB
    assert CB.scaffold("Cy6-BQQDI") == "BQQDI" and CB.scaffold("diF-TES-ADT") == "ADT" and CB.scaffold("C8-BTBT") == "BTBT"
    assert abs(CB.d_eff({1: {"hole": 10, "multiplicity": 2}}, "hole") - 2.0) < 1e-9
    assert abs(CB.d_eff({1: {"hole": 10, "multiplicity": 2}, 2: {"hole": 10, "multiplicity": 2}}, "hole") - 4.0) < 1e-9
    p = disordered_cif()
    a = CB.compute(p, "hole", lam=0.1, use_adp=False, n_real=2, size=6)
    b = CB.compute(p, "hole", lam=0.1, use_adp=False, n_real=2, size=6, disorder="major", frontier="plain")
    assert a["disorder"] == "ensemble" and b["disorder"] == "major" and "static disorder" in a["sigma_source"]
    assert a["D_eff"] > 2 and b["D_eff"] > 2 and a["mu_hop_max"] > 0 and b["mu_tlt_max"] > 0
    assert any("disorder ensemble" in w for w in a["warnings"])
    row = CB.table_row({"name": "pentacene", "carrier": "hole", "mu_exp": 1.0}, a)
    assert row["group"] == "acene" and row["D_eff"] == a["D_eff"]
    assert "D_eff" in CB.TABLE_COLS and "group" in CB.TABLE_COLS
    print("crystal-bench ok")


def test_commands():
    p = disordered_cif()
    out = cli("cif-audit", p, "--export-calib", "cal", "--n-top", "2")
    assert "disorder: 2 variant(s)" in out and "A1 0.70, A2 0.30" in out and "D_eff" in out
    rep = json.load(open(os.path.join(D, "pent_dis_audit.json")))
    assert rep[0]["variants"][1]["p"] == 0.3 and rep[0]["frontier"]["hole"]["shift"] == 0
    man = json.load(open(os.path.join(D, "cal", "pent_dis", "calib.json")))
    assert len(man["dimers"]) == 2 and os.path.exists(os.path.join(D, "cal", "pent_dis", man["dimers"][0]["xyz"]
                                                                   .replace(".xyz", "_AB.gjf")))
    out = cli("cif-audit", p, "--out", "zh", lang="zh")
    assert "无序：每个分子 2 种变体" in out and "有效耦合近邻数" in out
    # eht-scale-fit from a table: DFT = 2.5 × EHT
    from mobility_tool.eht import auto_couplings
    from mobility_tool.gaussian_io import read_geometry
    rows = []
    for d in man["dimers"]:
        at = read_geometry(os.path.join(D, "cal", "pent_dis", d["xyz"]))
        n = man["n_atoms_A"]
        e = auto_couplings(at[:n], at[n:])
        rows.append([f"x{d['group']}", os.path.join("cal", "pent_dis", d["xyz"]), n, 2.5 * e["hole"], 2.5 * e["electron"]])
    with open(os.path.join(D, "dft.csv"), "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["name", "xyz", "n_a", "J_hole", "J_electron"])
        w.writerows(rows)
    out = cli("eht-scale-fit", "--table", "dft.csv", "--no-distance", "--out", "fit.json")
    m = json.load(open(os.path.join(D, "fit.json")))
    assert abs(math.exp(m["carriers"]["hole"]["a0"]) - 2.5) < 0.01, m
    out = cli("eht-scale-fit", "cal", "--builtin", "--out", "b.json")
    assert "fchk missing" in out and "leave-one-crystal-out" in out
    out = cli("cif-audit", p, "--eht-scale", "fit.json", "--out", "s")
    rep = json.load(open(os.path.join(D, "s.json")))
    assert "adaptive" in rep[0]["eht_scale"]
    print("commands ok")


if __name__ == "__main__":
    test_frontier()
    test_disorder()
    test_ehtscale()
    test_mlcalib()
    test_crystalbench()
    test_commands()
    print("test_v175 ok")
