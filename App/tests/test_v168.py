# -*- coding: utf-8 -*-
"""v2.8.0: molecular-crystal mobility benchmark (crystal-bench, crystalbench.py). Only the new parts.
(1) built-in reference set: every row has source, level and kind; a user table replaces and adds rows;
(2) CIF names match reference names regardless of case, hyphens and underscores;
(3) λ is read from <name>_lambda.json (reorganization step) and from a CSV;
(4) the transport plane of a layered crystal is found from the projected couplings (naphthalene ab for electrons);
(5) one crystal: ADP disorder, TLT and hopping in the plane, 2J/λ; hopping matches the exact homogenization formula;
(6) calibration rows: level-B and best-device values are left out unless asked for;
(7) command line end to end with a user table (table, JSON, ml-calib outputs, Chinese messages)."""
import csv
import json
import os
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
sys.path.insert(0, ROOT)
TMP = Path(tempfile.mkdtemp())
BENCH = Path(ROOT) / "examples" / "test_run" / "benchmark"
NAPH = BENCH / "1 structure" / "naphthalene.cif"
LAMD = BENCH / "2 reorganization energies"


def main():
    from mobility_tool import crystalbench as CB
    refs = CB.reference()
    assert len(refs) >= 12
    for r in refs:
        assert r["source"] and r["level"] in ("A", "B") and r["kind"] in ("avg", "max", "axis", "range"), r
        assert r["carrier"] in ("hole", "electron") and r["mu_exp"] > 0 and r["role"] in CB.ROLES
        if r["kind"] == "range":
            assert r["lo"] < r["mu_exp"] < r["hi"] and abs(r["mu_exp"] ** 2 - r["lo"] * r["hi"]) < 1e-9
    # crystals of the earlier Mobilis papers never enter the calibration by default
    old = {"rubrene", "C8-BTBT", "DNTT", "pentacene", "naphthalene"}
    assert all(r["role"] != "core" for r in refs if r["name"] in old)
    assert sum(1 for r in refs if r["role"] == "core") >= 12
    assert all(not CB.usable(r) for r in refs if r["name"] in old)
    assert any(CB.usable(r, include_crosscheck=True) for r in refs if r["name"] == "rubrene")
    assert not any(CB.usable(r, True, True, True) for r in refs if r["role"] == "excluded")
    user = TMP / "exp.csv"
    with open(user, "w", newline="", encoding="utf-8") as fh:
        w = csv.writer(fh)
        w.writerow(["name", "carrier", "mu_exp", "mu_exp_sd", "kind", "level"])
        w.writerow(["rubrene", "hole", "12", "1", "avg", "A"])
        w.writerow(["my-crystal", "hole", "0.5", "", "avg", "A"])
    r2 = CB.reference(str(user))
    rub = [r for r in r2 if r["name"] == "rubrene"]
    assert len(rub) == 1 and rub[0]["mu_exp"] == 12.0 and any(r["name"] == "my-crystal" for r in r2)

    d = TMP / "cifs"
    d.mkdir()
    shutil.copy(NAPH, d / "Naph_thalene.cif")
    shutil.copy(NAPH, d / "unknown.cif")
    m = CB.match_cifs(str(d), refs)
    k = {os.path.basename(p): v for p, v in m.items()}
    assert [r["carrier"] for r in k["Naph_thalene.cif"]] == ["hole", "electron"] and k["unknown.cif"] == []

    lam = CB.read_lambda("naphthalene", str(LAMD))
    assert abs(lam["hole"] - 0.18473) < 1e-4 and abs(lam["electron"] - 0.25895) < 1e-4
    lt = TMP / "lam.csv"
    lt.write_text("name,lambda_hole\nNaphthalene,0.2\n", encoding="utf-8")
    assert CB.read_lambda("naphthalene", lam_table=str(lt)) == {"hole": 0.2}
    assert CB.read_lambda("x", lam_all=0.1) == {"hole": 0.1, "electron": 0.1}

    from mobility_tool.crystal import find_molecules, read_cif
    from mobility_tool.kmc import analytic_equivalent_sites, graph_from_crystal
    from mobility_tool.workflow import eht_couplings_for_crystal
    from mobility_tool import ehtscale as ES
    crys = read_cif(str(NAPH))
    mols = find_molecules(crys)
    _, coup = eht_couplings_for_crystal(crys, mols, 4.0)
    ES.apply(coup, ES.parse("bench"))
    ge = graph_from_crystal(crys, mols, coup, 4.0, carrier="electron")
    assert CB.auto_plane(ge, crys["lattice"]) == (0, 1)

    c = CB.compute(str(NAPH), "electron", lam["electron"], n_real=3, adp_samples=10)
    assert c["plane"] == "ab" and c["sigma_source"].startswith("ADP") and 0.2 < c["sigma_over_J"] < 2.0
    assert c["mu_tlt_max"] >= c["mu_tlt_avg"] > 0 and c["mu_hop_max"] >= c["mu_hop_avg"] > 0
    h = CB.in_plane(analytic_equivalent_sites(ge, lam["electron"], 300.0), crys["lattice"], (0, 1))
    assert abs(h[0] - c["mu_hop_max"]) < 1e-9 * h[0]
    assert abs(c["j_over_lambda"] - 2 * c["J_max_meV"] / (lam["electron"] * 1000)) < 1e-12
    c0 = CB.compute(str(NAPH), "electron", None, n_real=3, use_adp=False)
    assert c0["sigma_source"] == "default" and "mu_hop_max" not in c0

    ref_b = {"mu_exp": 1.0, "level": "B", "kind": "axis"}
    ref_max = {"mu_exp": 1.0, "level": "A", "kind": "max"}
    ref_a = {"mu_exp": 1.0, "level": "A", "kind": "avg"}
    assert CB.usable(ref_a) and not CB.usable(ref_b) and not CB.usable(ref_max)
    assert CB.usable(ref_b, include_b=True) and CB.usable(ref_max, include_max=True)
    assert abs(CB.exp_sd_for_calib({"mu_exp": 2.0}) - 2.0 * (10 ** 0.25 - 1)) < 1e-12

    # command line: three copies of naphthalene named as user crystals with level-A averages
    e = TMP / "e2e"
    e.mkdir()
    for n in ("xa", "xb", "xc"):
        shutil.copy(NAPH, e / f"{n}.cif")
    ex = TMP / "exp2.csv"
    ex.write_text("name,carrier,mu_exp,mu_exp_sd,kind,level\nxa,electron,0.6,0.1,avg,A\n"
                  "xb,electron,0.4,0.1,avg,A\nxc,electron,0.9,0.2,avg,A\n", encoding="utf-8")
    env = dict(os.environ, PYTHONPATH=ROOT, MOBILIS_LANG="zh", MPLBACKEND="Agg")
    out = subprocess.run([sys.executable, "-m", "mobility_tool", "crystal-bench", str(e), "--exp", str(ex),
                          "--carrier", "electron", "--lam", "0.26", "--realizations", "2", "--out",
                          str(TMP / "cb")], capture_output=True, text=True, env=env, cwd=str(TMP))
    assert out.returncode == 0, out.stderr[-2000:]
    assert "跳跃" in out.stdout and "与实测的符合程度" in out.stdout and "留一" in out.stdout, out.stdout
    rep = json.loads((TMP / "cb.json").read_text(encoding="utf-8"))
    assert rep["n_calibration"] == 3 and len(rep["crystals"]) == 3 and "consensus" in rep["summary"]["core"]
    assert (TMP / "cb_mlcalib.json").exists() and (TMP / "cb_all.csv").exists()
    rows = list(csv.DictReader(open(TMP / "cb_calib.csv", encoding="utf-8")))
    assert {r["name"] for r in rows} == {"xa (e)", "xb (e)", "xc (e)"} and all(r["mu_hop"] for r in rows)
    out = subprocess.run([sys.executable, "-m", "mobility_tool", "crystal-bench", "--list", "--checklist",
                          str(TMP / "check.csv")], capture_output=True, text=True, env=env, cwd=str(TMP))
    assert out.returncode == 0 and "内置实测迁移率" in out.stdout and "PhC2-BQQDI" in out.stdout
    ck = list(csv.DictReader(open(TMP / "check.csv", encoding="utf-8")))
    assert len(ck) == len({r["name"] for r in refs if r["role"] != "excluded"})
    assert {r["role"] for r in ck} == {"core", "crosscheck"} and "交叉验证" in out.stdout or "crosscheck" in out.stdout
    print("test_v168 ok")


if __name__ == "__main__":
    main()
