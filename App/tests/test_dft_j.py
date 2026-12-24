# -*- coding: utf-8 -*-
"""crystal-bench --dft-j: DFT couplings of the calibration dimers replace the scaled EHT couplings."""
import json
import math
import os
import sys

import pytest

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
sys.path.insert(0, ROOT)
NAPH = os.path.join(HERE, "data", "naphthalene_benchmark.cif")
from mobility_tool import crystalbench as CB          # noqa: E402

OPT = dict(lam=0.18, sigma=0.3, n_real=2, size=8, disorder="major")


def _table(tmp_path, text):
    p = tmp_path / "j.csv"
    p.write_text(text, encoding="utf-8-sig")
    return str(p)


def test_read_table(tmp_path):
    t = CB.read_j_table(_table(tmp_path, "name,xyz,n_a,J_hole,J_electron\nC8-X,C8-X/G2.xyz,10,-30,5\n"
                                         "C8-X,C8-X\\G12.xyz,10,1,\n"))
    assert t["c8x"]["2"]["hole"] == -30 and t["c8x"]["12"]["hole"] == 1 and "electron" not in t["c8x"]["12"]
    t = CB.read_j_table(_table(tmp_path, "name,group,J_hole\nX,m1-3,4\n"))
    assert t["x"]["m1-3"]["hole"] == 4
    for bad in ("name,J_hole\nX,1\n", "name,group,J_hole\nX,1,nan\n", "name,group,J_hole\nX,1,abc\n"):
        with pytest.raises(ValueError):
            CB.read_j_table(_table(tmp_path, bad))


def test_apply_sign_ensemble_and_coverage():
    base = {"r_centroid": 5.0, "multiplicity": 2}
    coup = {1: dict(base, hole=-80.0), 2: dict(base, hole=40.0),
            3: dict(base, hole=36.0, hole_main=40.0, hole_rms=38.0, hole_sd=8.0),
            4: dict(base, hole=1.0, hole_main=1.0, hole_rms=3.0, hole_sd=3.0)}
    r = CB.apply_dft(coup, {"1": {"hole": 25.0}, "3": {"hole": -20.0}, "4": {"hole": 4.0}}, "hole")
    assert coup[1]["hole"] == -25.0 and coup[2]["hole"] == 40.0            # magnitude from DFT, sign kept
    assert (coup[3]["hole"], coup[3]["hole_rms"], coup[3]["hole_sd"]) == pytest.approx((18.0, 19.0, 4.0))
    assert coup[4]["hole"] == 4.0 and coup[4]["hole_rms"] == pytest.approx(5.0)
    w = 25 ** 2 + 18 ** 2 + 4 ** 2
    assert r["coverage"] == pytest.approx(w / (w + 1600)) and r["warnings"]
    assert [m["group"] for m in r["missing"]] == [2]


def test_wrong_structure_is_refused(tmp_path):
    (tmp_path / "X").mkdir()
    (tmp_path / "X" / "G1.xyz").write_text("2\n\nC 0 0 0\nC 0 0 7\n", encoding="utf-8")
    t = CB.read_j_table(_table(tmp_path, "name,xyz,n_a,J_hole\nX,X/G1.xyz,1,10\n"))["x"]
    coup = {1: {"hole": 20.0, "r_centroid": 5.0}}
    with pytest.raises(ValueError, match="another structure"):
        CB.apply_dft(coup, t, "hole")
    coup[1]["r_centroid"] = 7.0
    assert CB.apply_dft(coup, t, "hole")["coverage"] == 1.0


def test_compute_identity_and_scaling():
    ref = CB.compute(NAPH, "hole", **OPT)
    from mobility_tool.crystal import find_molecules, read_cif
    from mobility_tool.workflow import eht_couplings_for_crystal
    crys = read_cif(NAPH)
    _, cp = eht_couplings_for_crystal(crys, find_molecules(crys), 4.0, frontier="auto", all_refs=True)
    same = {str(g): {"hole": 2.27 * r["hole"]} for g, r in cp.items()}
    a = CB.compute(NAPH, "hole", dft_j=same, **OPT)
    assert a["mu_hop_max"] == pytest.approx(ref["mu_hop_max"]) and a["mu_tlt_max"] == pytest.approx(ref["mu_tlt_max"])
    b = CB.compute(NAPH, "hole", dft_j={g: {"hole": r["hole"] / 2} for g, r in same.items()}, **OPT)
    assert b["mu_hop_max"] == pytest.approx(ref["mu_hop_max"] / 4)          # Marcus: μ ∝ J²
    assert b["J_max_meV"] == pytest.approx(ref["J_max_meV"] / 2)


def test_cli(tmp_path, monkeypatch, capsys):
    import shutil
    from mobility_tool.cli import main
    d = tmp_path / "cif"
    d.mkdir()
    shutil.copy(NAPH, d / "naphthalene.cif")
    t = _table(tmp_path, "name,group,J_hole\nnaphthalene,1,10\n")
    out = str(tmp_path / "o")
    monkeypatch.setattr(sys, "argv", ["mobilis", "crystal-bench", str(d), "--carrier", "hole", "--lam", "0.18", "--sigma",
                                      "0.3", "--realizations", "1", "--no-calib", "--dft-j", t, "--out", out])
    main()
    rep = json.load(open(out + ".json", encoding="utf-8"))
    assert rep["settings"]["dft_j"] == t
    got = rep["crystals"][0]["calc"]["dft_couplings"]
    assert got["replaced"][0]["J_dft_meV"] == 10 and 0 < got["coverage"] < 1
    assert math.isfinite(rep["crystals"][0]["calc"]["mu_tlt_max"])


def test_gui_and_translations():
    from mobility_tool import gui_domains as G
    src = open(G.__file__, encoding="utf-8").read()
    assert src.count('"--dft-j"') >= 4
    from mobility_tool import cli_crystalbench as C
    from mobility_tool import _cli_i18n_v2 as V
    table = open(V.__file__, encoding="utf-8").read()
    assert "DFT 耦合：替换" in table and C.T_DFT.strip()[:14] in table
