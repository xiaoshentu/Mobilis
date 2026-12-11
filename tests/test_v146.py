# -*- coding: utf-8 -*-
"""v1.93.0: bench-ref --dataset exp4 (measured reference values of TAPC, NPB, CBP, mCP with sources).

Checks: every non-empty value has a source and every range brackets its central value; quantities without a
checkable source stay empty; comparison flags results inside / outside the measured range (log scale for
mobilities); the CLI prints --detail and writes the sources csv."""
import csv
import json
import os
import subprocess
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
sys.path.insert(0, ROOT)
os.environ["PYTHONIOENCODING"] = "utf-8"
os.environ.setdefault("MOBILIS_LANG", "en")
from mobility_tool import benchref as BR  # noqa: E402


def test_values_have_sources_and_ranges():
    rows = BR.detail("exp4")
    assert {r["name"] for r in rows} == {"TAPC", "NPB", "CBP", "mCP"}
    for r in rows:
        if r["value"] is None:
            assert r["source"] == "no checkable source"
            continue
        assert r["source"] and r["source"] != "no checkable source", r
        if r["lo"] is not None:
            assert r["lo"] <= r["value"] <= r["hi"], r


def test_known_values_and_gaps():
    d = {(r["name"], r["quantity"]): r for r in BR.detail("exp4")}
    assert d[("NPB", "T1")]["value"] == 2.32 and "srep03797" in d[("NPB", "T1")]["source"]
    assert d[("NPB", "log10_mu_e")]["lo"] == 6e-4
    assert d[("TAPC", "log10_mu_e")]["value"] is None          # no measured electron mobility found
    assert d[("CBP", "Tg_C")]["hi"] == 115                     # disagreement between sources kept visible
    assert BR.detail("mondal2021") == []


def test_compare_in_range():
    res = {"npb": ("NPB", {"log10_mu_e": -3.1, "T1": 2.6}), "cbp": ("CBP", {"Tg_C": 90.0})}
    cmp = BR.compare("exp4", res)
    r = cmp["log10_mu_e"]["rows"][0]
    assert r["in_range"] and abs(r["exp_range"][0] - (-3.2218)) < 1e-3
    assert "in_range" not in cmp["T1"]["rows"][0]              # NPB T1 has a single value, no range
    assert cmp["Tg_C"]["rows"][0]["in_range"]
    assert cmp["T1"]["vs_exp"]["n"] == 1 and abs(cmp["T1"]["vs_exp"]["MAE"] - 0.28) < 1e-9


def test_cli(tmp_path):
    env = dict(os.environ, MOBILIS_LANG="en")
    out = subprocess.run([sys.executable, "-m", "mobility_tool", "bench-ref", "--dataset", "exp4", "--detail",
                          "--write", str(tmp_path)], cwd=ROOT, env=env, capture_output=True, text=True)
    assert out.returncode == 0, out.stderr
    assert "Reineke" in out.stdout and "no checkable source" in out.stdout
    with open(tmp_path / "ref_exp4_sources.csv", encoding="utf-8") as fh:
        assert len(list(csv.DictReader(fh))) == 36
    res = tmp_path / "mine.csv"
    res.write_text("name,log10_mu_h,IE_solid\nTAPC,-2.5,5.6\nCBP,-2.0,6.05\n", encoding="utf-8")
    out = subprocess.run([sys.executable, "-m", "mobility_tool", "bench-ref", "--dataset", "exp4", "--results",
                          str(res), "--out", str(tmp_path / "b")], cwd=ROOT, env=env, capture_output=True, text=True)
    assert out.returncode == 0, out.stderr
    assert "[outside]" in out.stdout                            # CBP log10 μh −2.0 lies above 2.2–5.0e-4
    j = json.load(open(tmp_path / "b.json", encoding="utf-8"))
    assert j["IE_solid"]["vs_exp"]["n"] == 2
