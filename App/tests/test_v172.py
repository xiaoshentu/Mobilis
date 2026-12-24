# -*- coding: utf-8 -*-
"""v2.12.0: calib (calibration centre). Only the new parts are tested:
- the built-in reference counts come from the tables of crystal-bench, bench-ref and bench-gen;
- every recogniser (crystal-bench, ml-calib, theta-calib, tg-calib, bench-ref, bench-run, risc-rank, exp-compare)
  turns its JSON into entries, and other JSON files are ignored;
- an ml-calib named by a crystal-bench summary counts for the crystal mobility;
- status: calibrated within target / above target or too few data / compared / ready / measured data needed;
- the command writes JSON, CSV and Markdown in English and in Chinese without the other language left over."""
import json
import os
import re
import subprocess
import sys
import tempfile
from pathlib import Path

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
sys.path.insert(0, ROOT)
os.environ.setdefault("MOBILIS_LANG", "en")
from mobility_tool import calibhub as C  # noqa: E402

D = Path(tempfile.mkdtemp())
HAN = re.compile(r"[一-鿿]")


def _j(name, obj):
    (D / name).parent.mkdir(parents=True, exist_ok=True)
    (D / name).write_text(json.dumps(obj), encoding="utf-8")


def test_refs():
    r = C.builtin_references()
    assert set(r) == set(C.PROP)
    assert r["mu_crystal"]["n"] == 17, r["mu_crystal"]          # 13 core + 4 crosscheck (naphthalene excluded)
    # v2.13: photo-bench adds the MR-TADF / inverted-gap reference set to rates, spectra, levels and PLQY
    assert dict(r["rates"]["sets"])["bench-gen"] == 6 and r["ea_solid"]["n"] == 0
    assert dict(r["rates"]["sets"]).get("photo-bench", 0) >= 20 and dict(r["spectra"]["sets"]).get("photo-bench", 0) >= 20
    assert r["ie_solid"]["n"] >= 12 and r["tg"]["n"] >= 12


def test_recognise():
    lo = lambda m: {"mae": m, "rmse": m, "spearman": 0.5, "within3": 0.7}  # noqa: E731
    _j("cb/cb.json", {"crystals": [], "summary": {"core": {"tlt": {"n": 12, "factor": 3.1},
                                                           "consensus": {"n": 12, "factor": 1.8}}},
                      "mlcalib": "cb_mlcalib.json"})
    _j("cb/cb_mlcalib.json", {"selected": "scale", "n_train": 12, "table": "x.csv",
                              "models": {"raw": {"loo": lo(0.3)}, "scale": {"loo": lo(0.2)}}})
    _j("film/film_mlcalib.json", {"selected": "linear", "n_train": 4, "table": "film.csv",
                                  "models": {"raw": {"loo": lo(0.6)}, "linear": {"loo": lo(0.4)}}})
    _j("theta.json", {"model": "scale", "a": 0, "k": 0.8, "n_ref": 5, "references": [], "loo_rms": 0.03})
    _j("tg_calib.json", {"a": 1, "b": 0.9, "n": 6, "MAE_raw_K": 40.0, "LOO_MAE_K": 22.0})
    _j("br.json", {"IE_solid": {"rows": [], "vs_exp": {"n": 4, "MAE": 0.08}},
                   "log10_mu_h": {"rows": [], "vs_exp": {"n": 3, "MAE": 0.5}}})
    _j("bench.json", {"anthracene": {"info": {}, "rows": [{"log10_ratio": 0.3}, {"log10_ratio": -0.4}]}})
    _j("risc.json", {"T": 300, "lams": [0.1], "molecules": [{"k_exp": 1}, {"k_exp": 2}],
                     "ranking": {"lambda=0.1": {"rho": 0.7}, "gap": {"rho": 0.2}}})
    _j("cmp.json", {"metrics": [{"group": "pl", "quantity": "peak_eV", "calc": 2.5, "exp": 2.42,
                                 "calc_minus_exp": 0.08, "unit": "eV"},
                                {"group": "decay", "quantity": "tau", "calc": 1, "exp": 2, "calc_minus_exp": -1,
                                 "unit": "ns"}]})
    _j("other.json", {"Tg_K": 400})
    (D / "broken.json").write_text("{", encoding="utf-8")
    ent, n = C.scan(D)
    assert n == 10, n                                             # broken file skipped
    by = {}
    for e in ent:
        by.setdefault(e["key"], []).append(e)
    assert {e["kind"] for e in by["mu_crystal"]} == {"compared", "calibrated"}, by["mu_crystal"]
    cal = [e for e in by["mu_crystal"] if e["kind"] == "calibrated"][0]
    assert abs(cal["value"] - 10 ** 0.2) < 1e-9 and cal["ok"] and cal["model"] == "scale"
    assert [e["kind"] for e in by["mu_film"]].count("calibrated") == 1
    assert abs(by["orientation"][0]["value"] - 0.03) < 1e-12 and by["orientation"][0]["ok"]
    assert by["tg"][0]["value"] == 22.0 and by["tg"][0]["ok"] is False
    assert abs(by["ie_solid"][0]["value"] - 0.08) < 1e-12
    rates = sorted(by["rates"], key=lambda e: e["note"])
    assert any("Spearman 0.70" in e["note"] for e in rates)
    assert any(e["value"] and abs(e["value"] - 10 ** (0.125 ** 0.5)) < 1e-9 for e in rates)
    assert by["spectra"][0]["value"] == 0.08 and "plqy" not in by      # only eV rows of the spectra
    rows = {r["key"]: r for r in C.status(ent)}
    assert rows["mu_crystal"]["status"] == "calibrated"
    assert rows["mu_film"]["status"] == "above_target"             # 4 materials < 6
    assert rows["orientation"]["status"] == "calibrated"
    assert rows["tg"]["status"] == "above_target"
    assert rows["ie_solid"]["status"] == "compared"
    assert rows["levels"]["status"] == "ready" and rows["ea_solid"]["status"] == "needs_data"
    s = C.summary(list(rows.values()))
    assert sum(s[k] for k in C.ORDER) == s["total"] == len(C.PROPS)


def test_cli():
    env = dict(os.environ, PYTHONIOENCODING="utf-8", PYTHONPATH=ROOT)
    for lang in ("en", "zh"):
        env["MOBILIS_LANG"] = lang
        out = subprocess.run([sys.executable, "-m", "mobility_tool", "calib", str(D), "--list", "--out",
                              str(D / f"st_{lang}")], capture_output=True, text=True, encoding="utf-8", env=env,
                             cwd=ROOT, timeout=300)
        assert out.returncode == 0, out.stderr
        txt = out.stdout.replace(str(D), "")
        md = (D / f"st_{lang}.md").read_text(encoding="utf-8")
        if lang == "en":
            assert not HAN.search(txt) and not HAN.search(md), [x for x in txt.splitlines() if HAN.search(x)][:3]
            assert "single-crystal mobility" in txt and "calibrated" in md
        else:
            for ln in (txt + "\n" + md).splitlines():
                ln = re.sub(r"`[^`]*`|--[\w-]+|\S+\.(csv|json|md)\b|[A-Z_]{3,}", " ", ln)
                assert not re.search(r"\b[a-z]{3,}\b(?: \b[a-z]{2,}\b){2,}", ln), ln
            assert "单晶迁移率" in txt and "已校准" in md
        rep = json.loads((D / f"st_{lang}.json").read_text(encoding="utf-8"))
        assert len(rep["properties"]) == len(C.PROPS) and rep["summary"]["total"] == len(C.PROPS)
        assert (D / f"st_{lang}.csv").read_text(encoding="utf-8").count("\n") == len(C.PROPS) + 1
    env["MOBILIS_LANG"] = "en"
    out = subprocess.run([sys.executable, "-m", "mobility_tool", "calib", "--area", "film"], capture_output=True,
                         text=True, encoding="utf-8", env=env, cwd=ROOT, timeout=300)
    assert out.returncode == 0 and "glass transition" in out.stdout and "single-crystal" not in out.stdout


if __name__ == "__main__":
    test_refs()
    test_recognise()
    test_cli()
    print("test_v172 ok")
