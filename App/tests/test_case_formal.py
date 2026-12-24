# -*- coding: utf-8 -*-
"""v2.26.2: tracks of the built-in mCP case. The demo track is unchanged; the formal track (production inputs bundled in
cases/mcp/formal/) runs λ_out and a time-of-flight simulation at the measuring conditions and is compared point by
point with the four TOF fields of exp4; v2.30.0: the 4 independent morphologies are bundled, f_ens combines them with film-ensemble and the comparison prefers the
ensemble mean (selector with several conditions); `case
--track`, the GUI track selector and the key-match selector of the compare paths. Only the new parts are tested
(the 9-minute TOF step is not run: its bundled output is read instead)."""
import json
import os
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
sys.path.insert(0, ROOT)
os.environ["PYTHONIOENCODING"] = "utf-8"
TMP = Path(tempfile.mkdtemp())


def run(args, lang="en", cwd=TMP):
    env = dict(os.environ, MOBILIS_LANG=lang, PYTHONPATH=ROOT)
    r = subprocess.run([sys.executable, "-m", "mobility_tool"] + args, cwd=str(cwd), capture_output=True, text=True,
                       encoding="utf-8", env=env, timeout=900)
    assert r.returncode == 0, (args, r.stdout[-2000:], r.stderr[-2000:])
    return r.stdout


def main():
    from mobility_tool import cases as C
    c = C.load("mcp")
    d = C.case_dir("mcp")
    assert C.tracks(c) == ["demo", "formal"]
    demo, formal = C.steps(c, track="demo"), C.steps(c, track="formal")
    assert [s["key"] for s in demo] == ["shape", "geom", "qcin", "qc", "ff", "bulk", "md", "cpl", "sd", "kmc", "net"]
    assert len(C.steps(c)) == len(C.steps(c, track="all")) == len(demo) + len(formal)
    for s in formal:
        assert s.get("title_en") and (s["tier"] == "builtin" or s.get("bundled_en")), s["key"]
        for f in s.get("inputs", []):
            assert (d / f).is_file(), f
    # formal inputs: σ ≈ 135 meV (multipoles), k_h 2.28, λh 0.075
    sd = json.loads((d / "formal" / "sd_eq_dma.json").read_text(encoding="utf-8"))
    assert 0.130 < sd["stats"][0]["sigma_static_eV"] < 0.140
    cal = json.loads((d / "formal" / "mcp_cpl_dft.json").read_text(encoding="utf-8"))
    assert abs(cal["calibration"]["hole"]["k"] - 2.28) < 0.01
    lam = json.loads((d / "formal" / "lambda_dft.json").read_text(encoding="utf-8"))
    assert abs(lam["species"]["MCP"]["hole"]["lambda_eV"] - 0.075) < 0.001
    tof = next(s for s in formal if s["key"] == "f_tof")["args"]
    assert tof[tof.index("--thickness") + 1] == "1200" and "--experiment" in tof
    # key-match selector of the compare paths
    assert C._dig({"r": [{"F": 166000.0, "m": 1}, {"F": 413000.0, "m": 2}]}, "r.[F=413000].m") == 2
    assert C._dig({"r": [{"F": 1.0}]}, "r.[F=2].m") is None
    two = {"r": [{"o": "single", "F": 166000, "m": 1}, {"o": "tof", "F": 166000, "m": 2}]}
    assert C._dig(two, "r.[o=tof,F=166000].m") == 2 and C._dig(two, "r.[o=x,F=166000].m") is None
    # the formal reference is what collect() reads from the bundled formal outputs (TOF json copied to the top)
    w0 = TMP / "ref"
    shutil.copytree(d / "formal", w0 / "formal")
    shutil.copy(d / "formal" / "mcp_formal_tof.json", w0 / "mcp_formal_tof.json")
    shutil.copytree(d / "ensemble", w0 / "ensemble")
    shutil.copy(d / "ensemble" / "mcp_formal_ens_ensemble.json", w0 / "mcp_formal_ens_ensemble.json")
    ref = C.reference_values("mcp", "formal")
    fields = ("1.66e5", "2.50e5", "3.33e5", "4.13e5")
    assert {f"log10_mu_h@{f}" for f in fields} | {"sigma_h", "IE_solid"} == set(ref), ref
    got = C.collect("mcp", w0, "formal")
    for q in ref:
        assert abs(got[q][0] - ref[q]) < 1e-6, (q, got[q], ref[q])
    rows = {r["quantity"]: r for r in C.compare("mcp", w0, track="formal")}
    for f in fields:
        r = rows[f"log10_mu_h@{f}"]
        assert r["exp"] is not None and 0.5 < r["factor"] < 1.2, (f, r)      # ensemble mean 0.76–0.84 of the measurement
        assert r["source"] == "mcp_formal_ens_ensemble.json"
    assert 0.11 < rows["sigma_h"]["mobilis"] < 0.13 and rows["sigma_h"]["source"] == "ensemble/sd_summary.json"
    # without the ensemble output the single original box is used (6–9× low)
    (w0 / "mcp_formal_ens_ensemble.json").unlink()
    r = {r["quantity"]: r for r in C.compare("mcp", w0, track="formal")}["log10_mu_h@4.13e5"]
    assert r["source"] == "mcp_formal_tof.json" and 0.1 < r["factor"] < 0.2, r
    assert C.compare_spec(c, "demo") is c["compare"]
    assert {r["quantity"] for r in C.compare("mcp", None, use_reference=True)} == {"log10_mu_h", "sigma_h", "IE_solid"}
    # ensemble: 4 morphologies done, distinct seeds, every one with its TOF result
    ens = c["ensemble"]
    assert ens["status"] == "done" and len(ens["morphologies"]) == 4
    assert len({m["seed"] for m in ens["morphologies"]}) == 4
    assert all(m["status"] == "done" and (d / m["folder"] / "mcp_formal_tof.json").is_file() for m in ens["morphologies"])
    assert [s["key"] for s in C.steps(c, "builtin", track="formal")] == ["f_outer", "f_tof", "f_ens"]
    # command line
    info = run(["case", "info", "mcp", "--track", "formal"], lang="zh")
    assert "film-outer" in info and "shape mol" not in info and "独立形貌：4/4" in info, info
    info = run(["case", "info", "mcp"])
    assert "Formal (production inputs" in info and "Demo (about 20 minutes)" in info and "[results pending]" not in info
    run(["case", "open", "mcp", "--to", "w"])
    w = TMP / "w"
    out = run(["case", "run", "mcp", "--dir", "w", "--track", "formal", "--only", "f_outer", "--quiet"])
    run(["case", "run", "mcp", "--dir", "w", "--track", "formal", "--only", "f_ens", "--quiet"])
    e = json.loads((w / "mcp_formal_ens_ensemble.json").read_text(encoding="utf-8"))
    assert e["summary"]["count"] == 4
    o = json.loads((w / "mcp_formal_outer_lambda.json").read_text(encoding="utf-8"))
    assert 0.025 < o["outer"]["hole"]["median_eV"] < 0.04 and o["outer"]["hole"]["frames"] == 40, out
    out = run(["case", "compare", "mcp", "--dir", "w", "--track", "formal", "--out", "cmpf"])
    assert "Formal" in out and "log10_mu_h@1.66e5" in out and "no result yet" not in out, out
    assert (TMP / "cmpf.csv").is_file()
    out = run(["case", "compare", "mcp", "--reference", "--track", "formal"], lang="zh")
    assert "正式版" in out and "4.90e-04" in out, out                    # Wu 2007 at 4.13e5 V/cm
    out = run(["case", "compare", "mcp", "--reference"])
    assert "1.00e-04" in out and "1.66e5" not in out
    # GUI texts of the additions have English
    from mobility_tool import i18n
    i18n.set_lang("en")
    try:
        for zh in ("计算版本", "演示版", "正式版", "全部", "结果待补", "还没有结果", "独立形貌", "个完成", "预计"):
            assert i18n.tr(zh) != zh and not any("\u4e00" <= ch <= "\u9fff" for ch in i18n.tr(zh)), zh
        from mobility_tool.gui_cases import L
        assert L(c["tracks"]["formal"], "note").startswith("Uses the production inputs")
    finally:
        i18n.set_lang("zh")
    # every bundled case file is installed with the wheel
    import re
    pkg = Path(ROOT) / "mobility_tool"
    line = next(x for x in (Path(ROOT) / "pyproject.toml").read_text(encoding="utf-8").splitlines() if x.startswith("mobility_tool = ["))
    packed = {p for pat in re.findall(r'"([^"]+)"', line) for p in pkg.glob(pat)}
    left = [str(p) for p in (pkg / "cases").rglob("*") if p.is_file() and "__pycache__" not in p.parts and p not in packed]
    assert not left, left
    print("test_case_formal: ok")


if __name__ == "__main__":
    main()
