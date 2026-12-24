# -*- coding: utf-8 -*-
"""v2.14.1 one EHT scale for all commands. Only the new parts are tested:
- ehtscale: default factors k_h 2.27 / k_e 2.67 (19 crystals), hc4 = the factors before v2.14.1, adaptive = 19-crystal
  model, one source for diagnose / crystal-bench / cif-audit / tlt --lam check;
- diagnose --eht-scale: couplings, recommended commands, --uq error model shifted by ln(k / k_default), old JSON report;
- command line (English and Chinese) and a wrong value."""
import argparse
import json
import math
import os
import re
import subprocess
import sys
import tempfile

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
sys.path.insert(0, ROOT)
os.environ.setdefault("MOBILIS_LANG", "en")
CIF = os.path.join(ROOT, "tests", "data", "naphthalene_benchmark.cif")
HAN = re.compile(r"[一-鿿]")


def cli(*args, lang="en", ok=True):
    env = dict(os.environ, MOBILIS_LANG=lang, PYTHONIOENCODING="utf-8", MPLBACKEND="Agg", PYTHONPATH=ROOT)
    r = subprocess.run([sys.executable, "-m", "mobility_tool", *args], cwd=tempfile.mkdtemp(), capture_output=True,
                       text=True, encoding="utf-8", env=env, timeout=600)
    if ok:
        assert r.returncode == 0, r.stderr
    return r


def test_factors():
    from mobility_tool import diagnose as D
    from mobility_tool import ehtscale as ES
    assert ES.K_EHT_DEFAULT == {"hole": 2.27, "electron": 2.67} and ES.K_EHT_HC4 == {"hole": 2.87, "electron": 2.14}
    assert ES.K_EHT_BENCH is ES.K_EHT_DEFAULT and D.K_EHT is ES.K_EHT_DEFAULT
    for v in ("bench", "default", "BENCH"):
        assert ES.parse(v) == ES.K_EHT_DEFAULT
    for v in ("hc4", "old", "v2.14.0"):
        assert ES.parse(v) == ES.K_EHT_HC4
    d = ES.default()
    d["hole"] = 9.0                                          # a copy: the module constant is not changed
    assert ES.K_EHT_DEFAULT["hole"] == 2.27
    assert "default" in ES.label(ES.parse("bench")) and "before v2.14.1" in ES.label(ES.parse("hc4"))
    k = ES.parse("adaptive")
    assert "19 crystals" in k["model"]["name"] and k["model"]["carriers"]["hole"]["a"]["S"] < 0
    assert abs(ES.scalar(k, "hole") - math.exp(0.92368)) < 1e-9
    try:
        ES.parse("x")
        raise AssertionError
    except ValueError as e:
        assert "hc4" in str(e)
    # crystal-bench and cif-audit default to the same source
    from mobility_tool import crystalbench as CB
    import inspect
    assert inspect.signature(CB.compute).parameters["eht_scale"].default == "bench"
    print("factors ok")


def test_diagnose_scale():
    from mobility_tool import diagnose as D
    from mobility_tool import ehtscale as ES
    a = D.diagnose(CIF, 0.187, 0.255, phonons=False, uq=True, n_samples=2000)
    b = D.diagnose(CIF, 0.187, 0.255, phonons=False, uq=True, n_samples=2000, eht_scale="hc4")
    c = D.diagnose(CIF, 0.187, 0.255, phonons=False, uq=True, n_samples=2000, eht_scale="2,3")
    assert a["eht_scale"]["default"] and not b["eht_scale"]["default"]
    for pa, pb, pc in zip(a["pairs"], b["pairs"], c["pairs"]):
        assert pa["J_hole_eht"] == pb["J_hole_eht"]
        assert abs(pa["J_hole"] - 2.27 * pa["J_hole_eht"]) < 1e-9 and abs(pb["J_hole"] - 2.87 * pb["J_hole_eht"]) < 1e-9
        assert abs(pa["J_electron"] - 2.67 * pa["J_electron_eht"]) < 1e-9
        assert abs(pc["J_electron"] - 3.0 * pc["J_electron_eht"]) < 1e-9
    r = a["carriers"]["hole"]["two_J_over_lambda"] / b["carriers"]["hole"]["two_J_over_lambda"]
    assert abs(r - 2.27 / 2.87) < 1e-9
    assert a["uq_model"]["eht_ln_error"] == {k: tuple(v) for k, v in D.EHT_ERR.items()}
    m = c["uq_model"]["eht_ln_error"]
    assert abs(m["hole"][0] - (D.EHT_ERR["hole"][0] + math.log(2 / 2.27))) < 1e-12
    assert abs(m["electron"][0] - (D.EHT_ERR["electron"][0] + math.log(3 / 2.67))) < 1e-12
    assert m["hole"][1] == D.EHT_ERR["hole"][1]
    # the bias correction makes P(hopping) independent of k when only k changes
    pa = a["carriers"]["hole"]["uq"]["two_J_over_lambda_median"]
    pc = c["carriers"]["hole"]["uq"]["two_J_over_lambda_median"]
    assert abs(pa / pc - 1) < 0.02, (pa, pc)
    # recommended commands carry the scale
    for car in ("hole", "electron"):
        assert "--eht-scale bench" in a["carriers"][car]["command"]
        assert "--eht-scale hc4" in b["carriers"][car]["command"]
        assert "--eht-scale 2,3" in c["carriers"][car]["command"]
    assert "--eht-scale 2,3" in D.diagnose(CIF, 0.187, 0.255, phonons=False,
                                           eht_scale={"hole": 2.0, "electron": 3.0})["carriers"]["hole"]["command"]
    rep = D.format_report(a)
    assert "k_h = 2.27, k_e = 2.67, default" in rep
    old = json.loads(json.dumps(a))
    del old["eht_scale"]                                    # JSON written before v2.14.1
    assert "k_h = 2.87, k_e = 2.14)" in D.format_report(old)
    # model JSON: one factor exp(a0) per carrier and a note
    md = D.diagnose(CIF, 0.187, 0.255, phonons=False, eht_scale="adaptive")
    assert abs(md["eht_scale"]["hole"] - ES.scalar(ES.parse("adaptive"), "hole")) < 1e-12
    assert any("exp(a0)" in n for n in md["notes"])
    print("diagnose ok")


def test_tlt_check_uses_same_k():
    from mobility_tool import cli as C
    from mobility_tool import methodgate as MG
    seen = []
    orig = MG.carrier_status
    MG.carrier_status = lambda c, *a: seen.append(c) or orig(c, *a)
    try:
        for scale, k in (("1", 2.27), ("bench", 2.27), ("2,2", 2.0), ("hc4", 2.87)):
            ns = argparse.Namespace(diagnose=None, lam=0.1, carrier="hole", temp=300.0, eht_scale=scale)
            C._tlt_regime_check(ns, 40.0)
            assert abs(seen[-1]["two_J_over_lambda"] - 2 * 40 * k / 100) < 1e-9, (scale, seen[-1])
    finally:
        MG.carrier_status = orig
    print("tlt check ok")


def test_cli():
    r = cli("diagnose", CIF, "--lam-h", "0.187", "--lam-e", "0.255", "--no-phonons", "--eht-scale", "hc4")
    assert "k_h = 2.87, k_e = 2.14)" in r.stdout and "--eht-scale hc4" in r.stdout
    r = cli("diagnose", CIF, "--lam-h", "0.187", "--lam-e", "0.255", "--no-phonons", "--json", "d.json")
    assert "k_h = 2.27, k_e = 2.67, default" in r.stdout
    z = cli("diagnose", CIF, "--lam-h", "0.187", "--lam-e", "0.255", "--no-phonons", lang="zh")
    assert "默认" in z.stdout and "bench = 这里的默认 k" in z.stdout, z.stdout
    bad = cli("diagnose", CIF, "--lam-h", "0.187", "--lam-e", "0.255", "--no-phonons", "--eht-scale", "foo", ok=False)
    assert bad.returncode != 0 and "--eht-scale foo" in bad.stderr and "Traceback" not in bad.stderr, bad.stderr
    h = cli("diagnose", "-h")
    assert "--eht-scale" in h.stdout and "2.27" in h.stdout
    hz = cli("diagnose", "-h", lang="zh")
    flat = lambda t: re.sub(r"\s+", "", t)                # noqa: E731  (help text is wrapped)
    assert "19个晶体" in flat(hz.stdout), hz.stdout
    hk = cli("kmc", "-h", lang="zh")
    assert "hc4(2.87/2.14" in flat(hk.stdout) and "19个晶体" in flat(hk.stdout), hk.stdout
    print("cli ok")


if __name__ == "__main__":
    test_factors()
    test_diagnose_scale()
    test_tlt_check_uses_same_k()
    test_cli()
    print("ok")
