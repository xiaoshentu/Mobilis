# -*- coding: utf-8 -*-
"""v2.20.8: film-network --fields and iterative solver, fit of C(r) with a first bin above 1, mCP field points of exp4,
renamed ref-pairs, no other program names in user-visible texts. Only the new parts."""
import json
import os
import re
import subprocess
import sys
import tempfile
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT))
sys.path.insert(0, str(ROOT / "tests"))
os.environ["PYTHONIOENCODING"] = "utf-8"
os.environ.setdefault("MOBILIS_LANG", "en")
from mobility_tool import benchref as BR  # noqa: E402
from mobility_tool import filmkmc as K  # noqa: E402
from mobility_tool import stochnet as SN  # noqa: E402


def cube(n, sigma, seed=0):
    """Simple cubic network, periodic in x, y, z."""
    rng = np.random.default_rng(seed)
    g = np.array([(x, y, z) for x in range(n) for y in range(n) for z in range(n)])
    idx = {tuple(p): k for k, p in enumerate(g)}
    I, J, R = [], [], []
    for k, p in enumerate(g):
        for d in np.vstack([np.eye(3, dtype=int), -np.eye(3, dtype=int)]):
            I.append(k), J.append(idx[tuple((p + d) % n)]), R.append(d * 8.0)
    return {"res": ["M"] * len(g), "pos": g * 8.0, "eps": sigma * rng.standard_normal(len(g)), "i": np.array(I),
            "j": np.array(J), "r": np.array(R, float), "J2": np.full(len(I), 1e-4), "carrier": "hole",
            "z_periodic": True}


def test_iterative_solver_equals_direct():
    net = cube(13, 0.10)                                               # 2197 sites: above ITERATIVE_MIN
    assert len(net["eps"]) > K.ITERATIVE_MIN
    args = (0.2, 0.05, 300.0, "marcus")

    def both():
        return (np.trace(K.zero_field_mobility(net, *args)["mu_tensor_cm2_Vs"]) / 3,
                SN.field_mobility(net, 0.2, 0.05, 300.0, 3e5, "marcus"))
    it = both()
    keep, K.ITERATIVE_MIN = K.ITERATIVE_MIN, 10 ** 9
    try:
        direct = both()
    finally:
        K.ITERATIVE_MIN = keep
    assert np.allclose(it, direct, rtol=1e-6), (it, direct)
    assert it[1] > it[0]                                               # disorder: μ rises with the field


def test_field_limits():
    net = cube(6, 0.0)                                                 # no disorder: small field = zero field
    m0 = np.trace(K.zero_field_mobility(net, 0.2, 0.05, 300.0, "marcus")["mu_tensor_cm2_Vs"]) / 3
    assert abs(SN.field_mobility(net, 0.2, 0.05, 300.0, 1e3, "marcus") / m0 - 1) < 1e-3
    F = np.array([1.66e5, 2.5e5, 3.33e5, 4.13e5])
    pf = SN.poole_frenkel(F, 1e-4 * np.exp(2.4e-3 * np.sqrt(F)))
    assert abs(pf["beta_cm_V_half"] - 2.4e-3) < 1e-9 and abs(pf["mu0_extrapolated"] - 1e-4) < 1e-9


def test_fit_first_bin_above_one():
    r = np.arange(3.5, 25)
    C = np.exp(-r / 4.0)
    C[0] = 1.4                                                         # before v2.20.8: silently a = 0
    a, xi = SN.fit_correlation(r, C, 100 * r ** 2)
    assert a > 0.9 and abs(xi - 4) < 0.5, (a, xi)


def test_reference_values():
    d = {(x["name"], x["quantity"]): x["value"] for x in BR.detail("exp4")}
    F, mu = zip(*[(float(q.split("@")[1]), v) for (n, q), v in d.items() if n == "mCP" and "@" in q])
    assert len(F) == 4
    assert 0.8 < SN.poole_frenkel(F, mu)["mu0_extrapolated"] / d[("mCP", "log10_mu_h")] < 1.25
    c = BR.compare("exp4", {"mcp": ("mCP", {"log10_mu_h@4.13e5": -4.0})})
    assert abs(c["log10_mu_h@4.13e5"]["rows"][0]["exp"] - np.log10(4.9e-4)) < 1e-9


def run(args, lang="en"):
    r = subprocess.run([sys.executable, "-m", "mobility_tool", *args], cwd=ROOT, capture_output=True, text=True,
                       encoding="utf-8", env=dict(os.environ, MOBILIS_LANG=lang))
    return r.returncode, r.stdout + r.stderr


def test_cli(tmp):
    from test_film_network import write_film
    s, p = write_film(str(tmp / "f"), sigma=0.06, jitter=0.3)
    base = ["film-network", "--sites", s, "--pairs", p, "--lam", "0.2", "--rate", "marcus", "--sizes", "1,2", "--seeds",
            "2", "--no-ablation", "--out", str(tmp / "n")]
    for lang in ("en", "zh"):
        rc, out = run(base + ["--fields", "1e5", "4e5"], lang)
        assert rc == 0 and "Poole–Frenkel" in out, out
        if lang == "zh":
            assert "斜率" in out and "networks" not in out, out
    j = json.loads((tmp / "n.json").read_text(encoding="utf-8"))
    rows = j["carriers"]["hole"]["mu_F"]
    assert [x["F"] for x in rows] == [0, 1e5, 4e5] and rows[0]["ratio"] == 1
    assert run(base + ["--fields", "-1"])[0] != 0
    assert "--squared" in run(["ref-pairs", "--help"])[1] and "--squared" in run(["votca-pairs", "--help"])[1]


def test_no_program_names():
    from mobility_tool import gui_domains as G
    from mobility_tool.cli import build_parser
    import argparse
    ap = build_parser()
    sub = next(a for a in ap._actions if isinstance(a, argparse._SubParsersAction))
    txt = " ".join([ap.format_help(), repr(G.NEWS), repr(G.LABELS)] + [q.format_help() for q in sub.choices.values()])
    for f in [*ROOT.glob("*.md"), *(ROOT / "docs").rglob("*.md")]:
        txt += f.read_text(encoding="utf-8")
    assert not re.search("votca|momap", txt, re.I)


if __name__ == "__main__":
    test_iterative_solver_equals_direct()
    test_field_limits()
    test_fit_first_bin_above_one()
    test_reference_values()
    with tempfile.TemporaryDirectory() as t:
        test_cli(Path(t))
    test_no_program_names()
    print("test_film_field ok")
