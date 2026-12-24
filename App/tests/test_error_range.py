# -*- coding: utf-8 -*-
"""v2.26.4: numerical error range of film mobilities on the command line and in film-uq / film-ensemble / the material
database. Constructed films only."""
import contextlib
import io
import json
import math
import os
import sys
import tempfile
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path[:0] = [str(ROOT), str(ROOT / "examples/reliability")]
os.environ.setdefault("MPLBACKEND", "Agg")
from run_demo import demo, fixture  # noqa: E402
from mobility_tool import errorrange as ER, film_reliability as FR, i18n, vault  # noqa: E402
from mobility_tool.cli import build_parser  # noqa: E402


def run(*args):
    a = build_parser().parse_args(list(map(str, args)))
    s = io.StringIO()
    with contextlib.redirect_stdout(s):
        a.func(a)
    return s.getvalue()


def statistics():
    # χ² interval against direct sampling: the interval holds the true σ in about 95 % of the samples
    rng = np.random.default_rng(0)
    hit = [lo <= 1.0 <= hi for lo, hi in (ER.sigma_interval(rng.standard_normal(50).std(ddof=1), 50) for _ in range(2000))]
    assert 0.935 < np.mean(hit) < 0.965, np.mean(hit)
    assert ER.sigma_interval(0.1, 2) is None and ER.sigma_interval(0.0, 50) is None
    pos = np.array(list(np.ndindex((5, 5, 5))), float) * 10
    box = [np.eye(3)[k] * 50 for k in range(3)]
    assert ER.effective_number(pos, box, 0.0, 5.0) == 125
    d = pos[:, None] - pos[None]
    d -= 50 * np.rint(d / 50)
    r = np.linalg.norm(d, axis=-1)
    exact = 125 / (1 + (0.64 * np.exp(-2 * r[0][r[0] > 0] / 5.0)).sum())
    assert abs(ER.effective_number(pos, box, 0.8, 5.0) / exact - 1) < 0.01
    assert ER.solve_size([1, 2, 3], 250, 3) == 2 and ER.solve_size([4], 250, 3) == 4


def combine():
    base = {"T": 300.0, "species": {"A": {"sigma": 0.07, "n": 250, "mean": 0.0}}, "converged": True, "mu_inf": 1e-3,
            "sizes": [{"n": 1, "mu": 1e-3, "mu_all": [1e-3]}, {"n": 2, "mu": 1e-3, "mu_all": [0.9e-3, 1e-3, 1e-3 / 0.9]}],
            "sigma_error": {"species": {"A": {"sigma_eV": .07, "low_eV": .064, "high_eV": .077, "n": 250, "n_eff": 250}},
                            "ln_shift": [0.5, -0.6], "size": 2}}
    e = ER.network(base)
    h = math.log(e["parts"]["networks"]["factor"])
    assert math.isclose(math.log(e["factor_low"]), math.hypot(0.6, h)) and math.isclose(math.log(e["factor_high"]), math.hypot(0.5, h))
    assert not e["order_of_magnitude"] and e["mu"] == 1e-3
    hard = json.loads(json.dumps(base))
    hard["species"]["A"]["sigma"] = 0.135
    e = ER.network(hard)
    assert [k for k, _ in e["reasons"]] == ["disorder"] and e["order_of_magnitude"]
    i18n.CLI_LANG = "zh"
    t = "\n".join(ER.lines(e, "hole"))
    assert "只能看数量级" in t and "不是与实验的误差" in t and "mCP" in t
    i18n.CLI_LANG = "en"
    t = "\n".join(ER.lines(e, "electron"))
    assert "Order of magnitude only" in t and "not checked systematically for electrons" in t and "NPB" not in t
    # not converged: only the side of the large-system value is widened, never by more than one further size step
    wide = json.loads(json.dumps(base))
    wide.update(converged=False, mu_inf=1e-9)
    wide["sizes"][0]["mu"] = 1.2e-3
    e = ER.network(wide)
    assert math.isclose(e["parts"]["size"]["ln_shift"], -math.log(1.2)) and math.isclose(e["factor_high"], ER.network(base)["factor_high"])
    assert "not complete" in "\n".join(ER.lines(e, "hole"))
    one = json.loads(json.dumps(base))
    one["sizes"][-1]["mu_all"] = [1e-3]
    assert ["networks", None] in ER.network(one)["reasons"]


def commands(root):
    d = root / "one"
    fixture(d, 31)
    q = ["--sites", d / "sites.csv", "--pairs", d / "pairs.csv", "--lam", ".16", "--lam-out", ".02", "--rate", "marcus"]
    net = ["film-network", *q, "--sizes", "1,2", "--fields", "2e5", "--no-ablation"]
    text = run(*net, "--out", d / "a")
    off = run(*net, "--no-error-range", "--out", d / "b")
    assert "Numerical error range (95%)" in text and "not the error against experiment" in text
    assert "error range" not in off
    A, B = (json.loads((d / f"{k}.json").read_text(encoding="utf-8"))["carriers"]["hole"] for k in "ab")
    e, se = A.pop("error_range"), A.pop("sigma_error")
    assert A == B and "error_range" not in B                              # the mobility does not change
    assert e["low"] < e["mu"] == A["sizes"][-1]["mu"] < e["high"] and se["ln_shift"][0] > 0 > se["ln_shift"][1]
    old = ER.network(B)                                                    # results of older versions
    assert old["parts"]["sigma"]["method"] == "gdm" and old["low"] < old["mu"] < old["high"]
    text = run("film-kmc", *q, "--carriers", "hole", "--out", d / "k")
    r = json.loads((d / "k.json").read_text(encoding="utf-8"))["carriers"]["hole"][0]
    assert "Numerical error range (95%)" in text and r["error_range"]["mu"] == r["mu_inplane"]
    off = run("film-kmc", *q, "--carriers", "hole", "--no-error-range", "--out", d / "k2")
    r2 = json.loads((d / "k2.json").read_text(encoding="utf-8"))["carriers"]["hole"][0]
    r.pop("error_range")
    assert r == r2 and "error range" not in off
    assert "single frames" in run("film-kmc", *q, "--carriers", "hole", "--frame-mode", "each", "--out", d / "k3")


def reliability(root):
    with contextlib.redirect_stdout(io.StringIO()) as s:
        demo(root)
    s = s.getvalue()
    ens = json.loads((root / "synthetic_ensemble.json").read_text(encoding="utf-8"))["summary"]
    assert ens["grade"] == "A" and not ens["error_range"]["order_of_magnitude"] and ens["error_range"]["films"] == 3
    assert "3 independent films" in s
    d = json.loads((root / "seed_01/film_network.json").read_text(encoding="utf-8"))["carriers"]["hole"]
    assert FR.assess(d)["grade"] == "B"
    d["error_range"]["reasons"] = [["wide", 20.0]]                         # the same verdict in film-uq
    r = FR.assess(d)
    assert r["grade"] == "C" and "wide_error_range" in r["flags"] and FR.assess(d, wide=False)["grade"] == "B"


def database():
    def grade(sigma):
        st = {"res": "all", "state": "cation", "n": 5000, "frames": 20, "sigma_total_eV": sigma, "sigma_static_eV": sigma}
        return vault.evaluate({"params": {"T": "300", "carrier": "hole"}, "source": "x", "goal": "film"},
                              {"status": "done", "snapshot_sha256": "0"}, {"film.json": {"stats": [st]}})
    a, b = grade(0.07), grade(0.135)
    assert a["grade"] == "screen" and b["grade"] == "review" and any("数量级" in x for x in b["issues"])
    assert set(a["metrics"]) == {"σ_total", "frames"} and any("±3 meV (250" in x for x in a["notes"]), a["notes"]


if __name__ == "__main__":
    i18n.CLI_LANG = "en"
    statistics()
    combine()
    i18n.CLI_LANG = "en"
    with tempfile.TemporaryDirectory() as tmp:
        commands(Path(tmp))
        reliability(Path(tmp) / "demo")
    database()
    print("test_error_range ok")
