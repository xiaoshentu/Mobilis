# -*- coding: utf-8 -*-
"""v2.21.0: mobility at the field and carrier density of a measurement (film-network --experiment), corrected mean-field
occupation of filmsclc, optional combined model of the conformational disorder. Only the new parts."""
import json
import os
import sys
import tempfile
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT))
sys.path.insert(0, str(ROOT / "tests"))
from mobility_tool import filmconf as FCF  # noqa: E402
from mobility_tool import filmkmc as K  # noqa: E402
from mobility_tool import filmsclc as S  # noqa: E402
from mobility_tool import stochnet as SN  # noqa: E402
from test_film_field import cube, run  # noqa: E402

T = 300.0


def test_occupation_low_field_equals_equilibrium():
    """At low field the mean-field solution is the Fermi distribution, also where deep sites are filled."""
    net = cube(7, 0.12, seed=2)
    F = (0.0, 0.0, 1e3)
    for frac in (1e-6, 1e-3, 1e-2, 0.1, 0.4):
        eq = S.equilibrium_mobility(net, K.edge_rates(net, 0.2, 0.05, T, "marcus"), frac, T)[2, 2]
        mu, info = S.mean_field_mobility(net, K.edge_rates(net, 0.2, 0.05, T, "marcus", field=F), frac, F, T)
        assert info["converged"] and abs(mu / eq - 1) < 0.01, (frac, mu, eq)
    one = K.zero_field_mobility(net, 0.2, 0.05, T, "marcus")["mu_tensor_cm2_Vs"][2, 2]
    assert abs(S.equilibrium_mobility(net, K.edge_rates(net, 0.2, 0.05, T, "marcus"), 1e-9, T)[2, 2] / one - 1) < 1e-4


def test_occupation_balance_at_high_field():
    """Residual of the exclusion master equation at a high field and density."""
    net = cube(6, 0.10, seed=4)
    F = np.array([0.0, 0.0, 5e5])
    e = K.edge_rates(net, 0.2, 0.05, T, "marcus", field=F)
    keep = K.stationary_occupation
    mu, info = S.mean_field_mobility(net, e, 0.05, F, T)
    assert info["converged"]
    # independent solution: explicit relaxation of dp/dt from the uniform occupation
    from scipy.integrate import solve_ivp
    i, j, r, k = e
    n = len(net["eps"])
    tau = 1 / np.median(k)

    def rhs(_, p):
        f = p[i] * k * (1 - p[j])
        return tau * (np.bincount(j, f, n) - np.bincount(i, f, n))
    p = solve_ivp(rhs, (0, 1e7), np.full(n, 0.05), method="BDF", rtol=1e-8, atol=1e-12).y[:, -1]
    ref = float(((p[i] * k * (1 - p[j])) @ (r[:, 2] * 1e-8)) / p.sum() / F[2])
    assert abs(mu / ref - 1) < 2e-3, (mu, ref)
    assert keep is K.stationary_occupation


def test_carrier_density():
    n = SN.carrier_density("tof", 4.13e5, 1200, 3.0)
    assert abs(n / 5.71e15 - 1) < 0.01, n                              # ε F / (e L)
    # Mott–Gurney profile n(x) = 3/4 ε V / (e L²) √(L/x): mean = 3/2 ε V / (e L²)
    x = (np.arange(200000) + 0.5) / 200000
    V, L = 5.0, 1e-5
    prof = 0.75 * 3 * SN.EPS0 * V / (SN.Q_E * L ** 2) / np.sqrt(x)
    assert abs(SN.carrier_density("sclc", V / L, 100, 3.0) / prof.mean() - 1) < 2e-3
    net = cube(4, 0.0)
    box = [np.array([32.0, 0, 0]), np.array([0, 32.0, 0]), np.array([0, 0, 32.0])]
    assert abs(SN.site_density(net, box) / (1 / (8e-8) ** 3) - 1) < 1e-9
    for bad in (dict(density=1e22), dict(density=-1.0)):
        try:
            SN.experiment_conditions(2e21, [1e5], **bad)
            raise AssertionError("density out of range accepted")
        except ValueError:
            pass


def test_size_scan_conditions():
    net = cube(5, 0.11, seed=1)
    box = [np.array([40.0, 0, 0]), np.array([0, 40.0, 0]), np.array([0, 0, 40.0])]
    ns = SN.site_density(net, box)
    cond = SN.experiment_conditions(ns, [1e5], density=1e-8 * ns) + SN.experiment_conditions(ns, [1e5], density=0.02 * ns)
    res = SN.size_scan(net, box, [2], 0.2, 0.05, T, "marcus", seeds=2, a_xi=(0.0, 1.0), fields=[1e5], conditions=cond)
    lo, hi = res["conditions"]
    assert abs(lo["mu"] / lo["mu_single"] - 1) < 1e-3                  # empty film: one carrier
    assert abs(lo["mu_single"] / res["mu_F"][1]["mu"] - 1) < 1e-9      # the same networks as --fields
    assert hi["filling_ratio"] > 1.5


def conformers(rng, n_all=250, n_sel=16, frames=3, b=1.5, sx=0.025, rest=0.04, dyn=0.05, ranked=True):
    """Known truth: static σ² = b² sx² + rest². Selection along x, as site-conf --export does."""
    x = sx * rng.standard_normal(n_all)
    y = b * x + rest * rng.standard_normal(n_all)
    dx = dyn * rng.standard_normal((n_all, 20))
    lv = [{"frame": f, "res": "M", "mol": m, "eH": -(11.0 + x[m] + dx[m, f]), "eL": -8.0} for m in range(n_all)
          for f in range(20)]
    o = np.argsort(x)
    sel = o[np.linspace(0, n_all - 1, n_sel).astype(int)] if ranked else rng.choice(n_all, n_sel, False)
    cc = [{"conf": 0, "frame": f, "res": "M", "mol": int(m), "eH": -(11.0 + x[m] + dx[m, f]), "eL": -8.0,
           "IP": 6.0 + y[m] + b * dx[m, f] + 0.03 * rng.standard_normal(), "EA": None, "IP_emb": None, "EA_emb": None}
          for m in sel for f in range(frames)]
    return lv, cc, (b * b * sx * sx + rest * rest) ** 0.5


def test_combined_model():
    rng = np.random.default_rng(0)
    comb, direct, inside, sims = [], [], 0, 60
    for _ in range(sims):
        lv, cc, true = conformers(rng)
        c = FCF.combined_static(lv, cc, "IP", "M", draws=200)
        comb.append(c["sigma_static_eV"] ** 2)
        direct.append(FCF.dft_static(cc, "IP", "M")["sigma_static_corr_eV"] ** 2)
        inside += c["sigma_lo_eV"] <= true <= c["sigma_hi_eV"]
    c_, d_ = np.mean(comb) ** 0.5 / true, np.mean(direct) ** 0.5 / true
    print(f"combined {c_:.2f}, direct {d_:.2f} of the true σ; the interval holds it in {inside / sims:.0%}")
    assert abs(c_ - 1) < 0.10 and d_ > c_ + 0.05 and inside / sims > 0.45
    f = FCF.calibrate(lv, cc, "combined")["M"]["model"]["IP"]
    st = FCF.split_static(lv, "dE_cation", "M")["sigma_static_corr_eV"]
    assert f["kind"] == "combined" and abs(st / f["sigma_static_eV"] - 1) < 0.15, (st, f)
    # optional only: the default keeps its former choice
    assert FCF.calibrate(lv, cc, "auto")["M"]["model"]["IP"]["kind"] in ("map", "gauss")
    try:
        FCF.calibrate(lv, [c for c in cc if c["frame"] == 0], "combined")
        raise AssertionError("combined without repeated frames accepted")
    except ValueError as e:
        assert "repeat-frames" in str(e)


def test_network_tof(tmp):
    """Transients through films of the full thickness: ordered cells give back the drift mobility."""
    import argparse
    from mobility_tool import cli_advanced as CA
    net = cube(4, 0.0)
    box = [np.array([32.0, 0, 0]), np.array([0, 32.0, 0]), np.array([0, 0, 32.0])]
    a = argparse.Namespace(thickness=100.0, tof_films=1, temperature=T, rate="marcus", hw=0.2, seed=1)
    res = {"a": 0.0, "xi_A": 1.0, "species": {"M": {"mean": 0.0, "sigma": 0.0}}}
    CA._network_tof(a, net, box, res, [1e5], 0.2, 0.05, str(tmp / "tof.png"))
    mu = SN.field_mobility(net, 0.2, 0.05, T, 1e5, "marcus")
    assert abs(res["tof"]["rows"][0]["mu_half"] / mu - 1) < 0.1 and (tmp / "tof.png").stat().st_size > 1000
    json.dumps(res)


def test_cli(tmp):
    from test_film_network import write_film
    s, p = write_film(str(tmp / "f"), sigma=0.08, jitter=0.3)
    base = ["film-network", "--sites", s, "--pairs", p, "--lam", "0.2", "--rate", "marcus", "--sizes", "1,2", "--seeds",
            "2", "--no-ablation", "--out", str(tmp / "n")]
    for lang, word in (("en", "measuring conditions"), ("zh", "实验条件下的迁移率")):
        rc, out = run(base + ["--experiment", "tof", "--thickness", "1200", "--voltages", "20", "50", "--tof-films",
                              "0"], lang)
        assert rc == 0 and word in out, out
        assert lang == "en" or ("one carrier" not in out and "upper bound" not in out), out
    h = json.loads((tmp / "n.json").read_text(encoding="utf-8"))["carriers"]["hole"]
    assert [round(x["V"]) for x in h["conditions"]] == [20, 50] and h["experiment"]["kind"] == "tof"
    assert abs(h["conditions"][1]["F"] - 50 / 1.2e-4) < 1
    rc, out = run(base + ["--experiment", "sclc", "--thickness", "100", "--fields", "2e5"])
    assert rc == 0 and "SCLC" in out, out
    rc, out = run(base + ["--density", "1e18", "--fields", "2e5"])
    assert rc == 0 and "1e+18" in out, out
    assert "--thickness" in run(base + ["--experiment", "tof", "--fields", "2e5"])[1]
    assert "--voltages" in run(base + ["--experiment", "tof", "--thickness", "1200"])[1]
    w = ["film-workflow", "--gro", "a.gro", "--species", "M=M", "--outdir", str(tmp), "--rate", "marcus"]
    rc, out = run(w + ["--conf-dir", "conf", "--conf-model", "combined", "--experiment", "tof", "--thickness", "1200",
                       "--voltages", "20", "50"])
    bat = (tmp / "run_film.bat").read_bytes().decode("gbk")
    assert rc == 0 and "--conf-model combined" in bat and "--experiment tof --thickness 1200" in bat, out + bat
    line = next(x for x in bat.splitlines() if "mobility_tool film-network " in x)
    assert "_conf_sites.csv" in line and "--voltages 20 50" in line
    from mobility_tool.cli import build_parser
    build_parser().parse_args(line.split(" -m mobility_tool ")[1].split(" >>")[0].split())
    run(w)
    bat = (tmp / "run_film.bat").read_bytes().decode("gbk")
    assert "site-conf" not in bat and "film-network" not in bat         # both steps only on request


if __name__ == "__main__":
    test_occupation_low_field_equals_equilibrium()
    test_occupation_balance_at_high_field()
    test_carrier_density()
    test_size_scan_conditions()
    test_combined_model()
    with tempfile.TemporaryDirectory() as t:
        test_network_tof(Path(t))
        test_cli(Path(t))
    print("test_film_experiment ok")
