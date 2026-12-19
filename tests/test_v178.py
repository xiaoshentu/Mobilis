"""2.14.3 reliability regressions. Run directly from any working directory."""
import json
import os
from pathlib import Path
import subprocess
import sys
import tempfile
from types import SimpleNamespace

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from mobility_tool import filmkmc as film, filmcoupling, filmsclc, kmc, mobility, tvcf
from mobility_tool import crystal, mlcalib
from test_all import fake_log, generate_reorg_inputs, analyze_reorg, EXAMPLE


def run(*args):
    p = subprocess.run([sys.executable, "-m", "mobility_tool", *map(str, args)], cwd=ROOT,
                       capture_output=True, text=True, encoding="utf-8",
                       env=dict(os.environ, PYTHONIOENCODING="utf-8", MPLBACKEND="Agg"))
    assert p.returncode == 0, p.stderr


def test_kmc():
    net = dict(eps=np.zeros(1), carrier="hole")
    ids = np.zeros(2, int)
    for n in (30, 31):
        r = film.kmc(net, ids, ids, np.array([[5., 0, 0], [-5., 0, 0]]), np.full(2, 1002.),
                     300, walkers=1000, hops=3000, n_record=n)
        analytic = 1002 * 25e-16 / (2 * film.KB_EV * 300)
        assert r["msd_t_s"][-1] == r["t_max_s"] and r["msd_A2"][-1][0] > 0
        assert abs(r["mu_inplane"] / analytic - 1) < .15
        assert r["completed"] and r["actual_hops"] > 0
    edges = [(i, i, np.array([d*5., 0, 0]), J, 1, None)
             for i, J in enumerate([.02, .00002]) for d in (-1, 1)]
    edges.extend((i, 1-i, np.array([0, (-1)**i*5., 0]), 1e-8, 1, None) for i in range(2))
    with np.testing.assert_raises_regex(RuntimeError, "unfinished=[1-9]"):
        kmc.run_kmc(dict(n_sites=2, edges=edges), .2, 300, site_offsets=[.15, 0], walkers=10000,
                    steps=10, burn_in=0, seed=5)
    g = kmc.graph_from_paths([dict(vector=[5, 0, 0], J=.02, count=2)], "J")
    r = kmc.run_kmc(g, .2, walkers=200, steps=40, estimator="time")
    assert np.isclose(r["msd_A2"][-1], 2*r["D_tensor_cm2_s"].trace()*r["sim_time_s"]*1e16)
    assert r["hops"] > 0 and r["unfinished"] == 0


def test_mcp():
    base = ROOT / "mobility_tool/cases/mcp/reference"
    net = film.build_network(film.read_sites(base / "mcp_sd_sites.csv"),
                             filmcoupling.read_pairs_csv(base / "mcp_cpl_pairs.csv"), "hole")
    exact = film.zero_field_mobility(net, .09, 0, 298, "marcus")["mu_inplane"]
    r = film.kmc(net, *film.edge_rates(net, .09, 0, 298, "marcus"), 298, seed=1)
    print("mCP 298 K", r["mu_inplane"], exact, r["actual_hops"])
    assert r["msd_t_s"][-1] == r["t_max_s"] and r["mu_inplane"] > 0
    assert abs(r["mu_inplane"] - exact) < 5*r["mu_err"]
    for row in json.loads((base / "mcp_kmc.json").read_text())["carriers"]["hole"][0]["mu_T"]:
        v = film.zero_field_mobility(net, .09, 0, row["T"], "marcus")
        np.testing.assert_allclose(v["mu_inplane"], row["mu_inplane"], rtol=1e-8)


def test_limits():
    # Independent 80-decimal Bessel sums, n=-30..30.
    for T, expected in [(30, 2.76907696702449e11), (40, 8.032348689591846e11),
                        (77, 3.306831454106316e12), (300, 6.793132919411907e12)]:
        k = film.rate(.02**2, np.array([0, .02, -.02]), .2, .05, T)
        np.testing.assert_allclose(k[0], expected, rtol=1e-10)
        np.testing.assert_allclose(k[1]/k[2], np.exp(-.02/(film.KB_EV*T)), rtol=1e-9)
    batch = film.rate(.02**2, 0., .2, .05, np.array([30., 300.]), hw=np.array([.2, .2]))
    np.testing.assert_allclose(batch, [2.76907696702449e11, 6.793132919411907e12], rtol=1e-10)
    with np.testing.assert_raises(ValueError):
        filmsclc.jv_curve(None, 100, [-5., 5.], 1e20)
    assert tvcf.tadf_kinetics(0, 0, 1e6, 1e5)["PLQY_total"] == 0
    for bad in (-2, 1.9, 0, np.nan, True, None):
        with np.testing.assert_raises(ValueError):
            mobility.compute_mobility(.2, [dict(r=5, J_meV=20, count=bad)])


def test_gui_graph():
    from mobility_tool.gui import StructureTab, _require_complete_graph
    c = crystal.read_cif(ROOT / "tests/data/pentacene_RT.cif")
    mols = crystal.find_molecules(c)
    jobs = []
    app = SimpleNamespace(data={}, run_bg=lambda label, work, done: jobs.append(work()))
    box = SimpleNamespace(crys=c, mols=mols, app=app, dimer_res=None, ref=SimpleNamespace(get=lambda: "1"),
                          cut=SimpleNamespace(get=lambda: "4"), crit=SimpleNamespace(get=lambda: "最短"),
                          lattice_couplings=None)
    StructureTab.eht_all(box)
    _, selected, full = jobs.pop()
    assert len(full) > len(selected)
    box._lattice_cache = (c, mols, 4., "atom", selected, full)
    app.data["crystal_couplings"] = selected
    for car in ("hole", "electron"):
        g = kmc.graph_from_crystal(c, mols, StructureTab.lattice_couplings(box), carrier=car)
        _require_complete_graph(g)
        assert len(g["edges"]) == 24
    box.cut.get = lambda: "5"
    with np.testing.assert_raises(ValueError):
        StructureTab.lattice_couplings(box)


def test_files():
    with tempfile.TemporaryDirectory() as d:
        p = Path(d)
        run("mobility", "--config", "examples/mobility_config.json", "--temp", 350,
            "--rate", "marcus-lz", "--omega-eff", 1000, "--json", p / "m.json")
        row = json.loads((p / "m.json").read_text())[0]
        assert row["temperature_K"] == 350 and row["rate"] == "marcus-lz"
        run("ml-calib", "examples/ml_calib_demo/crystals_tlt_vs_exp.csv", "--models", "linear", "--out", p / "cal")
        j = json.loads((p / "cal.json").read_text())
        assert j["selected"] == "linear" and "raw" in j["models"]
        train, valid = mlcalib._impute(np.array([[1.], [np.nan]]), np.array([[100.], [np.nan]]))
        assert train[1, 0] == valid[1, 0] == 1.
        generate_reorg_inputs(EXAMPLE, d)
        for state, E in [("neutral", [-232., -231.65, -231.99]), ("cation", [-231.653, -231.996]),
                         ("anion", [-231.9935, -231.997])]:
            s = fake_log(E)
            if state == "cation":
                s = "Error termination".join(s.rsplit("Normal termination", 1))
            (p / ("benzene_" + state + ".log")).write_text(s)
        r = analyze_reorg(d)
        assert r["invalid_steps"] and "hole" not in r["results"] and "electron" in r["results"]


if __name__ == "__main__":
    for fn in (test_limits, test_gui_graph, test_files, test_kmc, test_mcp):
        fn()
        print(fn.__name__, "OK", flush=True)
