# -*- coding: utf-8 -*-
"""v2.0.0: (1) site-conf --conf-source env: the conformational term from the embedded single points minus the
site-disorder shift of the same molecule and frame (static width inside the film, compared with the gas phase);
(2) film-kmc reports the mobility as a range (direct – non-dispersive extrapolation) and runs the extrapolation by
itself when fewer than 20 sites are effectively occupied; a --lambda-json without a kmc section gives a message;
(3) film-network --lambda-json (λ, λ_out per carrier as film-kmc) and --temperatures (μ(T) of the largest networks,
GDM / Arrhenius fit)."""
import csv
import json
import os
import subprocess
import sys
import tempfile

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
CASE = os.path.join(ROOT, "mobility_tool", "cases", "mcp")
REF = os.path.join(CASE, "reference")
HA = 27.211386245988


def run(args, cwd, ok=True):
    r = subprocess.run([sys.executable, "-m", "mobility_tool"] + args, cwd=cwd, capture_output=True, text=True,
                       encoding="utf-8", env=dict(os.environ, MOBILIS_LANG="en", PYTHONPATH=ROOT,
                                                  PYTHONIOENCODING="utf-8", OPENBLAS_NUM_THREADS="1"), timeout=900)
    if ok:
        assert r.returncode == 0, r.stdout[-1500:] + r.stderr[-1500:]
    return r


def log(path, e):
    open(path, "w").write(f" SCF Done:  E(RwB97XD) =  {e:.9f}     A.U.\n Normal termination of Gaussian 16\n")


def static_sigma(vals):
    """Static σ of {mol: [values]} corrected for the finite number of frames (as filmconf.dft_static)."""
    rep = [v for v in vals.values() if len(v) > 1]
    means = np.array([np.mean(v) for v in rep])
    fl = np.concatenate([np.asarray(v) - np.mean(v) for v in rep])
    sd = np.sqrt(np.sum(fl ** 2) / sum(len(v) - 1 for v in rep))
    nn = np.mean([len(v) for v in rep])
    return float(np.sqrt(max(means.std(ddof=1) ** 2 - sd ** 2 / nn, 0)))


def conf_env(d):
    g = ["--gro", os.path.join(CASE, "md", "mCP_bulk_frames.gro"), "--species", "mCP=" + os.path.join(CASE, "mCP"),
         "--frames", "0"]
    sites = os.path.join(REF, "mcp_sd_sites.csv")
    run(["site-conf"] + g + ["--export", "conf", "--n-conf", "5", "--repeat-frames", "3", "--embed", "12",
                             "--embed-carriers", "hole", "--quiet"], d)
    rows = list(csv.DictReader(open(os.path.join(d, "conf", "conformers.csv"), encoding="utf-8")))
    assert len(rows) == 15
    assert os.path.exists(os.path.join(d, "conf", "conf_000", "cation_emb.gjf"))
    ec = {(int(r["frame"]), int(r["mol"])): float(r["E_cation_eV"])
          for r in csv.DictReader(open(sites, encoding="utf-8-sig")) if r.get("E_cation_eV", "").strip()}
    rng = np.random.default_rng(5)
    mols = sorted({r["mol"] for r in rows})
    off = {m: rng.normal(0, 0.08) for m in mols}              # gas-phase static conformational shift
    gas, env = {}, {}
    for r in rows:
        k = (int(r["frame"]), int(r["mol"]))
        dd = os.path.join(d, "conf", f"conf_{int(r['conf']):03d}")
        ip = 6.6 + off[r["mol"]] + rng.normal(0, 0.03)
        ip_env = 0.4 * off[r["mol"]] + rng.normal(0, 0.02)      # screened in the film
        log(os.path.join(dd, "neutral.log"), -1000.0)
        log(os.path.join(dd, "cation.log"), -1000.0 + ip / HA)
        log(os.path.join(dd, "neutral_emb.log"), -1000.5)
        log(os.path.join(dd, "cation_emb.log"), -1000.5 + (5.9 + ec[k] + ip_env) / HA)
        gas.setdefault(r["mol"], []).append(ip)
        env.setdefault(r["mol"], []).append(5.9 + ip_env)
    # needs --sites
    r = run(["site-conf"] + g + ["--calibrate", "conf", "--conf-source", "env", "--quiet"], d, ok=False)
    assert r.returncode != 0 and "--conf-source env" in (r.stdout + r.stderr), r.stdout + r.stderr
    out = run(["site-conf"] + g + ["--calibrate", "conf", "--conf-source", "env", "--conf-model", "gauss",
                                   "--sites", sites, "--out", "sc_env", "--quiet"], d).stdout
    js = json.load(open(os.path.join(d, "sc_env.json"), encoding="utf-8"))
    assert js["conf_source"] == "env"
    scr = js["screening"]["mCP"]["IP"]
    assert abs(scr["gas"]["sigma_static_corr_eV"] - static_sigma(gas)) < 1e-6
    assert abs(scr["env"]["sigma_static_corr_eV"] - static_sigma(env)) < 1e-6, (scr, static_sigma(env))
    assert scr["ratio_static"] < 0.8, scr
    md = js["fits"]["mCP"]["model"]["IP"]
    assert md["kind"] == "gauss" and abs(md["sigma_static_eV"] - static_sigma(env)) < 1e-6
    assert "EA" not in js["fits"]["mCP"]["model"]          # hole-only embedded jobs, no anion
    assert os.path.exists(os.path.join(d, "sc_env_sites.csv"))
    assert "in the film" in out or "screened" in out, out[-1500:]
    # the gas-phase source keeps its old result
    run(["site-conf"] + g + ["--calibrate", "conf", "--conf-model", "gauss", "--sites", sites, "--out", "sc_gas",
                             "--quiet"], d)
    jg = json.load(open(os.path.join(d, "sc_gas.json"), encoding="utf-8"))
    assert abs(jg["fits"]["mCP"]["model"]["IP"]["sigma_static_eV"] - static_sigma(gas)) < 1e-6


def kmc_range(d):
    base = ["--sites", os.path.join(REF, "mcp_sd_sites.csv"), "--pairs", os.path.join(REF, "mcp_cpl_pairs.csv"),
            "--carriers", "hole"]
    out = run(["film-kmc"] + base + ["--lam", "0.09", "--lam-out", "0.02", "--out", "k1"], d).stdout
    rep = json.load(open(os.path.join(d, "k1.json"), encoding="utf-8"))["carriers"]["hole"][0]
    assert rep["n_eff_sites"] < 20 and rep["nondispersive"]["auto"] is True
    m = rep["mu_report"]
    assert not m["converged"] and m["low"] <= m["mu"] <= m["high"] and m["low"] < m["high"], m
    assert abs(m["extrapolated"] - rep["nondispersive"]["mu_inplane"]["mu_extrap"]["300"]) < 1e-15
    assert "low_zz" in m and "conclusion" in out.lower(), out[-800:]
    run(["film-kmc"] + base + ["--lam", "0.09", "--lam-out", "0.02", "--no-auto-range", "--out", "k2"], d)
    r2 = json.load(open(os.path.join(d, "k2.json"), encoding="utf-8"))["carriers"]["hole"][0]
    assert "nondispersive" not in r2 and r2["mu_report"]["low"] == r2["mu_report"]["high"] == r2["mu_inplane"]
    r = run(["film-kmc"] + base + ["--lambda-json", os.path.join(REF, "lambda.json")], d, ok=False)
    assert r.returncode != 0 and "Traceback" not in r.stderr and "--lambda-json" in r.stdout + r.stderr


def network(d):
    lj = os.path.join(d, "fl.json")
    json.dump({"kmc": {"hole": {"lam": 0.09, "lam_out": 0.02}}}, open(lj, "w"))
    base = ["film-network", "--sites", os.path.join(REF, "mcp_sd_sites.csv"), "--pairs",
            os.path.join(REF, "mcp_cpl_pairs.csv"), "--sizes", "1,2", "--seeds", "2", "--no-ablation"]
    out = run(base + ["--lambda-json", lj, "--temperatures", "250", "300", "350", "--out", "n1"], d).stdout
    js = json.load(open(os.path.join(d, "n1.json"), encoding="utf-8"))["carriers"]["hole"]
    assert js["lam_out"] == 0.02 and "0.1 eV (default)" not in out
    assert [x["T"] for x in js["mu_T"]] == [250.0, 300.0, 350.0] and js["mu_T"][0]["n"] == 2
    mus = [x["mu"] for x in js["mu_T"]]
    assert mus[0] < mus[1] < mus[2]
    assert "sigma_GDM_eV" in js["mu_T_fit"] and js["mu_T_fit"]["sigma_GDM_eV"] > 0
    assert all("n_eff_sites" in x for x in js["sizes"])
    out = run(base + ["--lam", "0.09", "--sizes", "1", "--seeds", "1", "--out", "n2"], d).stdout
    assert "0.1 eV (default)" in out
    r = run(base + ["--out", "n3"], d, ok=False)
    assert r.returncode != 0 and "--lambda-json" in r.stdout + r.stderr


def main():
    with tempfile.TemporaryDirectory() as d:
        conf_env(d)
        kmc_range(d)
        network(d)
    print("test_v159 OK")


if __name__ == "__main__":
    main()
