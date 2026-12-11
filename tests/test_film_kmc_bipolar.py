# -*- coding: utf-8 -*-
"""film-kmc-mc --carrier both: holes and electrons with Coulomb interaction and recombination (mckmc.simulate_bipolar,
v1.82); film-workflow / film-kmc --rate mlj2 with λ1, λ2 taken from the film-lambda JSON.

Synthetic slab of test_film_network. Checks: one pair without Coulomb (ε_r → ∞) drifts with the exact single-carrier
mobility for both signs; with Coulomb (ε_r = 3) pairs recombine and γ / γ_Langevin is of order one; in a host with
10% guest molecules that trap both carriers, most excitons form on the guest; a finite capture rate gives fewer
recombinations than instant capture; the command runs in English and Chinese. mlj2: film-kmc reads λ2/λ1 per species
from --lambda-json (same μ as the explicit --lam-split), and film-workflow passes --rate mlj2 and --lam-split on."""
import json
import os
import subprocess
import sys
from pathlib import Path

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
sys.path.insert(0, ROOT)
os.environ.setdefault("MPLBACKEND", "Agg")
_src = open(os.path.join(HERE, "test_film_network.py"), encoding="utf-8").read()
exec(_src[:_src.index("s_csv, p_csv = write_film")])               # write_film, TMP, K, FC, SN, A

from mobility_tool import mckmc as MC  # noqa: E402
from mobility_tool.filmsclc import mean_field_mobility  # noqa: E402


def add_anion(s_csv, guest_every=0, depth=0.3):
    lines = open(s_csv).read().splitlines()
    out = [lines[0] + ",E_anion_eV"]
    for k, ln in enumerate(lines[1:]):
        c = ln.split(",")
        if guest_every and k % guest_every == 0:
            c[1] = "GST"
            c[-1] = f"{-depth:.3f}"
        out.append(",".join(c + [c[-1]]))
    open(s_csv, "w").write("\n".join(out) + "\n")


s_csv, p_csv = write_film(str(TMP / "flat"))
add_anion(s_csv)
sites, pairs = K.read_sites(s_csv), FC.read_pairs_csv(p_csv)
box0 = SN.lattice_from_pairs(sites, pairs)
nh, box = SN.tile(K.build_network(sites, pairs, "hole"), box0, 2)
ne, _ = SN.tile(K.build_network(sites, pairs, "electron"), box0, 2)
T, lam, F = 300.0, 0.2, (1e5, 0.0, 0.0)
th, te = MC.rate_tables(nh, lam, 0.0, T, "marcus"), MC.rate_tables(ne, lam, 0.0, T, "marcus")
mu1, _ = mean_field_mobility(nh, K.edge_rates(nh, lam, 0.0, T, "marcus", 0.2, F), 1e-9, np.asarray(F), T)
# one pair, no Coulomb: both drift with μ₁ (two of 432 sites occupied)
r = MC.simulate_bipolar(nh, ne, box, th, te, 1, F, T, eps_r=1e9, r_cut=30, steps=6000, seed=1)
for key in ("mu_hole_cm2_Vs", "mu_electron_cm2_Vs"):
    assert abs(r[key] / mu1 - 1) < 0.02, (key, r[key], mu1)
# Coulomb: recombination of order Langevin
r = MC.simulate_bipolar(nh, ne, box, th, te, 4, F, T, eps_r=3.0, r_cut=60, steps=10000, seed=2)
assert r["recombinations"] > 50 and 0.1 < r["gamma_ratio"] < 3, r
# finite capture rate: fewer recombinations
r2 = MC.simulate_bipolar(nh, ne, box, th, te, 4, F, T, eps_r=3.0, r_cut=60, k_rec=1e8, steps=10000, seed=2)
assert r2["recombinations"] < r["recombinations"], (r2["recombinations"], r["recombinations"])
# guests trapping both carriers collect the excitons
g_csv, gp_csv = write_film(str(TMP / "guest"))
add_anion(g_csv, guest_every=10)
gs, gp = K.read_sites(g_csv), FC.read_pairs_csv(gp_csv)
gas = {"HOS": {"IP": 0.0, "EA": 0.0}, "GST": {"IP": 0.0, "EA": 0.0}}
gh, gb = SN.tile(K.build_network(gs, gp, "hole", gas), box0, 2)
ge, _ = SN.tile(K.build_network(gs, gp, "electron", gas), box0, 2)
rg = MC.simulate_bipolar(gh, ge, gb, MC.rate_tables(gh, lam, 0.0, T, "marcus"), MC.rate_tables(ge, lam, 0.0, T, "marcus"),
                         4, F, T, eps_r=3.0, r_cut=60, steps=10000, seed=3)
on_guest = sum(v for k, v in rg["exciton_sites"].items() if "GST" in k)
assert rg["recombinations"] > 20 and on_guest > 0.5, rg["exciton_sites"]

env = dict(os.environ, PYTHONPATH=ROOT)
for lang in ("en", "zh"):
    out = str(TMP / f"bp_{lang}")
    p = subprocess.run([sys.executable, "-m", "mobility_tool", "--lang", lang, "film-kmc-mc", "--sites", g_csv,
                        "--pairs", gp_csv, "--gas", "HOS:IP=0,EA=0", "GST:IP=0,EA=0", "--lam", "0.2", "--rate",
                        "marcus", "--lam-out", "0", "--carrier", "both", "--fractions", "0.01", "--steps", "3000",
                        "--out", out], capture_output=True, text=True, env=env, timeout=600)
    assert p.returncode == 0, p.stdout + p.stderr
    d = json.load(open(out + ".json", encoding="utf-8"))
    assert d["carrier"] == "both" and len(d["rows"]) == 1 and Path(out + ".png").exists()
    if lang == "zh":
        assert "复合" in p.stdout, p.stdout

# mlj2: λ2/λ1 from the film-lambda JSON
lj = {"species": {"HOS": {"hole": {"lambda_eV": 0.25, "lambda1_eV": 0.10, "lambda2_eV": 0.15}}},
      "kmc": {"hole": {"lam": {"HOS": {"q": 0.25, "cl": 0.0, "hw": 0.17}}, "lam_out": 0.1, "gas": {}}}}
ljp = str(TMP / "lam.json")
json.dump(lj, open(ljp, "w"))
mus = []
for extra in ([], ["--lam-split", "HOS=0.10,0.15"], ["--lam-split", "HOS=0.15,0.15"]):
    out = str(TMP / f"k{len(mus)}")
    p = subprocess.run([sys.executable, "-m", "mobility_tool", "film-kmc", "--sites", s_csv, "--pairs", p_csv,
                        "--lambda-json", ljp, "--rate", "mlj2", "--carriers", "hole", "--out", out] + extra,
                       capture_output=True, text=True, env=env, timeout=600)
    assert p.returncode == 0, p.stdout + p.stderr
    if not extra:
        assert "from --lambda-json" in p.stdout and "HOS 1.50" in p.stdout, p.stdout
    mus.append(json.load(open(out + ".json", encoding="utf-8")))
key = lambda d: json.dumps(d.get("hole", d).get("mu_zero_field", d.get("hole", d)), sort_keys=True, default=str)  # noqa: E731
assert key(mus[0]) == key(mus[1]) and key(mus[0]) != key(mus[2])
wd = TMP / "wf"
p = subprocess.run([sys.executable, "-m", "mobility_tool", "film-workflow", "--gro", "a.gro", "--species", "HOS=hos",
                    "--rate", "mlj2", "--lam-split", "HOS=0.1,0.15", "--outdir", str(wd)],
                   capture_output=True, text=True, env=env, timeout=120)
assert p.returncode == 0, p.stdout + p.stderr
bat = (wd / "run_film.bat").read_bytes().decode("gbk")
assert "--rate mlj2 --lam-split HOS=0.1,0.15" in bat, bat
print("test_film_kmc_bipolar OK")
