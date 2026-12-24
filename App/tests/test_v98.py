"""v1.61.0: non-adiabatic–adiabatic unified hopping rate (--rate marcus-lz).
k = κ_el ν_n exp(−ΔE‡/kT), Landau–Zener κ_el = 2P/(1+P), exact two-state adiabatic barrier ΔE‡.
Checked: J → 0 gives Marcus; ΔG = 0 barrier (λ − 2J)²/4λ; ΔG ≠ 0 barrier to first order in J;
detailed balance; saturation at large J; λ-weighted ω_eff; analytic tensor = crystal-graph KMC; CLI."""
import os
import subprocess
import sys
import tempfile

import numpy as np

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, ROOT)

from mobility_tool import mobility as M  # noqa: E402
from mobility_tool.kmc import graph_from_paths, run_kmc  # noqa: E402

LAM, T, W = 0.2, 300.0, 1450.0
KT = M.KB_EV * T


def main():
    # 1 non-adiabatic limit
    for j in (1e-5, 1e-4):
        r = M.lz_rate(j, LAM, T, 0.0, W) / M.marcus_rate(j, LAM, T)
        assert abs(r - np.exp(j / KT)) < 1e-3 * r, r          # κ_el → Marcus prefactor; barrier lowered by J
    # 2 barrier: ΔG = 0 analytic, ΔG ≠ 0 numeric
    for j in (0.005, 0.03, 0.08):
        assert abs(M.adiabatic_barrier(j, LAM) - (LAM - 2 * j) ** 2 / (4 * LAM)) < 1e-12
        assert abs(M.adiabatic_barrier(j, LAM, 1e-9) - (LAM - 2 * j) ** 2 / (4 * LAM)) < 1e-6
    assert M.adiabatic_barrier(0.12, LAM) == 0.0
    # ΔG ≠ 0: the top of the adiabatic surface leaves the crossing point, the barrier is lowered by J√(1 − ΔG²/λ²)
    # to first order (the literature form E²/4λ − Δ takes J); check the first-order term and the J² remainder
    dg = 0.05
    for j in (0.001, 0.0005):
        first = (LAM - dg) ** 2 / (4 * LAM) - j * np.sqrt(1 - (dg / LAM) ** 2)
        assert abs(M.adiabatic_barrier(j, LAM, dg) - first) < 5 * j ** 2 / LAM, j
    b = M.adiabatic_barrier(np.array([0.01, 0.02]), LAM, np.array([0.0, -0.03]))
    assert b.shape == (2,) and b[1] < (LAM - 0.03) ** 2 / (4 * LAM)
    # 3 detailed balance
    for dg in (0.02, 0.07):
        kf, kb = M.lz_rate(0.03, LAM, T, dg, W), M.lz_rate(0.03, LAM, T, -dg, W)
        assert abs(kf / kb - np.exp(-dg / KT)) < 1e-9
    # 4 saturation: κ → 1, k grows slower than J² and stays finite
    d = M.lz_details(np.array([0.005, 0.02, 0.06, 0.09]), LAM, T, 0.0, W)
    assert d["kappa"][-1] > 0.95 and np.all(np.diff(d["kappa"]) > 0)
    km = M.marcus_rate(np.array([0.06, 0.09]), LAM, T)
    assert d["k"][-1] / d["k"][-2] < (0.09 / 0.06) ** 2 * np.exp((d["barrier_eV"][-2] - d["barrier_eV"][-1]) / KT)
    assert np.all(np.isfinite(km)) and not d["barrierless"][-1]
    try:
        M.lz_rate(0.01, LAM, T)
        raise AssertionError("no ω_eff accepted")
    except ValueError:
        pass
    # 5 effective frequency
    modes = [(400.0, 0.5), (1600.0, 0.5)]
    lam_j = np.array([400 * 0.5, 1600 * 0.5])
    ref = np.sqrt(np.sum(lam_j * np.array([400.0, 1600.0]) ** 2) / lam_j.sum())
    assert abs(M.omega_eff_from_modes(modes) - ref) < 1e-9
    # 6 mobility: small J → Marcus; result fields
    paths = [{"name": "a", "vector": [5, 0, 0], "J_meV": 30, "count": 2},
             {"name": "b", "vector": [0, 6, 0], "J_meV": 8, "count": 2},
             {"name": "c", "vector": [3, 3, 4], "J_meV": 1, "count": 2}]
    lz = M.compute_mobility(LAM, paths, T, rate="marcus-lz", omega_cm=W)
    mc = M.compute_mobility(LAM, paths, T)
    assert abs(lz["mobility_Marcus_cm2_Vs"] - mc["mobility_cm2_Vs"]) < 1e-9 * mc["mobility_cm2_Vs"]
    pc = lz["pathways"][2]
    assert abs(pc["k_over_Marcus"] - 1) < 0.05 and pc["kappa_el"] < 0.01 and not lz["barrierless_paths"]
    small = M.compute_mobility(LAM, [dict(p, J_meV=0.01) for p in paths], T, rate="marcus-lz", omega_cm=W)
    tiny = M.compute_mobility(LAM, [dict(p, J_meV=0.01) for p in paths], T)
    assert abs(small["mobility_cm2_Vs"] / tiny["mobility_cm2_Vs"] - 1) < 1e-3
    bl = M.compute_mobility(LAM, [dict(paths[0], J_meV=120)], T, rate="marcus-lz", omega_cm=W)
    assert bl["barrierless_paths"] == ["a"]
    m3 = M.mobility_3d(LAM, [dict(p, V_eV=p["J_meV"] / 1000) for p in paths], T, rate="marcus-lz", omega_cm=W)
    assert abs(m3["mu_avg"] - lz["mobility_tensor_average_cm2_Vs"]) < 1e-9 * m3["mu_avg"]
    # 7 crystal-graph KMC with the same rate = analytic tensor
    g = graph_from_paths([dict(p, V=p["J_meV"] / 1000) for p in paths], "V")
    r = run_kmc(g, LAM, T, method="marcus-lz", omega_cm=W, walkers=1500, steps=1500, seed=3)
    rel = abs(r["mu_avg"] - lz["mobility_tensor_average_cm2_Vs"]) / lz["mobility_tensor_average_cm2_Vs"]
    assert rel < 0.06, (r["mu_avg"], lz["mobility_tensor_average_cm2_Vs"])
    # 8 CLI
    env = dict(os.environ, PYTHONIOENCODING="utf-8", MOBILIS_LANG="en")
    cmd = [sys.executable, "-m", "mobility_tool", "mobility", "--lam", "0.2", "--path", "5,30,2", "--rate", "marcus-lz"]
    out = subprocess.run(cmd + ["--omega-eff", "1450"], cwd=ROOT, env=env, capture_output=True, text=True)
    assert out.returncode == 0 and "Landau–Zener" in out.stdout and "non-adiabatic Marcus" in out.stdout, out.stderr
    bad = subprocess.run(cmd, cwd=ROOT, env=env, capture_output=True, text=True)
    assert bad.returncode != 0 and "--omega-eff" in bad.stderr
    with tempfile.TemporaryDirectory() as td:
        f = os.path.join(td, "m.csv")
        with open(f, "w", encoding="utf-8") as fh:
            fh.write("freq_cm-1,S\n400,0.5\n1600,0.5\n")
        out = subprocess.run(cmd + ["--modes", f], cwd=ROOT, env=env, capture_output=True, text=True)
        assert out.returncode == 0 and f"{ref:.0f} cm" in out.stdout, out.stdout + out.stderr
    print("test_v98 ok")


if __name__ == "__main__":
    main()
