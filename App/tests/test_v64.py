"""Hopping mobility with dynamic coupling disorder (v1.35.0): ⟨V²⟩ = ⟨V⟩² + σ² on the pentacene crystal graph,
static limit = kmc.analytic_equivalent_sites, symmetric-zero couplings that hop only through σ, MLJ / Marcus, KMC
check, ceds result csv reader, CLI."""
import csv
import os
import subprocess
import sys
import tempfile

import numpy as np

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, ROOT)

# child processes: UTF-8 output and English messages unless a test asks for Chinese (Windows, GUI language)
os.environ["PYTHONIOENCODING"] = "utf-8"  # _WINENV
os.environ.setdefault("MOBILIS_LANG", "en")
from mobility_tool import hopping as HP  # noqa: E402
from mobility_tool import kmc  # noqa: E402

CIF = os.path.join(ROOT, "tests", "data", "pentacene_RT.cif")


def main():
    d = tempfile.mkdtemp()
    ce, edges = HP.crystal_edges(CIF)
    gids = sorted({int(e[4]) for e in edges})
    assert len(gids) >= 3, gids
    rng = np.random.default_rng(4)
    stats = {g: {"hole": (float(rng.uniform(-60, 60)), float(rng.uniform(5, 30))),
                 "electron": (float(rng.uniform(-60, 60)), 0.0)} for g in gids}
    lam, T = 0.095, 300.0
    rate = HP.RateModel("marcus", lam, T)
    n = len(ce.mols)
    # static limit = existing exact homogenized tensor
    for car in ("hole", "electron"):
        mu_s, miss = HP.mobility(n, edges, stats, rate, car, dynamic=False)
        g = {"n_sites": n, "edges": [(i, j, v, abs(stats[int(gid)][car][0]) / 1000, 1.0, t)
                                     for (i, j, v, t, gid) in edges]}
        ref = kmc.analytic_equivalent_sites(g, lam, T)
        assert not miss and np.allclose(mu_s, ref, rtol=1e-10, atol=1e-14), (mu_s, ref)
    # dynamic: same as static with J = sqrt(<V>² + σ²); electrons (σ = 0) unchanged
    mu_d, _ = HP.mobility(n, edges, stats, rate, "hole", dynamic=True)
    g2 = {"n_sites": n, "edges": [(i, j, v, np.hypot(*stats[int(gid)]["hole"]) / 1000, 1.0, t)
                                  for (i, j, v, t, gid) in edges]}
    assert np.allclose(mu_d, kmc.analytic_equivalent_sites(g2, lam, T), rtol=1e-10)
    mu_e_d, _ = HP.mobility(n, edges, stats, rate, "electron", dynamic=True)
    mu_e_s, _ = HP.mobility(n, edges, stats, rate, "electron", dynamic=False)
    assert np.allclose(mu_e_d, mu_e_s)
    assert np.linalg.eigvalsh(mu_d)[-1] > np.linalg.eigvalsh(HP.mobility(n, edges, stats, rate, "hole", False)[0])[-1]
    # couplings zero by symmetry: no static transport, finite dynamic transport ∝ σ²
    z = {g: {"hole": (0.0, 10.0)} for g in gids}
    m0 = np.linalg.eigvalsh(HP.mobility(n, edges, z, rate, "hole", False)[0])[-1]
    m1 = np.linalg.eigvalsh(HP.mobility(n, edges, z, rate, "hole", True)[0])[-1]
    z2 = {g: {"hole": (0.0, 20.0)} for g in gids}
    m2 = np.linalg.eigvalsh(HP.mobility(n, edges, z2, rate, "hole", True)[0])[-1]
    assert m0 < 1e-12 and m1 > 0 and abs(m2 / m1 - 4) < 1e-9
    # MLJ with a tiny quantum part → Marcus; with ħω = 0.17 eV and λ_q dominant → slower at 300 K (tunnelling to n>0)
    r_m = HP.RateModel("marcus", lam, T).c0
    r_j = HP.RateModel("mlj", lam, T, hw=0.17, f_classical=0.999).c0
    assert abs(r_j / r_m - 1) < 0.02, r_j / r_m
    r_q = HP.RateModel("mlj", lam, T, hw=0.17).c0
    assert 0.3 < r_q / r_m < 30, r_q / r_m
    # csv in the ceds format (first section) → read_stats
    path = os.path.join(d, "ceds.csv")
    with open(path, "w", newline="", encoding="utf-8-sig") as fh:
        w = csv.writer(fh)
        w.writerow(["T_K", "group", "r_centroid_A", "g", "source", "carrier", "V0_meV", "V_mean_meV", "sigma_meV"])
        for TT in (200.0, 300.0):
            for gg in gids:
                for c in ("hole", "electron"):
                    m, s = stats[gg][c]
                    w.writerow([TT, gg, 5.0, "E", "eht", c, m, m, s * TT / 300])
        w.writerow([])
        w.writerow(["T_K", "mu_hole"])
        w.writerow([300, 1.0])
    st = HP.read_stats(path)
    assert sorted(st) == [200.0, 300.0] and st[300.0][gids[0]]["hole"] == stats[gids[0]]["hole"]
    rows = HP.analyze(CIF, st, lam, "marcus", ce_edges=(ce, edges), kmc=True)
    r300 = next(r for r in rows if r["T"] == 300 and r["carrier"] == "hole")
    assert abs(r300["mu_dyn"] / np.linalg.eigvalsh(mu_d)[-1] - 1) < 1e-9
    assert abs(r300["mu_kmc"] / r300["mu_dyn"] - 1) < 0.2, (r300["mu_kmc"], r300["mu_dyn"])
    # plain table
    tab = os.path.join(d, "tab.csv")
    with open(tab, "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["group", "hole", "electron", "sigma_hole", "sigma_electron"])
        for gg in gids:
            w.writerow([gg, stats[gg]["hole"][0], stats[gg]["electron"][0], stats[gg]["hole"][1], 0])
    assert HP.read_stats(tab)[None][gids[0]]["hole"] == stats[gids[0]]["hole"]
    out = os.path.join(d, "hop.csv")
    r = subprocess.run([sys.executable, "-m", "mobility_tool", "hopping", "--cif", CIF, "--stats", path,
                        "--lam-h", "0.095", "--lam-e", "0.13", "--model", "mlj", "--out", out], cwd=ROOT,
                       capture_output=True, text=True, encoding="utf-8", errors="replace", timeout=600, env=dict(os.environ, MOBILIS_LANG="zh"))
    print(r.stdout[-1500:])
    assert r.returncode == 0, r.stderr[-2000:]
    assert "μ_dynamic" in r.stdout and len(list(csv.reader(open(out, encoding="utf-8-sig")))) == 5
    print("[通过] 动态无序跳跃迁移率：<V²> 速率、静态极限、σ 主导的对称零耦合、MLJ、KMC 检验、读表与命令行")


if __name__ == "__main__":
    main()
