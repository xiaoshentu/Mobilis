"""v1.49.0: film-kmc — finite-temperature MLJ rates (detailed balance), exact zero-field mobility of a periodic
network (homogenization) checked against Derrida's 1D ring and the stationary master equation, KMC, network from the
site / pair CSVs (frame averaging of ⟨J²⟩, host–guest offsets), command line chain site-disorder → film-couplings →
film-kmc."""
import json
import os
import sys
import tempfile

import numpy as np

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, ROOT)
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from test_v74 import cli, film, write_xyz  # noqa: E402

from mobility_tool import filmkmc as K  # noqa: E402
from mobility_tool.bench import acene  # noqa: E402
from mobility_tool.kmc import exact_1d_ring_disorder, rate_jortner, rate_marcus  # noqa: E402
from mobility_tool.mobility import KB_EV  # noqa: E402
from mobility_tool.morphology import read_gro, write_gro  # noqa: E402

T = 300.0
KT = KB_EV * T


def net_from(eps, i, j, r, J=0.01, carrier="hole", res=None):
    return {"res": res or ["A"] * len(eps), "eps": np.asarray(eps, float), "pos": np.zeros((len(eps), 3)),
            "i": np.asarray(i), "j": np.asarray(j), "r": np.asarray(r, float), "J2": np.full(len(i), J ** 2),
            "carrier": carrier}


def square(n, a, sig, seed):
    rng = np.random.default_rng(seed)
    idx = lambda x, y: (x % n) * n + (y % n)  # noqa: E731
    I, J, R = [], [], []
    for x in range(n):
        for y in range(n):
            for dx, dy in ((1, 0), (0, 1)):
                I.append(idx(x, y))
                J.append(idx(x + dx, y + dy))
                R.append([dx * a, dy * a, 0])
    return net_from(rng.normal(0, sig, n * n), I, J, R)


def main():
    # ---- rates
    for dG in (-0.3, 0.0, 0.15, 0.5):
        up, dn = K.rate(1e-4, dG, 0.18, 0.05, T), K.rate(1e-4, -dG, 0.18, 0.05, T)
        assert abs(up / dn / np.exp(-dG / KT) - 1) < 1e-9          # detailed balance (finite-T MLJ)
    assert abs(K.rate(1e-4, 0.1, 1e-9, 0.2, T) / K.rate(1e-4, 0.1, 0, 0.2, T, "marcus") - 1) < 1e-6
    # low T: the classical T = 0 Poisson form downhill
    from math import factorial
    S, kt = 0.18 / 0.2, KB_EV * 50
    p0 = sum(np.exp(-S) * S ** n / factorial(n) * np.exp(-(-0.3 + n * 0.2 + 0.05) ** 2 / (4 * 0.05 * kt))
             for n in range(30))
    ref = 2 * np.pi / K.HBAR_EVS * 1e-4 / np.sqrt(4 * np.pi * 0.05 * kt) * p0
    assert abs(K.rate(1e-4, -0.3, 0.18, 0.05, 50) / ref - 1) < 1e-9
    # the crystal KMC uses the same finite-T rate now
    assert abs(rate_jortner(0.01, 0.18, 0.05, 0.4, T) / K.rate(1e-4, 0.4, 0.18, 0.05, T) - 1) < 1e-12
    mill = K.rate(1e-4, np.array([-0.1, 0.1]), 0.1, 0.1, T, "miller")
    assert abs(mill[0] / mill[1] - np.exp(0.1 / KT)) < 1e-6 * mill[0] / mill[1]

    # ---- exact zero-field solution
    # ordered square lattice: μ = k a²/kT
    net = square(8, 8.0, 0.0, 0)
    e = K.edge_rates(net, 0.2, 0.0, T, "marcus")
    ex = K.exact_mobility(net, *e, T)
    mu0 = rate_marcus(0.01, 0.2, 0.0, T) * (8e-8) ** 2 / KT
    assert abs(ex["mu_inplane"] / mu0 - 1) < 1e-10 and abs(ex["mu_tensor_cm2_Vs"][2][2]) < 1e-20
    # disordered 1D ring: Derrida 1983
    N = 40
    eps = np.random.default_rng(4).normal(0, 0.07, N)
    ring = net_from(eps, np.arange(N), (np.arange(N) + 1) % N, [[6.0, 0, 0]] * N)
    e = K.edge_rates(ring, 0.2, 0.0, T, "marcus")
    D_ex = K.exact_mobility(ring, *e, T)["D_tensor_cm2_s"][0][0]
    D_der = exact_1d_ring_disorder(eps, 6e-8, 0.01, 0.2, T, N)[0][0]
    assert abs(D_ex / D_der - 1) < 1e-8, (D_ex, D_der)
    # disordered square lattice, MLJ: weak-field stationary master equation = homogenization; KMC within errors
    net = square(16, 8.0, 0.06, 2)
    e = K.edge_rates(net, 0.18, 0.05, T)
    ex = K.exact_mobility(net, *e, T)
    for ax in (0, 1):
        F = np.zeros(3)
        F[ax] = 10.0
        ss = K.steady_state_mobility(net, *K.edge_rates(net, 0.18, 0.05, T, field=F), F)
        assert abs(ss["mu_field"] / ex["mu_tensor_cm2_Vs"][ax][ax] - 1) < 1e-3, (ss, ex["mu_tensor_cm2_Vs"])
    assert ex["n_eff_sites"] > 20
    km = K.kmc(net, *e, T, walkers=2000, hops=4000, seed=3)
    assert abs(km["mu_inplane"] - ex["mu_inplane"]) < 4 * km["mu_err"] + 0.05 * ex["mu_inplane"], (km, ex)
    # rates out of detailed balance would break the Boltzmann occupation: check the exact equilibrium energy
    w = np.exp(-(net["eps"] - net["eps"].min()) / KT)
    assert abs(ex["eps_eq_eV"] - (w / w.sum()) @ (net["eps"] - net["eps"].mean())) < 1e-12
    # ablations: ordering of the energies matters, the σ is the same
    out, _ = K.solve(net, 0.18, 0.05, T)
    assert out["mu_no_energy_disorder"] > out["mu_inplane"] and out["mu_shuffled"] > 0

    # ---- network from CSV records: frame averaging of J², gas offsets for mixed species, trimming
    sites = [{"frame": f, "res": r_, "mol": m, "pos": np.array([0.0, 0.0, z]), "cation": c}
             for f in (0, 1) for m, (r_, z, c) in enumerate([("H", 10.0, 0.1), ("H", 14.0, -0.1), ("G", 18.0, 0.0)])]
    pairs = [{"frame": 0, "i": 0, "j": 1, "key": (0, 1, 0, 0), "dx": 4.0, "dy": 0.0, "dz": 0.0, "J_hole": 0.02,
              "J_electron": 0.0},
             {"frame": 1, "i": 0, "j": 1, "key": (0, 1, 0, 0), "dx": 4.0, "dy": 0.0, "dz": 0.0, "J_hole": 0.01,
              "J_electron": 0.0},
             {"frame": 1, "i": 1, "j": 2, "key": (1, 2, 0, 0), "dx": 4.0, "dy": 0.0, "dz": 0.0, "J_hole": 0.03,
              "J_electron": 0.0}]
    try:
        K.build_network(sites, pairs, "hole")
        raise AssertionError("mixed species without gas-phase IP accepted")
    except ValueError:
        pass
    nw = K.build_network(sites, pairs, "hole", {"H": {"IP": 6.0}, "G": {"IP": 5.5}})
    assert abs(nw["J2"][0] - (0.02 ** 2 + 0.01 ** 2) / 2) < 1e-15        # ⟨J²⟩ over both frames
    assert abs(nw["J2"][1] - 0.03 ** 2 / 2) < 1e-15                      # absent in frame 0 → 0 there
    assert abs(nw["eps"][2] - nw["eps"][0] - (5.5 - 6.1)) < 1e-12          # IP offset + ΔE
    one = K.build_network(sites, pairs, "hole", {"H": {"IP": 6.0}, "G": {"IP": 5.5}}, "single", 0)
    assert len(one["J2"]) == 1 and abs(one["J2"][0] - 4e-4) < 1e-15
    tr = K.build_network(sites, pairs, "hole", {"H": {"IP": 6.0}, "G": {"IP": 5.5}}, trim=1.0)
    assert tr["trimmed"] == 2 and len(tr["J2"]) == 0

    # ---- command line chain on a small doped film (3 frames)
    hsym, hY = acene(2)
    gsym, gY = acene(3)
    hsym, hY, gsym, gY = list(hsym), np.asarray(hY, float), list(gsym), np.asarray(gY, float)
    with tempfile.TemporaryDirectory() as d:
        write_xyz(os.path.join(d, "host.xyz"), hsym, hY)
        write_xyz(os.path.join(d, "guest.xyz"), gsym, gY)
        frs = []
        rng = np.random.default_rng(0)
        for s in range(3):
            film(os.path.join(d, f"f{s}.gro"), (hsym, hY), (gsym, gY), n=(4, 4, 3), a=7.0, seed=11,
                 guests=((1, 1, 1),))
            fr = read_gro(os.path.join(d, f"f{s}.gro"))[0]
            fr["X"] = fr["X"] + rng.normal(0, 0.03, fr["X"].shape)
            frs.append(fr)
        write_gro(os.path.join(d, "traj.gro"), frs)
        sp = ["--species", f"HST={d}/host.xyz", f"GST={d}/guest.xyz"]
        g = os.path.join(d, "traj.gro")
        cli("site-disorder", "--gro", g, *sp, "--mode", "static", "--radius", "12", "--quiet", "--out",
            os.path.join(d, "sd"))
        cli("film-couplings", "--gro", g, *sp, "--quiet", "--out", os.path.join(d, "fc"))
        txt = cli("film-kmc", "--sites", os.path.join(d, "sd_sites.csv"), "--pairs", os.path.join(d, "fc_pairs.csv"),
                  "--lam", "HST=0.18", "GST=0.14", "--lam-out", "0.05", "--gas", "HST:IP=8.1,EA=0.2",
                  "GST:IP=7.9,EA=0.3", "--fields", "1e5", "--out", os.path.join(d, "km"))
        assert "cm²/Vs" in txt, txt
        js = json.load(open(os.path.join(d, "km.json"), encoding="utf-8"))
        h = js["carriers"]["hole"][0]
        assert h["sites"] == 48 and h["mu_inplane"] > 0 and h["field"][0]["mu"] > 0
        assert set(h["occupation_by_res"]) == {"HST", "GST"}
        txt = cli("film-kmc", "--sites", os.path.join(d, "sd_sites.csv"), "--pairs", os.path.join(d, "fc_pairs.csv"),
                  "--lam", "0.18", "--gas", "HST:IP=8.1,EA=0.2", "GST:IP=7.9,EA=0.3", "--carriers", "electron",
                  "--frame-mode", "each", "--rate", "marcus", "--out", os.path.join(d, "km2"))
        js = json.load(open(os.path.join(d, "km2.json"), encoding="utf-8"))
        assert len(js["carriers"]["electron"]) == 3 and "electron_geomean" in js["carriers"]
    print("test_v83 ok")


if __name__ == "__main__":
    main()
