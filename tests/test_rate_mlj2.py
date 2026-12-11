# -*- coding: utf-8 -*-
"""--rate mlj2: hopping between molecules with separate neutral / charged vibrational frequencies (ratemlj2.py, v1.77).

Checks: Franck–Condon factors of the displaced oscillator are Poisson for equal frequencies and complete (Σ_n = 1) for
distorted ones; with λ1 = λ2 the rate equals the finite-temperature MLJ rate of film-kmc; for unlike molecules the
raw Franck–Condon rates satisfy k_ij/k_ji = e^(−ΔG/kT)·R with R independent of ΔG (the vibrational partition-function
ratio), and the final rates obey detailed balance exactly; a stiffer ion (larger λ2 of the acceptor) slows the hop;
the network mobility of a two-species film works with mlj2 and equals mlj when all λ1 = λ2; film-kmc and
film-network run with --rate mlj2 --lam-split."""
import csv
import json
import os
import subprocess
import sys
import tempfile
from math import factorial
from pathlib import Path

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
sys.path.insert(0, ROOT)
os.environ.setdefault("MPLBACKEND", "Agg")
TMP = Path(tempfile.mkdtemp())

from mobility_tool import filmcoupling as FC  # noqa: E402
from mobility_tool import filmkmc as K  # noqa: E402
from mobility_tool import ratemlj2 as M2  # noqa: E402

T, kt = 300.0, K.KB_EV * 300.0
# Franck–Condon factors
S = 1.3
F = M2.fc_matrix(1.0, np.sqrt(2 * S), 0, 25, "C")
pois = np.array([np.exp(-S) * S ** n / factorial(n) for n in range(26)])
assert np.allclose(F[0], pois, atol=1e-8)
Fd = M2.fc_matrix(1.4, 1.5, 4, 60, "C")
assert np.allclose(Fd.sum(1), 1.0, atol=1e-6)
Fd2 = M2.fc_matrix(1.4, 1.5, 4, 60, "N")
assert np.allclose(Fd2.sum(1), 1.0, atol=1e-6)

# λ1 = λ2: same as MLJ at finite temperature
dG = np.linspace(-0.3, 0.3, 13)
J2 = np.full(len(dG), 1e-4)
lam, lo, hw = 0.24, 0.1, 0.18
k_mlj = K.rate(J2, dG, lam, lo, T, "mlj", hw)
sp = M2.pair_spectrum(M2.stick_spectrum(lam / 2, lam / 2, hw, T, "discharge"),
                      M2.stick_spectrum(lam / 2, lam / 2, hw, T, "charge"))
k2 = 2 * np.pi / K.HBAR_EVS * J2 * M2.lineshape(dG, sp, lo, T)
assert np.allclose(k2, k_mlj, rtol=2e-3), np.max(np.abs(k2 / k_mlj - 1))

# unlike molecules: raw rates obey detailed balance up to a constant factor R
A = (0.06, 0.09)       # λ1, λ2 of the donor species
B = (0.12, 0.08)
fwd = M2.pair_spectrum(M2.stick_spectrum(*A, hw, T, "discharge"), M2.stick_spectrum(*B, hw, T, "charge"))
bwd = M2.pair_spectrum(M2.stick_spectrum(*B, hw, T, "discharge"), M2.stick_spectrum(*A, hw, T, "charge"))
kf = M2.lineshape(dG, fwd, lo, T)
kb = M2.lineshape(-dG, bwd, lo, T)
R = kf / kb * np.exp(dG / kt)
assert np.ptp(R) / R.mean() < 2e-3, R


def freqs(l1, l2):
    return hw * (l1 / l2) ** 0.25, hw * (l2 / l1) ** 0.25          # ħω_N, ħω_C


# R = e^(−ΔZPE/kT) for modes well above kT: zero-point energy change of the discharge of A and the charge of B
(nA, cA), (nB, cB) = freqs(*A), freqs(*B)
dzpe = 0.5 * (nA - cA) + 0.5 * (cB - nB)
assert abs(R.mean() / np.exp(-dzpe / kt) - 1) < 0.02, (R.mean(), np.exp(-dzpe / kt))
# a stiffer acceptor ion (larger λ2 of B) slows the hop at ΔG = 0
stiff = M2.pair_spectrum(M2.stick_spectrum(*A, hw, T, "discharge"), M2.stick_spectrum(0.12, 0.16, hw, T, "charge"))
assert M2.lineshape([0.0], stiff, lo, T)[0] < M2.lineshape([0.0], fwd, lo, T)[0]


# two-species film network
def write_film(prefix, seed=3):
    rng = np.random.default_rng(seed)
    n, a = 5, 10.0
    idx = {}
    with open(f"{prefix}_sites.csv", "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["frame", "res", "mol", "x_A", "y_A", "z_A", "E_cation_eV"])
        m = 0
        for x in range(n):
            for y in range(n):
                for z in range(3):
                    m += 1
                    idx[(x, y, z)] = m
                    res = "GST" if (x + y + z) % 4 == 0 else "HST"
                    e = (-0.15 if res == "GST" else 0.0) + 0.05 * rng.standard_normal()
                    w.writerow([0, res, m, x * a, y * a, z * a, f"{e:.5f}"])
    res_of = {}
    with open(f"{prefix}_sites.csv") as fh:
        for r in csv.DictReader(fh):
            res_of[int(r["mol"])] = r["res"]
    with open(f"{prefix}_pairs.csv", "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["frame", "i", "j", "res_i", "res_j", "na", "nb", "nc", "dx_A", "dy_A", "dz_A", "r_A", "dmin_A",
                    "J_hole_meV", "J_electron_meV"])
        for (x, y, z), i in idx.items():
            for d in ((1, 0, 0), (0, 1, 0), (0, 0, 1)):
                X, Y, Z = x + d[0], y + d[1], z + d[2]
                if Z >= 3:
                    continue
                j = idx[(X % n, Y % n, Z)]
                J = 6.0 * (1 + 0.3 * rng.standard_normal())
                w.writerow([0, i, j, res_of[i], res_of[j], X // n, Y // n, 0, d[0] * a, d[1] * a, d[2] * a, a, 3.5,
                            f"{J:.3f}", f"{J:.3f}"])
    return f"{prefix}_sites.csv", f"{prefix}_pairs.csv"


s_csv, p_csv = write_film(str(TMP / "mix"))
net = K.build_network(K.read_sites(s_csv), FC.read_pairs_csv(p_csv), "hole",
                      gas={"HST": {"IP": 5.5}, "GST": {"IP": 5.5}})
lam_sym = {"HST": {"q": 0.2, "cl": 0.0, "hw": hw}, "GST": {"q": 0.3, "cl": 0.0, "hw": hw}}
i, j, r, k = M2.edge_rates(net, lam_sym, lo, T, hw)
assert K.detailed_balance_error(net, i, j, k, T) < 1e-9
mu_sym2 = K.zero_field_mobility(net, lam_sym, lo, T, "mlj2", hw)["mu_inplane"]
# with λ1 = λ2 mlj2 differs from mlj only through the pair λ (λ1_i + λ2_j instead of the mean)
lam_same = {"HST": 0.2, "GST": 0.2}
m_a = K.zero_field_mobility(net, lam_same, lo, T, "mlj", hw)["mu_inplane"]
m_b = K.zero_field_mobility(net, lam_same, lo, T, "mlj2", hw)["mu_inplane"]
assert abs(m_b / m_a - 1) < 5e-3, (m_a, m_b)
split = M2.merge_split(lam_sym, M2.parse_split(["HST=0.08,0.12", "GST=0.18,0.12"]), ["GST", "HST"], hw)
assert abs(split["HST"]["ratio"] - 1.5) < 1e-12 and split["GST"]["q"] == 0.3
i2, j2, r2, k2_ = M2.edge_rates(net, split, lo, T, hw)
assert K.detailed_balance_error(net, i2, j2, k2_, T) < 1e-9
mu_split = K.zero_field_mobility(net, split, lo, T, "mlj2", hw)["mu_inplane"]
assert mu_split > 0 and abs(mu_split / mu_sym2 - 1) > 1e-3
for bad in (["HST=0.1"], ["HST=0.1,-0.2"], ["=0.1,0.2"]):
    try:
        M2.parse_split(bad)
    except ValueError:
        pass
    else:
        raise AssertionError(bad)


def run(args, lang="en"):
    env = dict(os.environ, MOBILIS_LANG=lang, PYTHONIOENCODING="utf-8", MPLBACKEND="Agg")
    return subprocess.run([sys.executable, "-m", "mobility_tool"] + args, cwd=ROOT, capture_output=True, text=True,
                          encoding="utf-8", env=env, timeout=600)


p = run(["film-kmc", "--sites", s_csv, "--pairs", p_csv, "--lam", "HST=0.2", "GST=0.3", "--lam-out", "0.1", "--rate",
         "mlj2", "--lam-split", "HST=0.08,0.12", "GST=0.18,0.12", "--carriers", "hole", "--gas", "HST:IP=5.5",
         "GST:IP=5.5", "--out", str(TMP / "k")])
assert p.returncode == 0, p.stdout + p.stderr
p = run(["film-network", "--sites", s_csv, "--pairs", p_csv, "--lam", "HST=0.2", "GST=0.3", "--rate", "mlj2",
         "--lam-split", "HST=0.08,0.12", "--gas", "HST:IP=5.5", "GST:IP=5.5", "--sizes", "1,2", "--seeds", "1",
         "--no-ablation", "--out", str(TMP / "n")])
assert p.returncode == 0, p.stdout + p.stderr
assert json.loads((TMP / "n.json").read_text(encoding="utf-8"))["carriers"]["hole"]["model"] == "mlj2"
print("ok")
