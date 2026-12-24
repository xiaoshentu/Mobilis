# -*- coding: utf-8 -*-
"""fet-check, mu-t and dp additions (Lang 2D formula, Hall factor, Seebeck, misuse checks) (v1.94).

fet-check: an ideal square-law transistor with V_th = 0 gives μ exactly and r = 1; with V_th ≠ 0 r < 1 as in
Choi et al. (2018); a contact kink gives the warning and μ_eff far below the peak; TLM recovers R_c W and μ.
mu-t: power law and Arrhenius series are classified and the exponent / activation energy recovered.
dp: Lang reduces to Bardeen–Shockley for isotropic input and differs for anisotropic input; Seebeck of a
parabolic band (τ ∝ ε^(−1/2), 3D) S = (k/e)(2 − η); Hall factor ≈ 3π/8."""
import json
import math
import os
import subprocess
import sys
import tempfile
from pathlib import Path

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
sys.path.insert(0, ROOT)
os.environ.setdefault("MPLBACKEND", "Agg")
TMP = Path(tempfile.mkdtemp())

from mobility_tool import dp  # noqa: E402
from mobility_tool import fetcheck as FC  # noqa: E402
from mobility_tool import mut as MT  # noqa: E402

W, L, Ci, mu = 1000.0, 50.0, 11.5, 2.0                               # μm, μm, nF/cm², cm²/Vs
VG = np.linspace(0, -60, 61)


def sat(vth, m=mu):
    return -(W * 1e-4) * Ci * 1e-9 * m / (2 * L * 1e-4) * np.clip(-(VG - vth), 0, None) ** 2 - 1e-12


r = FC.analyse(VG, sat(0.0), L, W, Ci)
assert abs(r["mu_claimed"] - mu) / mu < 0.01 and abs(r["r"] - 1) < 0.02, r["r"]
r = FC.analyse(VG, sat(-10.0), L, W, Ci)
assert abs(r["mu_claimed"] - mu) / mu < 0.01 and 0.6 < r["r"] < 0.75 and abs(r["Vth"] + 10) < 0.6, (r["r"], r["Vth"])
# kink: extra current at low gate voltage (contact effect), same high-V_G slope
sq = np.sqrt(-sat(-5.0))
sq = sq + 0.6 * np.max(sq) * (1 - np.exp(-np.abs(VG) / 6)) * (np.abs(VG) < 60)
kr = FC.analyse(VG, -(sq ** 2), L, W, Ci)
assert kr["warnings"] and kr["mu_eff"] < 0.6 * kr["mu_claimed"], kr
assert FC.capacitance(eps=3.9, thickness_nm=300) == FC.capacitance(eps=3.9, thickness_nm=300.0)
assert abs(FC.capacitance(eps=3.9, thickness_nm=300) - 11.51) < 0.02
tl = TMP / "tlm.csv"
RcW, VGt, Vth = 2.0e3, -40.0, -5.0                                   # Ω cm
with open(tl, "w") as fh:
    fh.write("L_um,R_ohm\n")
    for Lu in (20, 50, 100, 200):
        RW = RcW + (Lu * 1e-4) / (mu * Ci * 1e-9 * abs(VGt - Vth))
        fh.write(f"{Lu},{RW / (W * 1e-4)}\n")
t = FC.tlm(str(tl), W, Ci, VGt, Vth)
assert abs(t["Rc_W_ohm_cm"] - RcW) / RcW < 1e-6 and abs(t["mu_intrinsic"] - mu) / mu < 1e-6

# mu-t
T = np.array([150, 200, 250, 300, 350.0])
f = MT.fit(T, 5 * (T / 300) ** -1.7)
assert f["signature"] == "band-like" and abs(f["n"] - 1.7) < 1e-6
g = MT.fit(T, 0.1 * np.exp(-0.08 / (8.617333262e-5 * T)))
assert g["signature"] == "activated" and abs(g["Ea_eV"] - 0.08) < 1e-6
cp = MT.compare(f, g)
assert not cp["same_signature"]

# dp: Lang
mi = dp.lang_2d(10, 10, 2, 2, 1.5, 1.5)
bs = dp.bardeen_shockley(10, 2, 1.5, 300, 2, m_d=1.5)
assert abs(mi[0] - bs) / bs < 1e-12 and abs(mi[1] - bs) / bs < 1e-12
ma = dp.lang_2d(10, 40, 2, 1, 1.0, 3.0)
old = dp.bardeen_shockley(10, 2, 1.0, 300, 2, m_d=math.sqrt(3.0))
assert abs(ma[0] / old - 1) > 0.2
# dp: Seebeck and Hall on a parabolic 3D band (cubic grid, m* = 1)
n = 64
a = 10.0                                                              # Å: band reaches ≫ k_BT
k = (np.arange(n) - n // 2) / n * 2 * np.pi / a
kx, ky, kz = np.meshgrid(k, k, k, indexing="ij")
HB2 = 7.619964 / 2                                                    # ħ²/2m_e, eV Å²
E = (HB2 * (kx ** 2 + ky ** 2 + kz ** 2)).reshape(-1, 1)
V = (2 * HB2 * np.stack([kx, ky, kz], -1)).reshape(-1, 1, 3)
x = dp.boltzmann_extras(E, V, a ** 3, 10.0, 2.0, 300.0, (1, 0, 0), 3, 1e18, "hole", smear=0.1)
assert abs(x["eps_tr_kT"] - 2.0) < 0.05, x                           # ⟨τv²ε⟩/⟨τv²⟩ = 2 kT for τ ∝ ε^-1/2
assert abs(x["r_H"] - 3 * math.pi / 8) < 0.03, x
N0 = 2 * (2 * math.pi * 9.1093837e-31 * 1.380649e-23 * 300 / 6.62607015e-34 ** 2) ** 1.5 / 1e6
assert abs(x["N_eff_cm"] / N0 - 1) < 0.01, x
assert x["S_uV_K"] > 0 and dp.boltzmann_extras(E, V, a ** 3, 10.0, 2.0, 300.0, (1, 0, 0), 3, 1e18, "electron",
                                               smear=1.0)["S_uV_K"] < 0
w = dp.checks({"n_points": 3, "strain_max": 0.03, "E1": 15.0, "rms_edge_meV": 1})
assert len(w) == 3


# commands
def run(args, lang="en"):
    env = dict(os.environ, MOBILIS_LANG=lang, PYTHONIOENCODING="utf-8", OPENBLAS_NUM_THREADS="1")
    return subprocess.run([sys.executable, "-m", "mobility_tool"] + args, cwd=ROOT, capture_output=True, text=True,
                          encoding="utf-8", env=env, timeout=600)


cur = TMP / "transfer.csv"
cur.write_text("VG,ID\n" + "".join(f"{v},{i}\n" for v, i in zip(VG, -(sq ** 2))))
p = run(["fet-check", str(cur), "--length", "50", "--width", "1000", "--eps", "3.9", "--thickness", "300",
         "--tlm", str(tl), "--vg-tlm", "-40", "--vth", "-5", "--out", str(TMP / "f")])
assert p.returncode == 0 and "reliability factor" in p.stdout and "TLM" in p.stdout, p.stdout + p.stderr
assert json.loads((TMP / "f.json").read_text(encoding="utf-8"))["tlm"]["mu_intrinsic"] > 0
z = run(["fet-check", str(cur), "--length", "50", "--width", "1000", "--ci", "11.5", "--out", str(TMP / "fz")], "zh")
assert z.returncode == 0 and "可靠性因子" in z.stdout, z.stdout + z.stderr
(TMP / "c.csv").write_text("T,mu\n" + "".join(f"{t},{5 * (t / 300) ** -1.7}\n" for t in T))
(TMP / "e.csv").write_text("T,mu\n" + "".join(f"{t},{0.1 * math.exp(-0.08 / (8.617e-5 * t))}\n" for t in T))
q = run(["mu-t", "--calc", f"calc={TMP / 'c.csv'}", "--exp", f"exp={TMP / 'e.csv'}", "--out", str(TMP / "mt")])
assert q.returncode == 0 and "DIFFERENT signature" in q.stdout and (TMP / "mt.png").exists(), q.stdout + q.stderr
tab = os.path.join(ROOT, "examples", "dp_demo", "pentacene_strain_table.csv")
d = run(["dp", tab, "--cif", os.path.join(ROOT, "tests", "data", "pentacene_RT.cif"), "--kgrid", "16",
         "--out", str(TMP / "dp.csv")])
assert d.returncode == 0 and "Hall factor" in d.stdout and "S = +" in d.stdout, d.stdout + d.stderr
print("ok")
