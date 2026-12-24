# -*- coding: utf-8 -*-
"""v2.5.0: solvent / host polarity (solvato) and fluorescence anisotropy (pl-aniso), photosolv.py.
(1) reaction field: Stokes shift linear in Δf with slope 2|Δμ|²/a³; a CT triplet keeps ΔE_ST, a locally excited
    triplet lowers it with polarity; partial relaxation (--relax) reduces the emission shift;
(2) a synthetic measured series made with a known Δμ is fitted back (Lippert–Mataga) and the constant offset found;
(3) dipoles and geometries read from Gaussian-style outputs; the excited-state dipole is rotated into the ground
    frame by superposing the heavy atoms;
(4) r₀ = (3cos²β − 1)/5 and its inverse, Perrin; β recovered from two TD outputs in different orientations;
(5) energy migration: P(self) → 1 at low density, depolarization at high density, depends on c·R₀³ only;
(6) both commands end to end (JSON, CSV, figures, fits)."""
import csv
import json
import math
import os
import subprocess
import sys
import tempfile

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
sys.path.insert(0, ROOT)


def rot(ax, ang):
    ax = np.asarray(ax, float) / np.linalg.norm(ax)
    a = math.radians(ang)
    K = np.array([[0, -ax[2], ax[1]], [ax[2], 0, -ax[0]], [-ax[1], ax[0], 0]])
    return np.eye(3) + math.sin(a) * K + (1 - math.cos(a)) * K @ K


SYM = ["C", "C", "N", "O", "H", "C"]
Z = {"C": 6, "N": 7, "O": 8, "H": 1}
X0 = np.array([[0, 0, 0], [1.4, 0, 0], [2.1, 1.2, 0], [0.7, 2.4, 0.3], [-1.0, 0.1, 0], [3.5, 1.3, -0.4]], float)


def write_log(path, X, dip=None, tdm=None, e_s1=None):
    L = [" Gaussian-style test output", "                         Standard orientation:",
         " ---------------------------------------------------------------------",
         " Center     Atomic      Atomic             Coordinates (Angstroms)",
         " Number     Number       Type             X           Y           Z",
         " ---------------------------------------------------------------------"]
    for i, (s, x) in enumerate(zip(SYM, X)):
        L.append(f" {i + 1:6d} {Z[s]:10d} {0:11d} {x[0]:12.6f}{x[1]:12.6f}{x[2]:12.6f}")
    L.append(" ---------------------------------------------------------------------")
    if e_s1 is not None:
        L.append(f" Excited State   1:      Singlet-A      {e_s1:.4f} eV  {1239.84 / e_s1:.2f} nm  f=0.2000  <S**2>=0.000")
        L.append(f" Excited State   2:      Singlet-A      {e_s1 + 0.5:.4f} eV  {1239.84 / (e_s1 + .5):.2f} nm  f=0.0500  <S**2>=0.000")
    if tdm is not None:
        L.append(" Ground to excited state transition electric dipole moments (Au):")
        L.append("       state          X           Y           Z        Dip. S.      Osc.")
        for k, v in enumerate(tdm):
            L.append(f"         {k + 1}  {v[0]:11.4f} {v[1]:11.4f} {v[2]:11.4f} {float(v @ v):11.4f} {0.2:10.4f}")
        L.append(" Ground to excited state transition velocity dipole moments (Au):")
    if dip is not None:
        L.append(" Dipole moment (field-independent basis, Debye):")
        L.append(f"    X= {dip[0]:12.4f}    Y= {dip[1]:12.4f}    Z= {dip[2]:12.4f}  Tot= {np.linalg.norm(dip):12.4f}")
    open(path, "w").write("\n".join(L) + "\n")


def main():
    from mobility_tool import photosolv as P
    tmp = tempfile.mkdtemp()
    # (1) reaction field
    media = [P.medium(s) for s in P.DEFAULT_SERIES] + [P.medium("pmma"), P.medium("x:5.0:1.45")]
    mu_g, mu_e, a = np.array([0, 0, 3.0]), np.array([0, 0, 12.0]), 5.0
    pr = P.solvato_predict(3.0, 2.6, mu_g, mu_e, a, media, mu_t=mu_e, e_t0=2.5)
    x = np.array([r["delta_f"] for r in pr["rows"]])
    y = np.array([r["stokes_cm"] for r in pr["rows"]])
    m, c, r2, _ = P.linfit(x, y)
    assert abs(m - 2 * P.EV_D2_A3 * P.CM_PER_EV * 81 / a ** 3) < 1e-6 * m and r2 > 0.999999, (m, r2)
    assert abs(pr["lm_slope_cm"] - m) < 1e-6 * m and abs(pr["dmu_D"] - 9.0) < 1e-12
    assert all(abs(r["dEST_meV"] - 100) < 1e-6 for r in pr["rows"])          # CT triplet follows S1
    pl = P.solvato_predict(3.0, 2.6, mu_g, mu_e, a, media, mu_t=mu_g, e_t0=2.5)
    d = sorted((r["eps"], r["dEST_meV"]) for r in pl["rows"])
    assert d[0][1] > 90 and d[-1][1] < 0 and pl["rows"][0]["shift_t1_meV"] == 0.0
    pp = P.solvato_predict(3.0, 2.6, mu_g, mu_e, a, media, relax=0.5)
    assert all(abs(q["shift_em_meV"]) < abs(r["shift_em_meV"]) + 1e-9 for q, r in zip(pp["rows"], pr["rows"]))
    pe = P.solvato_predict(3.0, 2.6, mu_g, mu_e, a, media, electronic=True)
    assert pe["rows"][0]["shift_abs_meV"] < pr["rows"][0]["shift_abs_meV"]
    assert P.medium("DCM")[0] == "dichloromethane" and P.medium("polystyrene")[0] == "ps"
    try:
        P.medium("unobtainium")
        raise AssertionError("unknown medium accepted")
    except ValueError:
        pass
    # (2) synthetic measured series (Δμ 9 D, a 5 Å) with a −80 meV offset and noise → fit back
    rng = np.random.default_rng(3)
    expf = os.path.join(tmp, "exp.csv")
    with open(expf, "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["solvent", "abs_nm", "pl_nm"])
        for r in pr["rows"][:8]:
            ea, ee = r["E_abs_eV"] - 0.08, r["E_em_eV"] - 0.08 + rng.normal(0, 0.003)
            w.writerow([r["medium"].upper() if r["medium"] == "thf" else r["medium"], f"{1239.841984 / ea:.2f}",
                        f"{1239.841984 / ee:.2f}"])
    ex = P.read_exp_series(expf)
    fit = P.fit_exp_series(ex, a)
    assert abs(fit["dmu_D"] - 9.0) < 0.3 and fit["stokes"]["r2"] > 0.99, fit
    cmp_ = P.compare_series(pr["rows"], ex)
    assert abs(cmp_["E_abs"]["offset_meV"] - 80) < 1 and cmp_["E_abs"]["rms_trend_meV"] < 1, cmp_
    # (3) outputs: dipoles + frame rotation
    R = rot([1, 2, 0.5], 70)
    s0, s1 = os.path.join(tmp, "s0.log"), os.path.join(tmp, "s1.log")
    mug, mue = np.array([1.0, 2.0, 0.5]), np.array([6.0, -1.0, 2.0])
    write_log(s0, X0, dip=mug, e_s1=3.1)
    write_log(s1, (X0 - X0.mean(0)) @ R.T + 4.0, dip=R @ mue, e_s1=2.7)
    v, geo, kind = P.read_dipole(s1)
    assert kind == "gaussian" and geo[0] == SYM and np.allclose(v, R @ mue, atol=1e-3)
    back, rmsd = P.to_frame(v, geo, P.read_dipole(s0)[1])
    assert rmsd < 1e-4 and np.allclose(back, mue, atol=2e-3), (back, rmsd)
    assert abs(P.read_s1_energy(s1)[0] - 2.7) < 1e-6
    assert P.onsager_radius(400.0) > 5.0 and abs(P.mol_mass(SYM) - (12 * 3 + 14.0031 + 15.9949 + 1.00783)) < 0.01
    # (4) anisotropy basics + β from two TD outputs
    assert abs(P.r0_from_beta(0) - 0.4) < 1e-12 and abs(P.r0_from_beta(90) + 0.2) < 1e-12
    assert abs(P.beta_from_r0(P.r0_from_beta(33.0)) - 33.0) < 1e-9 and P.beta_from_r0(0.5) is None
    th = P.rot_time_ns(1.0, 500.0)
    assert 0.1 < th < 0.15 and abs(P.perrin(0.4, th, th) - 0.2) < 1e-12
    ta, te = os.path.join(tmp, "td_abs.log"), os.path.join(tmp, "td_em.log")
    m_a = np.array([1.0, 0.0, 0.0])
    m_e = rot([0, 0, 1], 25.0) @ m_a
    write_log(ta, X0, tdm=[m_a, np.array([0.0, 1.0, 0.0])], e_s1=3.0)
    write_log(te, (X0 - X0.mean(0)) @ R.T, tdm=[R @ m_e], e_s1=2.6)
    # (5) energy migration
    p_lo, q_lo = P.migration_walk(1e-4, 2.0, n_walk=400)
    p_hi, q_hi = P.migration_walk(0.2, 2.0, n_walk=400)
    assert p_lo > 0.97 and q_lo > 0.97 and p_hi < 0.2 and abs(q_hi) < 0.1, (p_lo, q_lo, p_hi, q_hi)
    pa, _ = P.migration_walk(0.01, 2.0, n_walk=1500, seed=5)
    pb, _ = P.migration_walk(0.01 * 8, 1.0, n_walk=1500, seed=6)       # same c·R₀³
    assert abs(pa - pb) < 0.06, (pa, pb)
    pz, qz = P.migration_walk(0.2, 2.0, n_walk=400, theta_fr=1.0)     # in-plane dipoles keep some correlation
    assert qz > q_hi + 0.1, (qz, q_hi)
    # (6) end to end
    env = dict(os.environ, MPLBACKEND="Agg")
    out = os.path.join(tmp, "sv")
    r = subprocess.run([sys.executable, "-m", "mobility_tool", "solvato", "--s0", s0, "--s1", s1, "--td-s0", s0,
                        "--td-s1", s1, "--e-t1", "2.55", "--t1-mode", "le", "--radius", "5", "--host", "zeonex,pmma",
                        "--solvents", "toluene,acetonitrile", "--exp", expf, "--out", out], cwd=ROOT, env=env,
                       capture_output=True, text=True)
    assert r.returncode == 0, r.stderr
    j = json.load(open(out + ".json"))
    assert [q["medium"] for q in j["rows"]] == ["toluene", "acetonitrile", "zeonex", "pmma"]
    assert abs(j["dmu_D"] - np.linalg.norm(mue - mug)) < 0.01 and "fit" in j["exp"] and "dmu_ratio" in j["exp"]
    assert os.path.exists(out + ".csv") and os.path.exists(out + "_lippert.png")
    assert "ΔE_ST" in r.stdout
    out2 = os.path.join(tmp, "an")
    rfile = os.path.join(tmp, "r.csv")
    open(rfile, "w").write("sample,wt_percent,r\nrigid,0.1,0.33\nf5,5,0.12\nf20,20,0.03\n")
    r = subprocess.run([sys.executable, "-m", "mobility_tool", "pl-aniso", "--abs-log", ta, "--em-log", te,
                        "--tau", "4", "--solvents", "toluene,glycerol", "--mass", "450", "--wt", "1,10",
                        "--r0-homo", "2.0", "--walks", "400", "--exp-r", rfile, "--out", out2], cwd=ROOT, env=env,
                       capture_output=True, text=True)
    assert r.returncode == 0, r.stderr
    j = json.load(open(out2 + ".json"))
    assert abs(j["beta_deg"] - 25.0) < 0.05, j["beta_deg"]
    assert j["solution"][0]["r"] < 0.05 < j["solution"][1]["r"] and len(j["film"]) == 2
    assert j["film"][0]["r"] > j["film"][1]["r"] and 0.5 <= j["exp"]["r0_homo_fit_nm"] <= 8
    assert abs(j["exp"]["r0"] - 0.33) < 1e-9 and os.path.exists(out2 + "_film.png")
    r = subprocess.run([sys.executable, "-m", "mobility_tool", "pl-aniso", "--abs-log", ta, "--em-log", te,
                        "--abs-state", "2", "--out", out2 + "s2"], cwd=ROOT, env=env, capture_output=True, text=True)
    j = json.load(open(out2 + "s2.json"))
    assert r.returncode == 0 and j["r0"] < 0, (r.stderr, j["r0"])
    print("test_v165 ok")


if __name__ == "__main__":
    main()
