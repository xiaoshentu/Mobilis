"""Outcoupling, Θ and EQE (v1.36.0): dipole emission in a multilayer (bulk F = 1, flux conservation in a lossless
stack, quenching near a metal 2:1 vertical:horizontal, a bottom-emitting OLED η_out ≈ 20 % isotropic → ≈ 34 %
horizontal), TADF η_exc with the Purcell effect, Θ from a Gaussian TD log on a crystal facet and in a film, the
vapour-deposition driver (film-setup / film-run with a stand-in for gmx), CLI."""
import json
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
sys.path.insert(0, os.path.join(ROOT, "tests"))
from mobility_tool import film as FM, orientation as OR, outcoupling as OC  # noqa: E402
from mobility_tool.crystal import find_molecules, read_cif  # noqa: E402
from test_v65 import make_itp  # noqa: E402

CIF = os.path.join(ROOT, "tests", "data", "pentacene_RT.cif")
STACK = "glass / ITO 100 / HATCN 5 / NPB 30 / EBL 10 / EML 20 / HBL 10 / DPPyA 30 / LiF 0.5 / Al"


def write_log(path, sym, X, mu, f=0.4):
    Z = {"H": 1, "C": 6, "N": 7, "B": 5}
    L = [" Entering Gaussian System", "                         Standard orientation:",
         " " + "-" * 69, " Center     Atomic      Atomic             Coordinates (Angstroms)",
         " Number     Number       Type             X           Y           Z", " " + "-" * 69]
    L += [f" {k + 1:6d} {Z[s]:10d} {0:11d} {x:15.6f} {y:11.6f} {z:11.6f}" for k, (s, (x, y, z)) in enumerate(zip(sym, X))]
    L += [" " + "-" * 69, " Ground to excited state transition electric dipole moments (Au):",
          "       state          X           Y           Z        Dip. S.      Osc.",
          f"         1 {mu[0]:11.4f} {mu[1]:11.4f} {mu[2]:11.4f} {float(np.dot(mu, mu)):11.4f} {f:11.4f}",
          f"         2 {0.1:11.4f} {0.0:11.4f} {0.0:11.4f} {0.01:11.4f} {0.001:11.4f}", " Normal termination"]
    open(path, "w").write("\n".join(L) + "\n")


def main():
    d = tempfile.mkdtemp()
    # ---- optics
    st, e = OC.parse_stack("organic / EML 30 / organic")
    assert abs(OC.dipole_power(st, e, 500, 0.5, 2 / 3)["F"] - 1) < 1e-6
    files = {"hi": [(300, 2.2, 0), (900, 2.2, 0)], "mid": [(300, 1.6, 0), (900, 1.6, 0)]}
    st, e = OC.parse_stack("hi / mid 40 / EML 30 / mid 25 / hi")
    r = OC.dipole_power(st, e, 500, 0.3, 0.5, files, nu=1500)
    m = r["u"] < 1
    assert np.max(np.abs(r["K"][m] - r["P_sub"][m] - r["P_top"][m])) < 1e-9 * r["K"][m].max()
    st, e = OC.parse_stack("organic / EML 2 / Ag")
    Fh, Fv = OC.dipole_power(st, e, 500, 0.5, 1.0)["F"], OC.dipole_power(st, e, 500, 0.5, 0.0)["F"]
    assert Fh > 50 and 1.8 < Fv / Fh < 2.2, (Fh, Fv)
    iso = OC.device(STACK, lam_nm=465, theta=2 / 3, z_fracs=(0.25, 0.5, 0.75))
    hor = OC.device(STACK, lam_nm=465, theta=1.0, z_fracs=(0.25, 0.5, 0.75))
    tot = sum(iso[k] for k in ("air", "substrate", "waveguide_absorption", "evanescent_spp"))
    assert abs(tot - 1) < 1e-9 and 0.17 < iso["eta_out"] < 0.24 and 0.30 < hor["eta_out"] < 0.38, (iso, hor)
    assert hor["evanescent_spp"] < 0.3 * iso["evanescent_spp"]
    lam = np.linspace(430, 520, 200)
    spec = OC.device(STACK, (lam, np.exp(-0.5 * ((lam - 465) / 8) ** 2)), theta=0.92)
    assert abs(spec["eta_out"] - OC.device(STACK, lam_nm=465, theta=0.92)["eta_out"]) < 0.03
    # ---- EQE: TADF kinetics
    rates = {"k_r": 1e8, "k_nrS": 1e6, "k_isc": 1e7, "k_risc": 1e5, "k_nrT": 1e3}
    ex, pc, p0 = OC.eta_exc(**{"k_r": 1e8, "k_nrS": 1e6, "k_isc": 1e7, "k_risc": 1e5, "k_nrT": 1e3})
    assert 0.95 < p0 < 1 and ex > 0.95 * p0
    ex0, _, _ = OC.eta_exc(1e8, 1e6, 1e7, 0.0, 1e3)                       # no RISC: only singlets, no delayed
    assert abs(ex0 - 0.25 * 1e8 / (1e8 + 1e6 + 1e7)) < 1e-12
    E = OC.eqe(hor, rates)
    assert abs(E["EQE"] - E["eta_exc"] * hor["eta_out"]) < 1e-12
    Eq = OC.eqe(hor, plqy=1.0)
    assert abs(Eq["EQE"] - hor["eta_out"]) < 1e-12
    # ---- Θ: crystal facets and a film
    crys = read_cif(CIF)
    mols = find_molecules(crys)
    m0 = mols[0]
    X = np.asarray(m0["cart"]) - np.mean(m0["cart"], 0)
    _, v = np.linalg.eigh(X.T @ X)
    long_axis = v[:, -1]
    logp = os.path.join(d, "s1.log")
    write_log(logp, m0["symbols"], X, 2.0 * long_axis)
    sym, Xr, mu, f = OR.read_tdm_log(logp)
    assert len(sym) == 36 and abs(f - 0.4) < 1e-9 and np.allclose(mu, 2.0 * long_axis, atol=1e-4)
    t001 = OR.crystal_theta(CIF, sym, Xr, mu, (0, 0, 1))
    assert t001["theta"] < 0.25 and t001["n_molecules"] == 2, t001                # standing-up pentacene on (001)
    rows = OR.scan_facets(CIF, sym, Xr, mu)
    assert rows[0][1] > 0.8 and len(rows) == 13
    assert abs(OR.theta_from_S(-0.5) - 1) < 1e-12 and abs(OR.theta_from_S(0) - 2 / 3) < 1e-12
    # ---- deposition driver with a stand-in for gmx
    itp_g = os.path.join(d, "PEN.itp")
    make_itp(itp_g, m0["symbols"], m0["cart"], np.arange(36), name="PEN")
    itp_h = os.path.join(d, "HOST.itp")
    make_itp(itp_h, m0["symbols"], m0["cart"], np.arange(36), name="HOST")
    xyz = os.path.join(d, "pen.xyz")
    open(xyz, "w").write(f"36\npentacene\n" + "".join(f"{s} {x:.6f} {y:.6f} {z:.6f}\n" for s, (x, y, z) in
                                                     zip(m0["symbols"], m0["cart"])))
    fd = os.path.join(d, "film")
    rec = FM.setup(fd, (itp_g, xyz), [(itp_h, xyz)], wt=0.10, n_total=24, box_xy=(4.0, 4.0), per_cycle=4,
                   cycle_ps=20)
    assert rec["sequence"].count(0) == round(24 * 0.10) or abs(rec["sequence"].count(0) - 2.4) < 1
    top = open(os.path.join(fd, "topol.top")).read()
    assert top.count("[ atomtypes ]") == 1 and "SBC" in top and top.index("[ atomtypes ]") < top.index("#include")
    assert "[ atomtypes ]" not in open(os.path.join(fd, "PEN.itp")).read()
    mdp = open(os.path.join(fd, "deposit.mdp")).read()
    assert "freezegrps = SUB" in mdp and "ewald-geometry = 3dc" in mdp and "comm-mode = None" in mdp
    shim = [sys.executable, os.path.join(ROOT, "tests", "fake_gmx.py")]          # works on Windows and Linux
    FM.run(fd, shim, 1, max_cycles=2, echo=lambda s: None)
    r1 = json.load(open(os.path.join(fd, "film.json")))
    assert r1["cycle"] == 2 and r1["done"] == 8 and r1["status"] == "depositing"
    FM.run(fd, shim, 1, echo=lambda s: None)                                   # resume to the end
    r2 = json.load(open(os.path.join(fd, "film.json")))
    assert r2["status"] == "finished" and r2["done"] == 24
    st = FM.read_state(os.path.join(fd, "final_frames.gro"))
    kinds = [rn for rn, _ in FM.molecules_of(st)]
    assert kinds.count("PEN") + kinds.count("HOST") == 24 - r2.get("removed", 0)
    tf = OR.film_theta(os.path.join(fd, "final_frames.gro"), sym, Xr, mu, "HOST")
    assert 0.2 < tf["theta"] < 0.95 and tf["n_molecules"] == kinds.count("HOST")
    # ---- CLI
    env = dict(os.environ, MOBILIS_LANG="zh")
    out = os.path.join(d, "oc.json")
    r = subprocess.run([sys.executable, "-m", "mobility_tool", "outcouple", "--stack", STACK, "--lam", "465", "--theta",
                        "0.92", "--plqy", "0.96", "--exp-eqe", "37.9", "--scan-theta", "--out", out, "--plot",
                        os.path.join(d, "oc.png")], cwd=ROOT, capture_output=True, text=True, encoding="utf-8", errors="replace", timeout=300, env=env)
    print(r.stdout[-1500:])
    assert r.returncode == 0, r.stderr[-2000:]
    js = json.load(open(out))
    assert 0.26 < js["eqe"]["EQE"] < 0.36 and len(js["scan"]) == 9 and os.path.getsize(os.path.join(d, "oc.png")) > 5000
    r = subprocess.run([sys.executable, "-m", "mobility_tool", "theta", "--log", logp, "--cif", CIF, "--hkl", "001",
                        "--out", os.path.join(d, "th.json")], cwd=ROOT, capture_output=True, text=True, encoding="utf-8", errors="replace", timeout=300,
                       env=env)
    assert r.returncode == 0 and "Θ" in r.stdout, r.stderr[-1500:]
    r = subprocess.run([sys.executable, "-m", "mobility_tool", "outcouple", "--stack", STACK, "--lam", "465",
                        "--theta-json", os.path.join(d, "th.json")], cwd=ROOT, capture_output=True, text=True, encoding="utf-8", errors="replace",
                       timeout=300, env=env)
    assert r.returncode == 0, r.stderr[-1500:]
    print("[通过] 出光模型 (体相 F = 1、无损能流守恒、金属猝灭 2:1、OLED η_out 随 Θ)、TADF η_激子、晶面与薄膜 Θ、"
          "蒸镀 MD 驱动 (可续算)、命令行")


if __name__ == "__main__":
    main()
