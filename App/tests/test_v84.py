"""v1.50.0: film-lambda — internal λ per species from batch folders (four-point = harmonic for a harmonic model,
harmonic fallback without 08–11, MLJ split, gas-phase IP / EA), outer λ from gap fluctuations over frames,
site-disorder --geometry qm, film-kmc --lambda-json with per-species quantum / classical λ."""
import json
import os
import sys
import tempfile

import numpy as np

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, ROOT)
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from test_decomposition import EXAMPLE, model_hessian, write_freq_fchk  # noqa: E402
from test_v74 import cli, film, write_xyz  # noqa: E402

from mobility_tool import filmkmc as K  # noqa: E402
from mobility_tool import filmlambda as FL  # noqa: E402
from mobility_tool.bench import acene  # noqa: E402
from mobility_tool.gaussian_io import BOHR2ANG, read_xyz  # noqa: E402
from mobility_tool.mobility import KB_EV  # noqa: E402
from mobility_tool.morphology import read_gro, write_gro  # noqa: E402

HA = 27.211386245988


def write_log(path, energy):
    with open(path, "w") as fh:
        fh.write(f" SCF Done:  E(UB3LYP) =  {energy:.10f}     A.U. after   12 cycles\n"
                 " Normal termination of Gaussian 16 at Sat Nov 21 10:00:00 2026.\n")


def batch_folder(d, name, seed, e_ip=7.0, e_ea=1.0, scale=0.92):
    """Harmonic model molecule: neutral, cation and anion minima displaced along internal coordinates; the
    single points 08–11 from the same quadratic surfaces (so four-point = harmonic up to the rotation of Kabsch)."""
    atoms = read_xyz(EXAMPLE)
    sym = [a[0] for a in atoms]
    x0 = np.array([a[1:] for a in atoms])
    h0, b0 = model_hessian(sym, x0)
    rng = np.random.default_rng(seed)
    os.makedirs(os.path.join(d, name), exist_ok=True)
    p = lambda tag, ext: os.path.join(d, name, f"{name}_{tag}{ext}")  # noqa: E731
    E0 = -232.0
    write_freq_fchk(p("01_S0_optfreq", ".fchk"), sym, x0, h0, E0)
    lam = {}
    for ion, tag, sp_ion, sp_neu, de in (("cation", "04_cation_optfreq", "08_cation_at_S0", "10_S0_at_cation", e_ip),
                                         ("anion", "05_anion_optfreq", "09_anion_at_S0", "11_S0_at_anion", -e_ea)):
        dq = rng.normal(size=b0.shape[0]) * 0.006
        dq[-30:] *= 6                                   # larger torsional part: low-frequency (classical) share
        dx = b0.T @ np.linalg.pinv(b0 @ b0.T) @ dq      # bohr
        x = x0 + dx.reshape(-1, 3) * BOHR2ANG
        h, _ = model_hessian(sym, x)
        h = h * scale
        Ei = E0 + de / HA
        write_freq_fchk(p(tag, ".fchk"), sym, x, h, Ei)
        l1 = 0.5 * dx @ h0 @ dx                         # neutral surface at the ion geometry
        l2 = 0.5 * dx @ h @ dx                          # ion surface at the neutral geometry
        write_log(p(sp_ion, ".out"), Ei + l2)
        write_log(p(sp_neu, ".out"), E0 + l1)
        lam[ion] = (l1 + l2) * HA
    return os.path.join(d, name), lam


def main():
    with tempfile.TemporaryDirectory() as d:
        f, lam = batch_folder(d, "MOLA", 1)
        r = FL.species_lambda(f)
        for car, ion in (("hole", "cation"), ("electron", "anion")):
            x = r[car]
            assert x["method"] == "four-point"
            assert abs(x["lambda_eV"] - lam[ion]) < 1e-7                 # energies read back (10 decimals in the log)
            assert abs(x["lambda_harmonic_eV"] / x["lambda_eV"] - 1) < 0.02, x   # normal modes agree
            assert 0 < x["f_classical"] < 1 and 0.05 < x["hw_eV"] < 0.45
            assert abs(x["q_eV"] + x["cl_eV"] - x["lambda_eV"]) < 1e-12
        assert abs(r["hole"]["IP_a_eV"] - 7.0) < 1e-6 and abs(r["electron"]["EA_a_eV"] - 1.0) < 1e-6
        # without the single points: harmonic
        for t in ("08_cation_at_S0", "10_S0_at_cation"):
            os.remove(os.path.join(f, f"MOLA_{t}.out"))
        r2 = FL.species_lambda(f)
        assert r2["hole"]["method"] == "harmonic" and r2["electron"]["method"] == "four-point"
        assert abs(r2["hole"]["lambda_eV"] - r["hole"]["lambda_harmonic_eV"]) < 1e-12
        # an unfinished job is not used
        with open(os.path.join(f, "MOLA_09_anion_at_S0.out"), "a") as fh:
            fh.write(" Error termination via Lnk1e\n" + "x" * 3100)
        assert FL.final_energy(os.path.join(f, "MOLA_09_anion_at_S0.out")) is None
        assert FL.species_lambda(f)["electron"]["method"] == "harmonic"
        nf = FL.species_lambda(os.path.join(d, "MOLA"), "NONE")
        assert "lambda_eV" not in nf["hole"] and nf["hole"]["notes"]

        # ---- outer λ from gap fluctuations: E_i(t) = static + dynamic with σ_dyn; ΔE variance = 2σ² (1 − c)
        rng = np.random.default_rng(3)
        T = 300.0
        kt = KB_EV * T
        nmol, nf_ = 60, 400
        stat = rng.normal(0, 0.05, nmol)
        sig = 0.03
        sites, pairs = [], []
        for fr in range(nf_):
            common = rng.normal(0, sig * np.sqrt(0.5), nmol // 2)        # correlated part shared by pair (2k, 2k+1)
            for m in range(nmol):
                e = stat[m] + common[m // 2] + rng.normal(0, sig * np.sqrt(0.5))
                sites.append({"frame": fr, "res": "A", "mol": m, "pos": np.zeros(3), "cation": e})
            for k in range(nmol // 2):
                pairs.append({"frame": fr, "i": 2 * k, "j": 2 * k + 1, "key": (2 * k, 2 * k + 1, 0, 0)})
        o, v = FL.lambda_out_fluctuation(sites, pairs, "hole", T)
        # Var(ΔE) = 2 σ² (1 − c), c = 0.5 → σ²; λ_out = σ²/2kT
        assert o["n_pairs"] == 30 and abs(o["mean_eV"] / (sig ** 2 / (2 * kt)) - 1) < 0.08, o
        assert abs(o["sigma_dyn_eV"] / sig - 1) < 0.05
        assert o["uncorrelated_estimate_eV"] > 1.8 * o["mean_eV"]        # correlation halves the gap fluctuation
        kp = FL.kmc_parameters({"A": r}, {"hole": o}, "hole")
        assert kp["lam"]["A"]["q"] == r["hole"]["q_eV"] and kp["lam_out"] == o["median_eV"]
        assert kp["gas"]["A"]["IP"] == r["hole"]["IP_a_eV"]

        # ---- edge rates with per-species quantum / classical λ
        net = {"res": ["A", "B"], "eps": np.array([0.0, 0.1]), "pos": np.zeros((2, 3)), "i": np.array([0]),
               "j": np.array([1]), "r": np.array([[5.0, 0, 0]]), "J2": np.array([1e-4]), "carrier": "hole"}
        lamd = {"A": {"q": 0.10, "cl": 0.04, "hw": 0.18}, "B": {"q": 0.14, "cl": 0.02, "hw": 0.18}}
        i, j, rr, k = K.edge_rates(net, lamd, 0.05, T)
        ref = K.rate(1e-4, 0.1, 0.12, 0.05 + 0.03, T, "mlj", 0.18)
        assert abs(k[0] / ref - 1) < 1e-12
        i, j, rr, k = K.edge_rates(net, lamd, 0.05, T, "marcus")
        assert abs(k[0] / K.rate(1e-4, 0.1, 0.15, 0.05, T, "marcus") - 1) < 1e-12

        # ---- command line: film-lambda (internal + outer) → film-kmc --lambda-json
        hsym, hY = acene(2)
        hsym, hY = list(hsym), np.asarray(hY, float)
        write_xyz(os.path.join(d, "host.xyz"), hsym, hY)
        frs = []
        rng = np.random.default_rng(0)
        for s in range(6):
            film(os.path.join(d, f"f{s}.gro"), (hsym, hY), (hsym, hY), n=(4, 4, 3), a=7.0, seed=11, guests=())
            fr = read_gro(os.path.join(d, f"f{s}.gro"))[0]
            fr["X"] = fr["X"] + rng.normal(0, 0.05, fr["X"].shape)
            frs.append(fr)
        write_gro(os.path.join(d, "traj.gro"), frs)
        g = os.path.join(d, "traj.gro")
        sp = ["--species", f"HST={d}/host.xyz"]
        cli("site-disorder", "--gro", g, *sp, "--mode", "static", "--geometry", "qm", "--radius", "12", "--quiet",
            "--out", os.path.join(d, "sd"))
        cli("film-couplings", "--gro", g, *sp, "--quiet", "--out", os.path.join(d, "fc"))
        txt = cli("film-lambda", "--species", f"HST={f}", "--sites", os.path.join(d, "sd_sites.csv"), "--pairs",
                  os.path.join(d, "fc_pairs.csv"), "--out", os.path.join(d, "lam"))
        assert "λ_out" in txt, txt
        js = json.load(open(os.path.join(d, "lam.json"), encoding="utf-8"))
        assert js["kmc"]["hole"]["lam"]["HST"]["q"] > 0 and js["kmc"]["hole"]["lam_out"] is not None
        txt = cli("film-kmc", "--sites", os.path.join(d, "sd_sites.csv"), "--pairs", os.path.join(d, "fc_pairs.csv"),
                  "--lambda-json", os.path.join(d, "lam.json"), "--out", os.path.join(d, "km"))
        km = json.load(open(os.path.join(d, "km.json"), encoding="utf-8"))
        assert km["parameters"]["hole"]["lam_out"] == js["kmc"]["hole"]["lam_out"]
        assert km["carriers"]["hole"][0]["mu_inplane"] > 0
        # --lam-out on the command line wins
        cli("film-kmc", "--sites", os.path.join(d, "sd_sites.csv"), "--pairs", os.path.join(d, "fc_pairs.csv"),
            "--lambda-json", os.path.join(d, "lam.json"), "--lam-out", "0.2", "--carriers", "hole", "--out",
            os.path.join(d, "km2"))
        km2 = json.load(open(os.path.join(d, "km2.json"), encoding="utf-8"))
        assert km2["parameters"]["hole"]["lam_out"] == 0.2
        # λ_out changes the result (not monotonically: with a large σ a larger λ speeds up the uphill hops)
        assert abs(km2["carriers"]["hole"][0]["mu_inplane"] / km["carriers"]["hole"][0]["mu_inplane"] - 1) > 1e-3
    print("test_v84 ok")


if __name__ == "__main__":
    main()
