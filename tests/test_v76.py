"""v1.42.0: static disorder of the levels in a film → ensemble transient analysed as in experiments (tadf --disorder,
emitter-report --disorder); sources sigma:, film-sites JSON, tables."""
import json
import os
import shutil
import subprocess
import sys
import tempfile

import numpy as np

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, ROOT)

# child processes: UTF-8 output and English messages unless a test asks for Chinese (Windows, GUI language)
os.environ["PYTHONIOENCODING"] = "utf-8"  # _WINENV
os.environ.setdefault("MOBILIS_LANG", "en")
from mobility_tool import disorder as DS  # noqa: E402
from mobility_tool import tvcf as TV  # noqa: E402

DEMO = os.path.join(ROOT, "examples", "tvcf_demo")
F = [os.path.join(DEMO, f"{s}.fchk") for s in ("s0", "s1", "t1")]


def cli(*args):
    r = subprocess.run([sys.executable, "-m", "mobility_tool", *args], cwd=ROOT, capture_output=True, text=True,
                       encoding="utf-8", errors="replace")
    assert r.returncode == 0, r.stdout + r.stderr
    return r.stdout


def main():
    # ---- transient analysis of one two-state emitter: exact biexponential
    kr, kisc, krisc = 5e7, 2e7, 1e4
    ms = TV.multistate_kinetics(["S1", "T1"], {("S1", "S0"): kr, ("S1", "T1"): kisc, ("T1", "S1"): krisc}, kr)
    comps = [[(r, kr * a) for r, a in ms["S1_components"]]]
    fit = TV.fit_transient(comps)
    assert abs(fit["tau_p_s"] / ms["tau_prompt_s"] - 1) < 1e-2 and abs(fit["tau_d_s"] / ms["tau_delayed_s"] - 1) < 1e-3
    assert abs(fit["Phi_p"] + fit["Phi_d"] - ms["PLQY_total"]) < 1e-9 and fit["rms_log_delayed"] < 1e-3
    assert abs(fit["tau_d_amp_s"] / fit["tau_d_s"] - 1) < 2e-2 and abs(fit["tau_d_int_s"] / fit["tau_d_s"] - 1) < 2e-2
    ap = TV.apparent_rates(fit["tau_p_s"], fit["tau_d_s"], fit["Phi_p"], fit["Phi_d"])
    assert abs(ap["k_RISC_app"] / krisc - 1) < 0.02 and abs(ap["k_ISC_app"] / kisc - 1) < 0.02
    # two populations with different RISC: the delayed decay is not single-exponential
    ms2 = TV.multistate_kinetics(["S1", "T1"], {("S1", "S0"): kr, ("S1", "T1"): kisc, ("T1", "S1"): 1e5}, kr)
    fit2 = TV.fit_transient(comps + [[(r, kr * a) for r, a in ms2["S1_components"]]])
    assert fit2["tau_d_amp_s"] < fit2["tau_d_int_s"] and fit2["rms_log_delayed"] > 0.05

    # ---- sources of the shifts
    sh = DS.from_sigma("S1=0.05,T1=0.05,T2=0.03,rho=0.9", 20000)
    assert abs(sh[:, 0].std() - 0.05) < 2e-3 and abs(np.corrcoef(sh[:, 0], sh[:, 1])[0, 1] - 0.9) < 0.02
    assert abs((sh[:, 0] - sh[:, 1]).std() - 0.05 * np.sqrt(2 * 0.1)) < 2e-3          # σ of ΔE_ST
    with tempfile.TemporaryDirectory() as d:
        js = os.path.join(d, "fs.json")
        recs = [{"res": "GST", "S1": 0.1 + 0.01 * i, "T1": 0.08 + 0.01 * i} for i in range(5)] + \
               [{"res": "HST", "cation": -0.5}]
        json.dump({"records": recs}, open(js, "w"))
        s = DS.from_film_sites(js)
        assert s.shape == (5, 3) and np.allclose(s[:, 2], 0) and abs(s[0, 0] - 0.1) < 1e-12
        assert np.allclose(DS.from_film_sites(js, t2="t1")[:, 2], s[:, 1])
        assert abs(DS.load(js, center=True)[:, 0].mean()) < 1e-12
        tab = os.path.join(d, "md.csv")
        open(tab, "w").write("frame,S1,T1,T2\n1,2.70,2.55,2.80\n2,2.66,2.53,2.82\n3,2.68,2.51,2.78\n")
        t = DS.from_table(tab)
        assert np.allclose(t.mean(0), 0) and abs(t[0, 0] - 0.02) < 1e-12

        # ---- tadf --disorder: no spread → the single molecule; spread → faster average RISC
        base = ["tadf", "--s0", F[0], "--s1", F[1], "--t1", F[2], "--soc", "0.5", "--fosc", "0.3", "--e-t2", "3.05",
                "--soc-t2", "1.5", "--temps", "300"]
        cli(*base, "--disorder", "sigma:S1=0.00001,T1=0.00001", "--disorder-samples", "50",
            "--out", os.path.join(d, "t0.json"))
        r0 = json.load(open(os.path.join(d, "t0.json")))["results"][0]
        dz0, m0 = r0["disorder"], r0["multistate"]
        assert abs(dz0["k_RISC_app"] / m0["k_RISC_app"] - 1) < 0.03, (dz0["k_RISC_app"], m0["k_RISC_app"])
        assert abs(dz0["tau_prompt_s"] / m0["tau_prompt_s"] - 1) < 0.03
        o = cli(*base, "--disorder", "sigma:S1=0.06,T1=0.06,T2=0.04,rho=0.5", "--disorder-samples", "400",
                "--out", os.path.join(d, "t1.json"))
        dz = json.load(open(os.path.join(d, "t1.json")))["results"][0]["disorder"]
        assert dz["mean_of_site_k_RISC"] > dz0["mean_of_site_k_RISC"] and dz["gap_sigma_eV"] > 0.05
        lo, hi = dz["k_RISC_app_range"]
        assert lo > 0 and hi > 0 and dz["n_sites"] == 400
        # film-sites JSON, with the mean shift removed
        cli(*base, "--disorder", js, "--disorder-center", "--out", os.path.join(d, "t2.json"))
        dz2 = json.load(open(os.path.join(d, "t2.json")))["results"][0]["disorder"]
        assert dz2["n_sites"] == 5 and abs(dz2["sigma_S1_eV"] - np.std([0.1 + 0.01 * i for i in range(5)])) < 1e-9

        # ---- emitter-report --disorder: ensemble values and inhomogeneous broadening of the spectrum
        em = os.path.join(d, "EM")
        os.makedirs(em)
        for s_, tag, src in (("01", "S0", "s0"), ("02", "S1", "s1"), ("03", "T1", "t1")):
            shutil.copy(os.path.join(DEMO, f"{src}.fchk"), os.path.join(em, f"EM_{s_}_{tag}_optfreq.fchk"))
        common = [em, "--levels", "S1=2.60,T1=2.45", "--t2-gap", "0.05", "--soc", "S1T1=0.3,S1T2=1.5", "--fosc", "0.2",
                  "--e-vert", "2.8", "--unc-samples", "10", "--exp", "k_RISC=1e5,fwhm_nm=30"]
        cli("emitter-report", *common, "--out", os.path.join(d, "r0"))
        cli("emitter-report", *common, "--disorder", "sigma:S1=0.05,T1=0.05,T2=0.03,rho=0.9",
            "--out", os.path.join(d, "r1"))
        r0, r1 = (json.load(open(os.path.join(d, f"{p}.json"), encoding="utf-8")) for p in ("r0", "r1"))
        assert "disorder" in r1["sources"] and r1["calc"]["fwhm_meV"] > r0["calc"]["fwhm_meV"] + 10
        row = {r["key"]: r for r in r1["comparison"]}["k_RISC"]
        assert row["interval"][0] <= row["calc"] <= row["interval"][1]
    print("test_v76 ok")


if __name__ == "__main__":
    main()
