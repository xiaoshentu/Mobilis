# -*- coding: utf-8 -*-
"""v1.68.0: colorimetry and angular colour shift, bond dissociation energies, film refractive indices, evaporation,
device energy-level diagram, phosphorescence sublevels.

Independent checks: CIE identities (equal-energy white, 683 lm/W at 555 nm, purity 1 of a line), the Jacobian
between energy, wavelength, photon and power spectra, energy conservation of the angular emission (∫I dΩ = η_air F),
BDE bookkeeping with known energies, Lorentz–Lorenz / Vuks identities and the exact tensor average of an MD film,
the Clausius–Clapeyron reference point, the two radiative-rate formulas (f and μ) and recovery of ZFS and sublevel
rates from synthetic τ(T); the command line in both languages."""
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
sys.path.insert(0, HERE)
os.environ["PYTHONIOENCODING"] = "utf-8"  # _WINENV
os.environ.setdefault("MOBILIS_LANG", "en")

from mobility_tool import bde as B  # noqa: E402
from mobility_tool import colorimetry as C  # noqa: E402
from mobility_tool import devicestack as DS  # noqa: E402
from mobility_tool import evaporation as EV  # noqa: E402
from mobility_tool import phosphor as PH  # noqa: E402
from mobility_tool import refractive as RF  # noqa: E402

HC = 1239.841984
STACK = "glass / ITO 70 / HATCN 10 / NPB 40 / EML 20 / TPBi 40 / LiF 1 / Al 100"


def check_color():
    wl = np.arange(380, 781, 0.5)
    m = C.metrics(wl, np.exp(-0.5 * ((wl - 555) / 0.4) ** 2))
    assert abs(m["LER_lm_W"] - 683) < 1.5 and abs(m["dominant_nm"] - 555) < 0.2 and abs(m["purity"] - 1) < 2e-3
    e = C.metrics(wl, np.ones_like(wl))
    assert abs(e["x"] - 1 / 3) < 1e-3 and abs(e["y"] - 1 / 3) < 1e-3
    mp = C.metrics(wl, np.exp(-0.5 * ((wl - 420) / 15) ** 2) + np.exp(-0.5 * ((wl - 650) / 15) ** 2))
    assert mp["dominant_nm"] < 0                            # purple: complementary wavelength
    # the same band as power per nm, photons per nm, power per eV, photons per eV
    P = np.exp(-0.5 * ((wl - 465) / 12) ** 2)
    ref = C.metrics(wl, P)
    E = HC / wl
    variants = {"power/nm": (wl, P, "power"), "photon/nm": (wl, P * wl / HC, "photon"),
                "power/eV": (E, P * wl ** 2 / HC, "power"), "photon/eV": (E, P * wl ** 2 / HC * wl / HC, "photon")}
    for k, (x, y, q) in variants.items():
        lam, pw, _, _ = C.to_power_nm(x, y, "auto", q)
        mm = C.metrics(lam, pw)
        assert abs(mm["x"] - ref["x"]) < 2e-4 and abs(mm["y"] - ref["y"]) < 2e-4, k
    print(f"  CIE: 555 nm {m['LER_lm_W']:.1f} lm/W, E ({e['x']:.4f}, {e['y']:.4f}), blue band ({ref['x']:.4f}, "
          f"{ref['y']:.4f}) identical in 4 unit conventions")


def check_angular():
    """∫ I(θ) 2π sin θ dθ = 2π η_air F of the same stack (one wavelength) and Δu'v' = 0 for a single line."""
    from mobility_tool import outcoupling as OC
    lam = np.linspace(510, 530, 401)
    P = np.exp(-0.5 * ((lam - 520) / 0.2) ** 2)
    ang = np.linspace(0, 89.5, 600)
    a, I = C.angular_spectra(STACK, lam, P, 0.75, (0.5,), None, ang, n_lam=1)
    Ith = np.array([np.trapezoid(I[i], lam) for i in range(len(ang))])
    tot = np.trapezoid(Ith * 2 * np.pi * np.sin(np.radians(ang)), np.radians(ang))
    stack, eml = OC.parse_stack(STACK)
    r = OC.dipole_power(stack, eml, float(lam[(P >= 0.01).argmax()]), 0.5, 0.75, None, 3000)
    ref = 2 * np.pi * r["air"] * r["F"] * np.trapezoid(P, lam)
    print(f"  angular emission: ∫I dΩ / (2π η_air F) = {tot / ref:.4f} (η_air {r['air']:.3f}, F {r['F']:.3f})")
    assert abs(tot / ref - 1) < 0.01
    ac = C.angular_color(a[::40], lam, I[::40])
    assert ac["max_delta_uv_0_60"] < 1e-3


def _chain(d):
    with open(f"{d}/c4.xyz", "w") as fh:
        fh.write("4\nC4 chain\n" + "".join(f"C {1.54 * i:.3f} 0 0\n" for i in range(4)))


def _gauss_log(path, e, h=None):
    t = f" SCF Done:  E(UB3LYP) =  {e:.8f}     A.U. after   12 cycles\n"
    if h is not None:
        t += f" Sum of electronic and thermal Enthalpies=           {h:.6f}\n"
    t += " Normal termination of Gaussian 16\n"
    open(path, "w").write(t)


def check_bde():
    with tempfile.TemporaryDirectory() as d:
        _chain(d)
        from mobility_tool.bench import molecule_from_file
        sym, X = molecule_from_file(f"{d}/c4.xyz")
        man = B.generate(list(sym), X, f"{d}/b", "c4")
        mult = sorted(b["multiplicity"] for b in man["bonds"])
        assert len(man["bonds"]) == 2 and mult == [1, 2] and len(man["fragments"]) == 3, man["bonds"]
        g = open(f"{d}/b/c4_F02_rad.gjf", newline="").read()
        assert "\r\n" in g and "ub3lyp" in g.lower() and "\r\n0 2\r\n" in g
        bat = open(f"{d}/b/run_bde.bat", "rb").read()
        assert b"\r\n" in bat and not os.path.exists(f"{d}/b/run_bde.sh")
        # energies: E(frag) = −25 n + 0.06 (radical), +0.20 (cation), −0.03 (anion); parent S0 −100, M+ −99.75
        for f in man["fragments"]:
            n = len(f["atoms"])
            for tag, de in (("rad", 0.06), ("cat", 0.26), ("ani", 0.03)):
                if f["mult"].get(tag):
                    _gauss_log(f"{d}/b/c4_{f['id']}_{tag}.out", -25 * n + de)
        _gauss_log(f"{d}/s0.log", -100.0)
        _gauss_log(f"{d}/cat.log", -99.75)
        _gauss_log(f"{d}/ani.log", -100.05)
        rows, info = B.analyze(f"{d}/b", f"{d}/s0.log", f"{d}/cat.log", f"{d}/ani.log", e_s1=2.8, e_t1=2.5)
        assert info["energy"] == "electronic" and len(rows) == 2
        r = rows[0]
        assert abs(r["BDE_S0_eV"] - 0.12 * B.EH_EV) < 1e-6
        assert abs(r["BDE_T1_eV"] - (0.12 * B.EH_EV - 2.5)) < 1e-6 and abs(r["margin_TTA_eV"] - (0.12 * B.EH_EV - 5)) < 1e-6
        assert abs(r["BDE_cation_eV"] - (0.06 + 0.26 - 0.25) * B.EH_EV) < 1e-6
        assert abs(r["BDE_anion_eV"] - (0.06 + 0.03 + 0.05) * B.EH_EV) < 1e-6
        print(f"  BDE chain: S0 {r['BDE_S0_eV']:.3f}, M+ {r['BDE_cation_eV']:.3f}, M- {r['BDE_anion_eV']:.3f} eV "
              f"(bookkeeping exact); 2 bonds, multiplicities {mult}")
        # with hydrogens: toluene-like CH3–C6H5 has one acyclic heavy-atom bond
        tol = [("C", 0, 1.40, 0), ("C", 1.212, 0.70, 0), ("C", 1.212, -0.70, 0), ("C", 0, -1.40, 0),
               ("C", -1.212, -0.70, 0), ("C", -1.212, 0.70, 0), ("C", 0, 2.91, 0), ("H", 2.15, 1.24, 0),
               ("H", 2.15, -1.24, 0), ("H", 0, -2.48, 0), ("H", -2.15, -1.24, 0), ("H", -2.15, 1.24, 0),
               ("H", 1.03, 3.27, 0), ("H", -0.51, 3.27, 0.89), ("H", -0.51, 3.27, -0.89)]
        man = B.generate([t[0] for t in tol], np.array([t[1:] for t in tol]), f"{d}/t", "tol", ("cation",))
        assert len(man["bonds"]) == 1 and man["bonds"][0]["label"] == "C1-C7"
        manh = B.generate([t[0] for t in tol], np.array([t[1:] for t in tol]), f"{d}/th", "tol", (), with_h=True)
        hfr = [f for f in manh["fragments"] if f["formula"] == "H"]
        assert hfr and hfr[0]["mult"]["rad"] == 2
        assert sorted(b["multiplicity"] for b in manh["bonds"]) == [1, 1, 2, 2, 3]   # C–C, CH3–H ×3, o ×2, m ×2, p
        print(f"  toluene: heavy-atom bonds {len(man['bonds'])}; with H {len(manh['bonds'])} distinct "
              f"(multiplicities {[b['multiplicity'] for b in manh['bonds']]})")
        # enthalpy mode: every multi-atom output with a frequency calculation
        for f in man["fragments"]:
            for tag in ("rad", "cat"):
                n = len(f["atoms"])
                _gauss_log(f"{d}/t/tol_{f['id']}_{tag}.out", -30 * n, -30 * n + 0.05 + (0.2 if tag == "cat" else 0))
        _gauss_log(f"{d}/ts0.log", -450.0, -449.84)
        _gauss_log(f"{d}/tcat.log", -449.7, -449.55)
        rows, info = B.analyze(f"{d}/t", f"{d}/ts0.log", f"{d}/tcat.log")
        assert info["energy"] == "enthalpy" and abs(rows[0]["BDE_S0_eV"] - (-449.9 + 449.84) * B.EH_EV) < 1e-6
    try:
        B.generate(["C", "H", "H", "H"], np.array([[0, 0, 0], [1.09, 0, 0], [-0.5, 0.9, 0], [-0.5, -0.9, 0]]), "x")
    except ValueError:
        pass
    else:
        raise AssertionError("odd-electron parent accepted")


def _archive_log(path, sym, X, alpha6):
    geo = "\\".join(f"{s},{x:.6f},{y:.6f},{z:.6f}" for s, (x, y, z) in zip(sym, X))
    pol = ",".join(f"{v:.6f}" for v in alpha6)
    arch = (f"1\\1\\GINC-X\\SP\\RB3LYP\\6-31G(d)\\C6H6\\U\\01-Jan-2026\\0\\\\#p polar b3lyp\\\\t\\\\0,1\\{geo}"
            f"\\\\Version=ES64L-G16RevC.01\\HF=-232.\\Polar={pol}\\\\@")
    lines = [" " + arch[i:i + 70] for i in range(0, len(arch), 70)]
    open(path, "w").write(" Exact polarizability: " + " ".join(f"{v:.3f}" for v in alpha6) + "\n" + "\n".join(lines)
                          + "\n Normal termination of Gaussian 16\n")


def check_refractive():
    from mobility_tool.morphology import write_gro
    from scipy.spatial.transform import Rotation
    # isotropic: n_o = n_e = Lorentz–Lorenz; benzene-like α 67 bohr³, ρ 0.876, M 78.11 → n ≈ 1.47
    r = RF.indices(np.eye(3) * 67.0, 0.876, 78.11)
    assert abs(r["n_o"] - r["n_e"]) < 1e-12 and abs(r["n_iso"] - r["n_o"]) < 1e-12 and 1.45 < r["n_iso"] < 1.50
    a = np.diag([40.0, 90.0, 160.0])
    for S in (-0.5, 0.0, 0.4, 1.0):
        rr = RF.indices(RF.uniaxial_tensor(a, S), 1.1, 500.0)
        assert abs((2 * rr["n_o"] ** 2 + rr["n_e"] ** 2) / 3 - rr["n_iso"] ** 2) < 1e-12      # Vuks average
    print(f"  Lorentz–Lorenz n {r['n_iso']:.4f} (benzene-like); Vuks average identity holds")
    with tempfile.TemporaryDirectory() as d:
        sym = ["C", "C", "C", "C", "H", "H"]
        X = np.array([[0, 0, -2.0], [0, 0, -0.7], [0, 0, 0.7], [0, 0, 2.0], [0, 0.9, 2.6], [0, -0.9, -2.6]])
        alpha = np.diag([50.0, 60.0, 150.0])                # long axis along z of the reference
        _archive_log(f"{d}/polar.log", sym, X, [50, 0, 60, 0, 0, 150])
        al, s2, X2 = RF.read_polar(f"{d}/polar.log")
        assert np.allclose(al, alpha) and s2 == sym and np.allclose(X2, X)
        rng = np.random.default_rng(3)
        for case, rots in (("vertical", [np.eye(3)] * 60),
                           ("random", Rotation.random(400, random_state=4).as_matrix())):
            frames = []
            Xall, names, resid, resn = [], [], [], []
            for k, R in enumerate(rots):
                c = rng.uniform(5, 45, 3)
                Xall.append(X @ R.T + c)
                names += [f"{s}{i}" for i, s in enumerate(sym)]
                resid += [k + 1] * len(sym)
                resn += ["MOL"] * len(sym)
            frames.append({"names": names, "resid": np.array(resid), "resname": resn, "X": np.vstack(Xall),
                           "box": np.diag([50.0, 50.0, 50.0]), "title": "t"})
            write_gro(f"{d}/{case}.gro", frames)
            T, S, rmax, nres = RF.film_tensor(f"{d}/{case}.gro", sym, X, alpha)
            if case == "vertical":
                assert abs(S - 1) < 1e-6 and np.allclose(T, alpha, atol=1e-3)
                ru = RF.indices(RF.uniaxial_tensor(alpha, 1.0), 1.1, 60.0)
                rf = RF.indices(T, 1.1, 60.0)
                assert abs(ru["n_e"] - rf["n_e"]) < 1e-4
            else:
                assert abs(S) < 0.08 and abs(T[0, 0] - T[2, 2]) < 0.08 * np.trace(T) / 3
            print(f"  film {case}: S = {S:.3f}, ⟨α⟩ diag {np.round(np.diag(T), 1)}, {nres} molecules, RMSD {rmax:.1e} Å")


def check_evap():
    c = EV.cohesive(-30000.0, 100, -100.0, 600.0, 1.1, 300.0)
    assert abs(c["E_coh_kJ_mol"] - 200) < 1e-9 and abs(c["dH_sub_kJ_mol"] - (200 + 8.314462618 * 0.3)) < 1e-9
    assert abs(c["CED_MPa"] - 200000 / (600 / 1.1)) < 1e-9
    dS = EV.dS_from_reference(c["dH_sub_kJ_mol"], 550.0, 1.0)
    assert abs(EV.T_sub(c["dH_sub_kJ_mol"], dS, 1.0) - 550) < 1e-9
    assert EV.T_sub(c["dH_sub_kJ_mol"], dS, 0.01) < 550
    Td = EV.T_decomp(3.0, 1e15, 1e-5)
    assert abs(Td - 3 * 96.48533212e3 / (8.314462618 * math.log(1e20))) < 1e-9
    print(f"  evaporation: ΔH_sub {c['dH_sub_kJ_mol']:.1f} kJ/mol, ΔS_sub {dS:.0f} J/mol/K from 550 K at 1 Pa; "
          f"T_homolysis(3 eV) {Td - 273.15:.0f} °C")


def check_device():
    em = {"MR": {"homo": 5.65, "lumo": 2.95, "t1": 2.45, "s1": 2.6}}
    L = DS.parse_stack("ITO | HAT-CN | TAPC | mCP | EML(mCBP:MR) | TPBi | LiF/Al", DS.TYPICAL, em)
    res = DS.analyze(L)
    h = {(s["from"], s["to"]): s for s in res["holes"]}
    assert h[("ITO", "HAT-CN")]["electrode"] and h[("HAT-CN", "TAPC")]["charge_generation"]
    assert abs(h[("TAPC", "mCP")]["step_eV"] - 0.4) < 1e-9
    assert not any("HAT-CN" in n for n in res["notes"])
    assert abs(res["hole_trap_eV"] - 0.35) < 1e-9 and abs(res["electron_trap_eV"] - 0.55) < 1e-9
    conf = {c["layer"]: c["dT1_eV"] for c in res["triplet_confinement"]}
    assert abs(conf["mCBP (host)"] - 0.39) < 1e-9 and abs(conf["TPBi"] - 0.29) < 1e-9
    print(f"  device: hole steps {[round(s['step_eV'], 2) for s in res['holes']]}, notes {len(res['notes'])}")


def check_phosphor():
    k = (1 / 116e-6, 1 / 6.4e-6, 1 / 0.2e-6)
    d = (19.0, 170.0)
    T = np.array([1.5, 2, 3, 5, 8, 12, 20, 30, 50, 77, 120, 200, 300])
    f = PH.fit_tau(T, 1e6 / PH.model_k(T, *k, *d))
    assert abs(f["ZFS_12_cm"] / 19 - 1) < 1e-4 and abs(f["ZFS_13_cm"] / 170 - 1) < 1e-4
    assert all(abs(f[f"k{i + 1}_s"] / k[i] - 1) < 1e-4 for i in range(3))
    # the two radiative-rate formulas agree (f = 2/3 ΔE μ² in atomic units)
    e = np.array([20000.0, 20019.0, 20170.0])
    mu = np.array([[0.01, 0, 0], [0, 0.03, 0.01], [0.1, 0.05, 0.2]])
    fosc = 2 / 3 * (e / PH.AU_CM) * (mu ** 2).sum(1)
    assert np.allclose(PH.rates_from_f(e, fosc, 1.7), PH.rates_from_dipoles(e, mu, 1.7), rtol=1e-4)
    th = PH.thermal(e, [10, 100, 1000], [0, 0, 0], (0.01, 1e5))
    assert abs(th["series"][0]["k_r_s"] - 10) < 1e-6 and abs(th["series"][1]["k_r_s"] - 370) < 0.5
    with tempfile.TemporaryDirectory() as d:
        bar = "-" * 100
        o6 = (f"{bar}\n   SOC CORRECTED ABSORPTION SPECTRUM VIA TRANSITION ELECTRIC DIPOLE MOMENTS\n{bar}\n"
              "     Transition      Energy     Energy  Wavelength fosc(D2)      D2        DX        DY        DZ\n"
              "                      (eV)      (cm-1)    (nm)                 (au**2)    (au)      (au)      (au)\n"
              f"{bar}\n  0-1A  ->  1-1A    2.400000   19357.3   516.6   0.000001000   0.00000   0.0 0.0 0.0\n"
              "  0-1A  ->  2-1A    2.402000   19373.4   516.2   0.000020000   0.00000   0.0 0.0 0.0\n"
              "  0-1A  ->  3-1A    2.420000   19518.6   512.3   0.000300000   0.00000   0.0 0.0 0.0\n"
              "  0-1A  ->  4-1A    2.900000   23390.1   427.5   0.100000000   0.00000   0.0 0.0 0.0\n\n")
        o4 = (f"   SOC CORRECTED ABSORPTION SPECTRUM VIA TRANSITION ELECTRIC DIPOLE MOMENTS\n{bar}\n"
              "States  Energy  Wavelength   fosc         T2         TX        TY        TZ\n"
              "        (cm-1)    (nm)                  (au**2)    (au)      (au)      (au)\n"
              f"{bar}\n   1   19357.3    516.6   0.000001000   0.0 0.0 0.0 0.0\n"
              "   2   19373.4    516.2   0.000020000   0.0 0.0 0.0 0.0\n"
              "   3   19518.6    512.3   0.000300000   0.0 0.0 0.0 0.0\n\n")
        for name, txt in (("o6", o6), ("o4", o4)):
            open(f"{d}/{name}.out", "w").write("ORCA output\n" + txt)
            E, fo = PH.read_orca_soc(f"{d}/{name}.out")
            assert np.allclose(E, [19357.3, 19373.4, 19518.6]) and np.allclose(fo, [1e-6, 2e-5, 3e-4])
    print(f"  phosphor: fit recovers ZFS {f['ZFS_12_cm']:.2f} / {f['ZFS_13_cm']:.2f} cm⁻¹; ORCA 4–6 tables read")


def run(args, lang):
    env = dict(os.environ, MOBILIS_LANG=lang, PYTHONIOENCODING="utf-8")
    r = subprocess.run([sys.executable, "-m", "mobility_tool"] + args, cwd=ROOT, capture_output=True, text=True,
                       encoding="utf-8", errors="replace", env=env, timeout=900)
    if r.returncode != 0:
        print(r.stdout[-2000:], r.stderr[-3000:])
    assert r.returncode == 0, args[0]
    return r.stdout


def check_cli():
    import re
    han = re.compile(r"[一-鿿]")
    with tempfile.TemporaryDirectory() as d:
        E = np.linspace(2.2, 3.0, 300)
        np.savetxt(f"{d}/em.csv", np.c_[E, np.exp(-0.5 * ((E - 2.65) / 0.05) ** 2)], delimiter=",",
                   header="E_eV,fluorescence", comments="")
        _chain(d)
        run(["bde-gen", f"{d}/c4.xyz", "--outdir", f"{d}/b", "--no-freq"], "en")
        man = json.load(open(f"{d}/b/bde_manifest.json"))
        for f in man["fragments"]:
            for tag in ("rad", "cat", "ani"):
                if f["mult"].get(tag):
                    _gauss_log(f"{d}/b/c4_{f['id']}_{tag}.out", -25 * len(f["atoms"]) + 0.05)
        _gauss_log(f"{d}/s0.log", -100.0)
        _gauss_log(f"{d}/cat.log", -99.8)
        sym = ["C", "C", "C", "C", "H", "H"]
        X = np.array([[0, 0, -2.0], [0, 0, -0.7], [0, 0, 0.7], [0, 0, 2.0], [0, 0.9, 2.6], [0, -0.9, -2.6]])
        _archive_log(f"{d}/polar.log", sym, X, [50, 0, 60, 0, 0, 150])
        cmds = [
            ["color", "--spectrum", f"{d}/em.csv:fluorescence", "--stack", STACK, "--theta", "0.8", "--angles",
             "0,20,40,60", "--wl-points", "9", "--out", f"{d}/col"],
            ["bde-read", f"{d}/b", "--s0", f"{d}/s0.log", "--cation", f"{d}/cat.log", "--e-t1", "2.6"],
            ["refractive", "--polar", f"{d}/polar.log", "--density", "1.1", "--theta", "0.8", "--write-nk",
             f"{d}/film.nk", "--out", f"{d}/rf"],
            ["evap", "--e-bulk", "-30000", "--e-gas", "-100", "--n-mol", "100", "--mw", "600", "--density", "1.1",
             "--temp", "300", "--ref-T", "550", "--ref-p", "1", "--bde-json", f"{d}/b/bde.json", "--out", f"{d}/ev"],
            ["device-diagram", "--stack", "ITO | HAT-CN | TAPC | EML(mCBP:MR) | TPBi | LiF/Al", "--emitter-name", "MR",
             "--emitter-ip", "5.65", "--emitter-ea", "2.95", "--emitter-t1", "2.45", "--out", f"{d}/dev"],
            ["phosphor", "--levels-cm", "19357,19376,19527", "--f", "1e-6,2e-5,3e-4", "--n", "1.7",
             "--exp-tau", "2:100,5:60,10:20,20:8,50:3,77:2.2,150:1.6,300:1.4", "--out", f"{d}/ph"],
        ]
        for c in cmds:
            for lang in ("en", "zh"):
                out = run(c, lang)
                if lang == "en":
                    bad = [ln for ln in out.splitlines() if han.search(ln.replace(d, ""))]
                    assert not bad, (c[0], bad[:3])
            print(f"  {c[0]}: " + out.strip().splitlines()[-1][:110])
        for f in ("col.json", "col_cie.png", "col_angular.csv", "col_angular.png", "b/bde.json", "b/bde.png",
                  "rf.json", "film.nk", "ev.json", "dev.png", "dev.json", "ph.json", "ph.png", "b/run_bde.bat"):
            assert os.path.exists(f"{d}/{f}"), f
        for c in ("color", "bde-gen", "bde-read", "refractive", "evap", "device-diagram", "phosphor"):
            for lang in ("en", "zh"):
                assert run([c, "-h"], lang).strip()


def check_i18n():
    import test_v50
    from mobility_tool import i18n
    zh, en = test_v50.strings()
    new = {"colorimetry.py", "bde.py", "refractive.py", "evaporation.py", "devicestack.py", "phosphor.py",
           "cli_oled.py", "gui_domains.py"}
    zh = [x for x in zh if x[0] in new]
    en = [x for x in en if x[0] in new]
    i18n.CLI_LANG = "en"
    bad_zh = sorted({s for _, s in zh if test_v50.HAN.search(i18n.tr_cli(s))})
    i18n.CLI_LANG = "zh"
    bad_en = sorted({s for _, s in en if test_v50.SENT.search(test_v50.TECH.sub(" ", i18n.tr_cli(s)))})
    i18n.CLI_LANG = "en"
    for s in bad_zh[:30]:
        print("zh untranslated:", repr(s))
    for s in bad_en[:80]:
        print("en untranslated:", repr(s))
    assert not bad_zh and not bad_en, (len(bad_zh), len(bad_en))
    print(f"  {len(zh)} Chinese and {len(en)} English strings of the new modules translated")


if __name__ == "__main__":
    check_color()
    check_angular()
    check_bde()
    check_refractive()
    check_evap()
    check_device()
    check_phosphor()
    check_i18n()
    check_cli()
    print("test_v111 ok")
