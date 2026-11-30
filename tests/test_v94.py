"""v1.57.0: linear-bend internal coordinates (cyano groups: complete B matrix, internal-coordinate λ = normal-mode λ,
curvilinear spectra), band-shape report of spectrum (main-peak width, shoulder, sensitivity to the half-height line,
low-frequency broadening), inline-geom (inputs without chk), and every command's -h."""
import os
import re
import subprocess
import sys
import tempfile

import numpy as np

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, ROOT)

from mobility_tool import chkfree as CF  # noqa: E402
from mobility_tool import decomposition as DC  # noqa: E402
from mobility_tool import spectra as SP  # noqa: E402
from mobility_tool.gaussian_io import BOHR2ANG  # noqa: E402
from mobility_tool.tvcf import Pair  # noqa: E402


def cli(*args, lang="en"):
    r = subprocess.run([sys.executable, "-m", "mobility_tool", *args], cwd=ROOT, capture_output=True, text=True,
                       encoding="utf-8", errors="replace", env=dict(os.environ, MOBILIS_LANG=lang))
    assert r.returncode == 0, " ".join(args) + "\n" + r.stdout + r.stderr
    return r.stdout


def benzonitrile():
    sym, X = [], []
    for k in range(6):
        a = np.pi / 3 * k
        sym.append("C")
        X.append([1.39 * np.cos(a), 1.39 * np.sin(a), 0.0])
    for k in range(1, 6):
        a = np.pi / 3 * k
        sym.append("H")
        X.append([2.47 * np.cos(a), 2.47 * np.sin(a), 0.0])
    sym += ["C", "N"]
    X += [[2.83, 0.0, 0.0], [3.99, 0.0, 0.0]]
    return sym, np.array(X)


def test_linear_bends_complete_b_matrix():
    sym, X = benzonitrile()
    ic = DC.build_internal_coords(sym, X)
    assert len(ic["linear"]) == 2                          # one C-C≡N unit, two bend components
    B = DC.wilson_b(X / BOHR2ANG, ic)
    rank, need = DC.b_rank_check(B, len(sym))
    assert rank == need == 3 * 13 - 6
    # without the linear bends the C≡N bending motions are missing (the old behaviour)
    ic0 = dict(ic, linear=[])
    assert DC.b_rank_check(DC.wilson_b(X / BOHR2ANG, ic0), len(sym))[0] == need - 2
    # a rigid rotation does not change the linear-bend values
    th = 0.3
    R = np.array([[np.cos(th), -np.sin(th), 0], [np.sin(th), np.cos(th), 0], [0, 0, 1]])
    q0 = DC._q_values(X, ic)
    n_lin = len(ic["linear"])
    i0 = len(ic["bond"]) + len(ic["angle"])
    q1 = DC._q_values(X @ R.T, ic)
    assert np.allclose(q0[i0:i0 + n_lin], 0, atol=1e-12)
    assert np.allclose(q1[i0:i0 + n_lin], 0, atol=1e-12)


def test_internal_sum_equals_normal_mode_sum_with_cyano():
    """Hessian built in internal space (annihilates rigid motions): the λ summed over internal coordinates must
    equal ½ dxᵀ H dx and the normal-mode sum; before 1.57 the missing C≡N bends distorted it (CNBN: 89 vs 42 meV)."""
    sym, X = benzonitrile()
    ic = DC.build_internal_coords(sym, X)
    Xb = X / BOHR2ANG
    B = DC.wilson_b(Xb, ic)
    rng = np.random.default_rng(3)
    A = rng.normal(size=(B.shape[0], B.shape[0]))
    K = A @ A.T / B.shape[0] * 0.05 + 0.1 * np.eye(B.shape[0])
    H = B.T @ K @ B
    disp = rng.normal(scale=0.01, size=X.shape)
    disp[11:] += np.array([0.0, 0.05, 0.0])                # bend the cyano group
    state = {"symbols": sym, "coords": X, "masses": np.array([12.011] * 6 + [1.008] * 5 + [12.011, 14.007]),
             "hessian": H}
    r = DC.decompose_state(state, X + disp)
    assert r["b_rank"] == r["internal_dof"]
    assert abs(r["lambda_internal_meV"] - r["lambda_normal_modes_meV"]) < 1e-3 * r["lambda_normal_modes_meV"] + 1e-6
    assert not r["warnings"]
    assert "linear bend" in r["internal_by_type_meV"]
    assert any(x["type"] == "linear" for x in r["internal"])


def test_band_shape_shoulder_and_main_peak():
    E = np.linspace(2.6, 3.4, 4000)
    g = lambda c, w: np.exp(-0.5 * ((E - c) / (w / 2.3548)) ** 2)  # noqa: E731
    clean = g(3.16, 0.050)
    s = SP.band_shape(E, clean)
    assert abs(s["fwhm_meV"] - 50) < 1 and abs(s["main_peak_fwhm_meV"] - 50) < 1
    assert not s["warnings"] and s["main_peak_mirrored_side"] is None
    # a low-energy sideband whose top sits near the half-height line (CNBN-like): FWHM jumps, main peak does not
    I = g(3.16, 0.050) + 0.53 * g(3.105, 0.06)
    I /= I.max()
    s0 = SP.band_shape(E, I)
    assert s0["fwhm_meV"] > 80 and s0["main_peak_fwhm_meV"] < 60 and s0["warnings"]
    I = g(3.16, 0.050) + 0.6 * g(3.10, 0.05)
    I /= I.max()
    s = SP.band_shape(E, I)
    assert s["fwhm_meV"] > 90
    assert s["main_peak_mirrored_side"] == "low"
    assert 45 < s["main_peak_fwhm_meV"] < 62
    assert s["shoulders"]["low"] and 0.4 < s["shoulders"]["low"]["height"] < 0.75
    assert s["warnings"] and "half-height" in s["warnings"][0]


def test_low_frequency_width():
    # one soft torsion (15 cm⁻¹, S = 1.1) and one ring mode (1600 cm⁻¹, S = 0.1)
    p = Pair.displaced([15.0, 1600.0], [1.1, 0.1])
    lf = SP.low_frequency_width(p, 300.0)
    w = 15.0 * 1.239841984e-4
    kT = 8.617333262e-5 * 300
    expect = 1000 * 2.354820045 * np.sqrt(1.1 * w * w / np.tanh(w / (2 * kT)))
    assert abs(lf["fwhm_gauss_low_meV"] - expect) < 1e-6 * expect
    assert [round(m["freq_cm-1"]) for m in lf["soft_modes"]] == [15]
    assert abs(lf["lambda_low_meV"] - 1000 * 1.1 * w) < 1e-6


def _fake_log(path, sym, X, charge=0, mult=3, normal=True):
    Z = {"H": 1, "C": 6, "N": 7}
    rows = "\n".join(f"{i + 1:7d}{Z[s]:11d}{0:12d}    {x:12.6f}{y:12.6f}{z:12.6f}" for i, (s, (x, y, z))
                     in enumerate(zip(sym, X)))
    bar = " " + "-" * 69
    txt = (f" Charge = {charge} Multiplicity = {mult}\n Berny optimization.\n Step number   1\n"
           f"                         Standard orientation:\n{bar}\n Center     Atomic      Atomic             "
           f"Coordinates (Angstroms)\n Number     Number       Type             X           Y           Z\n{bar}\n"
           f"{rows}\n{bar}\n    -- Stationary point found.\n" + (" Normal termination of Gaussian 16\n" if normal
                                                                    else ""))
    open(path, "w").write(txt)


def test_inline_geom_cli_crlf_and_readfc():
    sym, X = benzonitrile()
    with tempfile.TemporaryDirectory() as d:
        _fake_log(os.path.join(d, "M_03_T1_optfreq.log"), sym, X)
        gjf = os.path.join(d, "M_07_T1geom_soc.gjf")
        with open(gjf, "w", newline="\r\n") as fh:
            fh.write("%oldchk=M_03_T1_optfreq.chk\n%chk=M_07.chk\n%nprocshared=32\n%mem=40GB\n"
                     "#p td(50-50,nstates=10) wb97xd/6-31g(d) nosymm geom=check guess=read iop(9/40=4)\n\n"
                     "M 07: SOC at T1\n\n0 1\n\n")
        out = cli("inline-geom", gjf)
        new = os.path.join(d, "M_07_T1geom_soc_nochk.gjf")
        assert os.path.isfile(new), out
        raw = open(new, "rb").read().decode()
        assert "\r\n" in raw and "%oldchk" not in raw
        assert "geom=check" not in raw.lower() and "guess=read" not in raw.lower()
        assert "\r\n0 1\r\n" in raw                         # charge / multiplicity of the input kept
        atoms = [l.split() for l in raw.split("\r\n") if re.match(r"^ [A-Z][a-z]? +-?\d", l)]
        assert len(atoms) == 13 and atoms[-1][0] == "N" and abs(float(atoms[-1][1]) - 3.99) < 1e-6
        # opt=(readfc,tight) → calcfc with --calcfc, dropped without; LF input stays LF; unfinished source warned
        _fake_log(os.path.join(d, "M_02_S1_optfreq.log"), sym, X, mult=1, normal=False)
        g2 = os.path.join(d, "M_02b.gjf")
        open(g2, "w").write("%oldchk=M_02_S1_optfreq.chk\n%chk=M_02b.chk\n#p opt=(readfc,tight) freq "
                            "td(nstates=5,root=1) wb97xd/6-31g(d) geom=check guess=read\n\nre\n\n0 1\n\n")
        f, rep = CF.inline_geometry(g2, os.path.join(d, "a.gjf"), calcfc=True)
        txt = open(f).read()
        assert "opt=(calcfc,tight)" in txt and "\r" not in txt
        assert any("did not end normally" in w for w in rep["warnings"])
        f, rep = CF.inline_geometry(g2, os.path.join(d, "b.gjf"))
        assert "opt=(tight)" in open(f).read()
        # an input that reads no chk is left alone
        g3 = os.path.join(d, "plain.gjf")
        open(g3, "w").write("#p b3lyp/6-31g(d)\n\nt\n\n0 1\n H 0 0 0\n H 0 0 0.74\n\n")
        assert CF.inline_geometry(g3)[0] is None
        zh = cli("inline-geom", g2, "--outdir", os.path.join(d, "z"), lang="zh")
        assert "已去掉 opt=readfc" in zh and "没有正常结束" in zh


def test_every_command_help():
    top = cli("-h")
    cmds = re.search(r"\{([a-z0-9,\-]+)\}", top).group(1).split(",")
    assert "inline-geom" in cmds and len(cmds) > 80
    for c in cmds:
        for lang in ("en", "zh"):
            cli(c, "-h", lang=lang)


if __name__ == "__main__":
    for name, f in list(globals().items()):
        if name.startswith("test_"):
            f()
            print("ok", name)
