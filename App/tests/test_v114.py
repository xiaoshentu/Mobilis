# -*- coding: utf-8 -*-
"""v1.70.0: isotope effect on hopping with quantum nuclear tunneling (isotope.py, command `isotope`).

Independent checks: a diatomic C–H oscillator gives ω_D/ω_H = √(μ_H/μ_D) exactly; for a benzene model Hessian the
normal-mode reorganization energy is the same for every isotopologue (Born–Oppenheimer: Hessian and Δx independent
of the masses); with all modes classical the FGR rate shows no isotope effect (Marcus limit); deuteration and ¹³C give
negative isotope effects (slower hopping), partial deuteration a smaller one; D@aromatic selects the six H of benzene;
invalid specifications are rejected; mode contributions add up to the full ln ratio for perdeuteration; the command
writes CSV / JSON and mode files that `tunneling` reads back with the same rate ratio."""
import csv
import json
import os
import subprocess
import sys
import tempfile
from pathlib import Path

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
sys.path.insert(0, ROOT)
sys.path.insert(0, HERE)
os.environ["PYTHONIOENCODING"] = "utf-8"  # _WINENV
os.environ.setdefault("MOBILIS_LANG", "en")
os.environ.setdefault("MPLBACKEND", "Agg")

from mobility_tool import isotope as ISO  # noqa: E402
from mobility_tool.gaussian_io import BOHR2ANG, MASSES, read_xyz  # noqa: E402
from test_decomposition import model_hessian, write_freq_fchk  # noqa: E402

TMP = Path(tempfile.mkdtemp())


def benzene_pair(scale=0.015, seed=3):
    atoms = read_xyz(os.path.join(ROOT, "examples", "benzene.xyz"))
    sym = [a[0] for a in atoms]
    x_n = np.array([a[1:] for a in atoms], float)
    h_n, b_n = model_hessian(sym, x_n)
    dq = np.random.default_rng(seed).normal(size=b_n.shape[0]) * scale
    dx = b_n.T @ np.linalg.pinv(b_n @ b_n.T) @ dq
    x_c = x_n + dx.reshape(-1, 3) * BOHR2ANG
    h_c, _ = model_hessian(sym, x_c)
    m = np.array([MASSES[s] for s in sym])
    neu = {"symbols": sym, "coords": x_n, "masses": m, "hessian": h_n}
    ion = {"symbols": sym, "coords": x_c, "masses": m.copy(), "hessian": h_c}
    return neu, ion


def test_diatomic():
    k = 0.35                                                   # Hartree / bohr²
    x = np.array([[0.0, 0.0, 0.0], [0.0, 0.0, 1.09]])
    e = np.array([0.0, 0.0, 1.0])
    blk = k * np.outer(e, e)
    H = np.block([[blk, -blk], [-blk, blk]])
    st = {"symbols": ["C", "H"], "coords": x, "hessian": H}
    other = x + np.array([[0, 0, 0], [0, 0, 0.02]])
    f = {}
    for lab, mh in (("H", MASSES["H"]), ("D", ISO.ISOTOPES["D"][1])):
        rows, _, _ = ISO.modes(st, other, np.array([MASSES["C"], mh]))
        f[lab] = max(r["freq_cm-1"] for r in rows)
    mu = lambda a, b: a * b / (a + b)  # noqa: E731
    expect = np.sqrt(mu(MASSES["C"], MASSES["H"]) / mu(MASSES["C"], ISO.ISOTOPES["D"][1]))
    assert abs(f["D"] / f["H"] - expect) < 1e-6, (f, expect)
    print(f"diatomic: ω_D/ω_H = {f['D'] / f['H']:.6f} (exact {expect:.6f})")


def test_specs():
    neu, _ = benzene_pair()
    sym, x = neu["symbols"], neu["coords"]
    h = [i for i, s in enumerate(sym) if s == "H"]
    assert sorted(ISO.parse_spec("D", sym, x)) == h
    assert sorted(ISO.parse_spec("D@aromatic", sym, x)) == h
    m = ISO.parse_spec("13C+D@" + str(h[0] + 1), sym, x)
    assert len(m) == 7 and abs(m[h[0]] - 2.01410178) < 1e-8
    assert ISO.parse_spec(f"X@{h[1] + 1}=3.5", sym, x) == {h[1]: 3.5}
    for bad in ("Q", "D@alkyl", "13C@" + str(h[0] + 1), "D@99", "13C@aromatic", ""):
        try:
            ISO.parse_spec(bad, sym, x)
        except ValueError:
            continue
        raise AssertionError(f"accepted {bad!r}")
    print("substitution specifications ok")


def test_physics():
    pair = benzene_pair()
    h = [i + 1 for i, s in enumerate(pair[0]["symbols"]) if s == "H"]
    specs = ["D", "13C", "D@aromatic", f"D@{h[0]},{h[1]}"]
    r = ISO.isotope_effect(None, None, specs, temps=(150, 300), lam_out=0.05, decompose_T=300, pair=pair)
    lam0 = sum(m["lambda_meV"] for m in r["natural"]["modes_neutral"] + r["natural"]["modes_ion"])
    assert lam0 > 20, lam0
    by = {e["spec"]: e for e in r["isotopologues"]}
    for e in r["isotopologues"]:
        assert abs(e["lambda_normal_modes_meV"] / lam0 - 1) < 1e-4, (e["spec"], e["lambda_normal_modes_meV"], lam0)
        for row in e["rows"]:
            assert row["k_ratio_iso_over_natural"] < 1.0, (e["spec"], row)
            assert abs(row["lambda_eV"] - (lam0 / 1000 + 0.05)) < 2e-5
    d = {row["T_K"]: row["k_ratio_iso_over_natural"] for row in by["D"]["rows"]}
    part = {row["T_K"]: row["k_ratio_iso_over_natural"] for row in by[f"D@{h[0]},{h[1]}"]["rows"]}
    assert all(d[T] < part[T] < 1 for T in d), (d, part)
    assert by["D"]["rows"] == by["D@aromatic"]["rows"]
    assert by["D"]["omega_lambda_cm"] < r["natural"]["omega_lambda_cm"]
    c = by["D"]["contributions"]
    assert abs(c["sum_dln_k"] / c["exact_dln_k"] - 1) < 0.3, c["sum_dln_k"] / c["exact_dln_k"]
    # (mass-weighted Eckart alignment differs between isotopologues only at second order in Δx)
    # all modes classical: Marcus limit, no isotope effect
    rc = ISO.isotope_effect(None, None, ["D"], temps=(300,), lam_out=0.05, classical_below=1e5, pair=pair)
    ratio = rc["isotopologues"][0]["rows"][0]["k_ratio_iso_over_natural"]
    assert abs(ratio - 1) < 1e-6, ratio
    print(f"benzene model: λ = {lam0:.1f} meV for every isotopologue; k(D)/k(H) = {d[300]:.4f} at 300 K, "
          f"{d[150]:.4f} at 150 K; two D: {part[300]:.4f}; all classical: {ratio:.6f}")


def test_cli():
    neu, ion = benzene_pair()
    fn, fi = TMP / "neutral.fchk", TMP / "cation.fchk"
    write_freq_fchk(fn, neu["symbols"], neu["coords"], neu["hessian"])
    write_freq_fchk(fi, ion["symbols"], ion["coords"], ion["hessian"], energy=-231.7)
    out, js, md = TMP / "iso.csv", TMP / "iso.json", TMP / "modes"
    for lang in ("en", "zh"):
        env = dict(os.environ, MOBILIS_LANG=lang, PYTHONIOENCODING="utf-8")
        p = subprocess.run([sys.executable, "-m", "mobility_tool", "isotope", str(fn), str(fi), "--sub", "D", "13C",
                            "--temps", "200,300", "--lam-out", "0.05", "--out", str(out), "--json", str(js),
                            "--write-modes", str(md)], cwd=ROOT, capture_output=True, text=True, encoding="utf-8",
                           env=env, timeout=600)
        assert p.returncode == 0, p.stderr
        assert "Marcus" in p.stdout
    rows = list(csv.DictReader(open(out, encoding="utf-8-sig")))
    assert {r["spec"] for r in rows} == {"D", "13C"} and len(rows) == 4
    res = json.load(open(js, encoding="utf-8"))
    assert len(res["isotopologues"]) == 2
    # the mode files of the isotopologue reproduce the ratio through the tunneling module
    from mobility_tool.tunneling import FGRRate, modes_from_files
    nat = [(m["freq_cm-1"], m["S"]) for m in res["natural"]["modes_neutral"] + res["natural"]["modes_ion"]
           if m["freq_cm-1"] > 0 and m["S"] > 0]
    iso = modes_from_files([md / "iso_D_neutral_modes.csv", md / "iso_D_ion_modes.csv"])
    k_n = FGRRate(nat, 300, lam_cl=0.05).k_over_v2(0.0)
    k_d = FGRRate(iso, 300, lam_cl=0.05).k_over_v2(0.0)
    ref = next(float(r["k_ratio_iso_over_natural"]) for r in rows if r["spec"] == "D" and float(r["T_K"]) == 300)
    assert abs(k_d / k_n / ref - 1) < 1e-3, (k_d / k_n, ref)
    print(f"command: CSV, JSON and mode files consistent (k(D)/k(H) = {ref:.4f})")


def main():
    test_diatomic()
    test_specs()
    test_physics()
    test_cli()


if __name__ == "__main__":
    main()
    print("test_v114 ok")
