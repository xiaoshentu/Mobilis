# -*- coding: utf-8 -*-
"""v1.71.0: ct-number (fragment CT number from the Löwdin-orthogonalized transition density) and fmo-ratio.

Independent checks on an EHT wavefunction (fake fchk) of a benzene · hexafluorobenzene pair 8 Å apart: S rebuilt
from the MO coefficients equals the AO overlap of the basis; for an excitation between an orbital localized on one
molecule and an orbital localized on the other the CT number is > 0.95 with the hole on the first and the electron on
the second fragment; for an excitation within one molecule it is < 0.05; a mixed state 50/50 gives ≈ 0.5; Ω is the
same when computed by brute force with S^½ from the true overlap; the near-triplet rule and ΔE_ST follow from the
state list. fmo-ratio reproduces R_A, R_D from given orbital energies."""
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
TMP = Path(tempfile.mkdtemp())


def _run(args, lang="en", cwd=None):
    env = dict(os.environ, MOBILIS_LANG=lang, PYTHONIOENCODING="utf-8", MPLBACKEND="Agg")
    p = subprocess.run([sys.executable, "-m", "mobility_tool"] + args, cwd=cwd or ROOT, capture_output=True, text=True,
                       encoding="utf-8", env=env, timeout=600)
    return p

from fake_fchk import write_fake_fchk  # noqa: E402
from mobility_tool import ctnumber as CT  # noqa: E402
from mobility_tool.gaussian_io import read_xyz  # noqa: E402
from mobility_tool.wavefunction import Wavefunction  # noqa: E402


def dimer():
    bz = read_xyz(os.path.join(ROOT, "examples", "benzene.xyz"))
    X = np.array([a[1:] for a in bz], float)
    X -= X.mean(0)
    sym = [a[0] for a in bz]
    hf = [("F" if s == "H" else s) for s in sym]
    Xf = X.copy()
    for k, s in enumerate(sym):
        if s == "H":
            c = np.argmin([np.linalg.norm(X[k] - X[j]) if sym[j] == "C" else 1e9 for j in range(len(sym))])
            Xf[k] = X[c] + 1.35 * (X[k] - X[c]) / np.linalg.norm(X[k] - X[c])
    atoms = [(s, *x) for s, x in zip(sym, X)] + [(s, *(x + [0, 0, 8.0])) for s, x in zip(hf, Xf)]
    return atoms, len(sym)


def localized(w, O, nA):
    """Fragment-A weight of every MO (Löwdin)."""
    a = np.isin(w.atom_of_bf, np.arange(nA))
    return (O[a] ** 2).sum(0)


def td_log(path, states):
    lines = [" Excitation energies and oscillator strengths:", ""]
    for k, (mult, e, cfg) in enumerate(states):
        lines.append(f" Excited State {k + 1:3d}:      {mult}-A      {e:.4f} eV  {1239.84 / e:.2f} nm  f=0.0100  "
                     "<S**2>=0.000")
        for i, a, c in cfg:
            lines.append(f"      {i} -> {a}        {c:.5f}")
    lines += ["", " SavETr:  write IOETrn=   770"]
    Path(path).write_text("\n".join(lines) + "\n")
    return path


def setup():
    atoms, nA = dimer()
    f = TMP / "pair.fchk"
    write_fake_fchk(f, atoms)
    w = Wavefunction(f)
    O = CT.lowdin_vectors(w)
    wA = localized(w, O, nA)
    nocc = w.nalpha
    occA = [i for i in range(nocc) if wA[i] > 0.98]
    occB = [i for i in range(nocc) if wA[i] < 0.02]
    virA = [i for i in range(nocc, w.nmo) if wA[i] > 0.98]
    virB = [i for i in range(nocc, w.nmo) if wA[i] < 0.02]
    assert occA and occB and virA and virB, (len(occA), len(occB), len(virA), len(virB))
    iA, iB, aA, aB = occA[-1] + 1, occB[-1] + 1, virA[0] + 1, virB[0] + 1
    states = [("Singlet", 3.00, [(iA, aB, 0.70711)]),                    # CT A → B
              ("Singlet", 3.50, [(iA, aA, 0.70711)]),                    # local on A
              ("Triplet", 2.95, [(iA, aB, 0.50), (iA, aA, 0.50)]),        # mixed
              ("Triplet", 3.05, [(iB, aB, 0.70711)])]                    # local on B, close to S1
    log = td_log(TMP / "pair_td.log", states)
    return f, log, nA, w


def test_ct():
    f, log, nA, w = setup()
    # overlap rebuilt from the MOs equals the basis overlap
    from mobility_tool.eht import build_basis, overlap_matrix
    atoms, _ = dimer()
    shells, nbf, _ = build_basis([a[0] for a in atoms], np.array([a[1:] for a in atoms], float))
    S = overlap_matrix(shells, nbf)
    assert np.allclose(np.linalg.inv(w.Ca @ w.Ca.T), S, atol=1e-6)
    res = CT.analyse_states(f, log, [f"bz=1-{nA}", f"hfb={nA + 1}-{2 * nA}"])
    st = {r["label"]: r for r in res["states"]}
    assert st["S1"]["CT"] > 0.95 and st["S1"]["hole"]["bz"] > 0.95 and st["S1"]["electron"]["hfb"] > 0.95
    assert st["S2"]["CT"] < 0.05 and st["T2"]["CT"] < 0.05
    assert abs(st["T1"]["CT"] - 0.5) < 0.05, st["T1"]["CT"]
    # brute force with S^½ of the true overlap
    wS, U = np.linalg.eigh(S)
    Sh = (U * np.sqrt(wS)) @ U.T
    i, a = 0, 0
    from mobility_tool.orbplot import parse_td_configs
    cfg, _, _ = parse_td_configs(log, 3)
    T = sum(c * np.outer(w.Ca[:, i - 1], w.Ca[:, a - 1]) for i, a, c, _ in cfg)
    TL = Sh @ T @ Sh
    m = np.isin(w.atom_of_bf, np.arange(nA))
    om = (TL ** 2)
    ct = (om[np.ix_(m, ~m)].sum() + om[np.ix_(~m, m)].sum()) / om.sum()
    assert abs(ct - st["T1"]["CT"]) < 1e-8
    s = CT.summary(res, 0.1, 0.5)
    assert abs(s["dEST_eV"] - 0.05) < 1e-9 and s["tn_rule"]
    assert {t["label"] for t in s["near_triplets"]} == {"T1", "T2"}
    print(f"ct-number: S1 {st['S1']['CT']:.3f}, S2 {st['S2']['CT']:.3f}, T1 {st['T1']['CT']:.3f}")


def test_fmo():
    r = CT.fmo_ratios((-5.5, -1.0), (-6.5, -2.5))
    assert abs(r["R_A"] - 4.0 / 3.0) < 1e-12 and abs(r["R_D"] - 4.5 / 3.0) < 1e-12 and r["CT_favoured"]
    r2 = CT.fmo_ratios((-5.0, -2.0), (-5.2, -2.4))
    assert abs(r2["R_A"] - 2.8 / 2.6) < 1e-12 and not r2["CT_favoured"]
    print("fmo-ratio ok")


def test_cli():
    f, log, nA, _ = setup()
    p = _run(["ct-number", str(f), str(log), "--frag", f"donor=1-{nA}", "--out", str(TMP / "ct")])
    assert p.returncode == 0, p.stderr
    js = json.load(open(TMP / "ct.json"))
    assert js["summary"]["tn_rule"] and "rest" in js["fragments"]
    assert "ΔE_ST" in p.stdout
    p = _run(["fmo-ratio", "--donor=-5.5,-1.0", "--acceptor=-6.5,-2.5"])
    assert p.returncode == 0 and "R_A = 1.33" in p.stdout, p.stdout + p.stderr
    p = _run(["fmo-ratio", "--donor", str(f), "--acceptor=-6.5,-2.5"])
    assert p.returncode == 0, p.stderr
    z = _run(["--lang", "zh", "ct-number", str(f), str(log), "--frag", f"1-{nA}", "--out", str(TMP / "ctz")])
    assert z.returncode == 0 and "片段" in z.stdout, z.stdout + z.stderr
    print("ct commands ok")


def main():
    test_ct()
    test_fmo()
    test_cli()


if __name__ == "__main__":
    main()
    print("test_v120 ok")
