# -*- coding: utf-8 -*-
"""diabat: GMH and FCD diabatization from one TD output + fchk (diabat.py, v1.73).

Benzene · hexafluorobenzene 8 Å apart with an EHT wavefunction (fake fchk): orbitals are localized on one molecule
each. Two adiabatic singlets are written as rotations of a local excitation LE (HOMO_A → LUMO_A) and a charge-
transfer excitation CT (HOMO_A → LUMO_B) by an angle θ, with energies E1 < E2. The diabatic Hamiltonian is then known
exactly: E_LE, E_CT and V = (E2 − E1) sin θ cos θ. Both FCD and GMH (point-charge dipoles and a dipole table) must
recover it, the CT diabatic state must carry Δq ≈ 2, the two-state closed form must equal the matrix result, a
three-state case (added local excitation on B, uncoupled) must leave V(LE, CT) unchanged, and the ground-state
coupling of a pure CT state must vanish. The command runs in English and Chinese."""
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
os.environ.setdefault("MPLBACKEND", "Agg")
TMP = Path(tempfile.mkdtemp())

from fake_fchk import write_fake_fchk  # noqa: E402
from mobility_tool import ctnumber as CT  # noqa: E402
from mobility_tool import diabat as DB  # noqa: E402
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


def td_log(path, states):
    lines = [" Excitation energies and oscillator strengths:", ""]
    for k, (mult, e, cfg) in enumerate(states):
        lines.append(f" Excited State {k + 1:3d}:      {mult}-A      {e:.4f} eV  {1239.84 / e:.2f} nm  f=0.0100  "
                     "<S**2>=0.000")
        for i, a, c in cfg:
            lines.append(f"      {i} -> {a}        {c:.6f}")
    lines += ["", " SavETr:  write IOETrn=   770"]
    Path(path).write_text("\n".join(lines) + "\n")
    return path


atoms, nA = dimer()
fchk = TMP / "pair.fchk"
write_fake_fchk(fchk, atoms)
w = Wavefunction(fchk)
O = CT.lowdin_vectors(w)
wA = (O[np.isin(w.atom_of_bf, np.arange(nA))] ** 2).sum(0)
nocc = w.nalpha
occA = [i for i in range(nocc) if wA[i] > 0.98]
occB = [i for i in range(nocc) if wA[i] < 0.02]
virA = [i for i in range(nocc, w.nmo) if wA[i] > 0.98]
virB = [i for i in range(nocc, w.nmo) if wA[i] < 0.02]
iA, iB, aA, aB = occA[-1] + 1, occB[-1] + 1, virA[0] + 1, virB[0] + 1
FR = [f"bz=1-{nA}", f"hfb={nA + 1}-{2 * nA}"]

c0 = 0.70710678
th = 0.35
E1, E2 = 3.10, 3.60
cs, sn = np.cos(th), np.sin(th)
# ψ1 = cos θ LE + sin θ CT,  ψ2 = −sin θ LE + cos θ CT
mixed = [("Singlet", E1, [(iA, aA, c0 * cs), (iA, aB, c0 * sn)]),
         ("Singlet", E2, [(iA, aA, -c0 * sn), (iA, aB, c0 * cs)]),
         ("Singlet", 3.80, [(iB, aB, c0)])]
log = td_log(TMP / "mix.log", mixed)
E_LE = cs * cs * E1 + sn * sn * E2
E_CT = sn * sn * E1 + cs * cs * E2
V = (E2 - E1) * sn * cs

for method in ("fcd", "gmh"):
    res = DB.analyse(fchk, log, [1, 2], FR, method=method)
    d = res["methods"][method]
    H = np.array(d["H_eV"])
    assert abs(abs(H[0, 1]) - V) < 2e-3, (method, H, V)
    Ed = sorted(np.diag(H))
    assert abs(Ed[0] - E_LE) < 2e-3 and abs(Ed[1] - E_CT) < 2e-3, (method, Ed)
    dq = d["delta_q_diabatic"]
    k_ct = int(np.argmax(np.abs(dq)))
    assert abs(abs(dq[k_ct]) - 2.0) < 0.05 and abs(dq[1 - k_ct]) < 0.05, dq
    assert abs(H[k_ct, k_ct] - E_CT) < 2e-3
# two-state closed form = matrix result (FCD)
res = DB.analyse(fchk, log, [1, 2], FR, method="fcd")
dq = res["delta_q"]
assert abs(DB.two_state(E1, E2, dq[0][0], dq[1][1], dq[0][1]) - V) < 2e-3
# adiabatic Δq is the rotation of (0, 2): Δq_11 = 2 sin²θ, Δq_22 = 2 cos²θ, Δq_12 = 2 sinθ cosθ (up to sign)
assert abs(dq[0][0] - 2 * sn * sn) < 0.03 and abs(dq[1][1] - 2 * cs * cs) < 0.03 and abs(abs(dq[0][1]) - 2 * sn * cs) < 0.03
# three states: the local excitation on B does not couple, V(LE, CT) unchanged
res3 = DB.analyse(fchk, log, [1, 2, 3], FR, method="fcd")
H3 = np.array(res3["methods"]["fcd"]["H_eV"])
q3 = np.array(res3["methods"]["fcd"]["delta_q_diabatic"])
ict = int(np.argmax(q3))
ile = [k for k in range(3) if abs(H3[k, k] - E_LE) < 2e-3][0]
assert abs(abs(H3[ile, ict]) - V) < 2e-3
# GMH with a dipole table equal to the point-charge dipoles (in e bohr) gives the same couplings
sm = DB.state_matrices(fchk, log, [1, 2], include_ground=False)
mu = DB.dipole_matrix(sm) / DB.BOHR
tab = TMP / "dip.txt"
tab.write_text("\n".join(f"{a} {b} {mu[k, l, 0]:.8f} {mu[k, l, 1]:.8f} {mu[k, l, 2]:.8f}"
                         for k, a in enumerate([1, 2]) for l, b in enumerate([1, 2]) if l >= k) + "\n")
rt = DB.analyse(fchk, log, [1, 2], FR, method="gmh", dipoles=tab)
assert abs(abs(rt["methods"]["gmh"]["H_eV"][0][1]) - V) < 2e-3 and not rt["methods"]["gmh"]["missing_dipoles"]
# a pure CT state does not couple to the ground state through FCD (no transition charge between fragments)
pure = td_log(TMP / "pure.log", [("Singlet", 3.0, [(iA, aB, c0)])])
rg = DB.analyse(fchk, pure, [1], FR, method="fcd", include_ground=True)
assert rg["basis"] == [0, 1] and rg["methods"]["fcd"]["couplings"][0]["V_meV"] < 5
# errors
for bad in (dict(donor="bz", acceptor="bz"), dict(donor="nope")):
    try:
        DB.analyse(fchk, log, [1, 2], FR, **bad)
    except ValueError:
        pass
    else:
        raise AssertionError(bad)


def run(args, lang="en"):
    env = dict(os.environ, MOBILIS_LANG=lang, PYTHONIOENCODING="utf-8", MPLBACKEND="Agg")
    return subprocess.run([sys.executable, "-m", "mobility_tool"] + args, cwd=ROOT, capture_output=True, text=True,
                          encoding="utf-8", env=env, timeout=300)


p = run(["diabat", str(fchk), str(log), "--states", "1-2", "--frag"] + FR + ["--out", str(TMP / "d")])
assert p.returncode == 0, p.stdout + p.stderr
assert "FCD diabatic states" in p.stdout and "GMH diabatic states" in p.stdout and "two-state FCD" in p.stdout
j = json.loads((TMP / "d.json").read_text(encoding="utf-8"))
assert abs(j["two_state_fcd_meV"] - 1000 * V) < 2 and set(j["methods"]) == {"fcd", "gmh"}
z = run(["diabat", str(fchk), str(log), "--states", "1-3", "--frag"] + FR + ["--method", "fcd", "--out",
                                                                             str(TMP / "z")], lang="zh")
assert z.returncode == 0 and "透热态" in z.stdout and "绝热态" in z.stdout, z.stdout + z.stderr
e = run(["diabat", str(fchk), str(log), "--states", "1", "--frag"] + FR)
assert e.returncode != 0 and "at least two states" in e.stderr, e.stderr
print("ok")
