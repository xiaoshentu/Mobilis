# -*- coding: utf-8 -*-
"""v1.77: distributed multipoles (charge + dipole + quadrupole) in the permanent field of polar / morph.

Independent checks: spherical → Cartesian quadrupole reproduces the real-solid-harmonic potential term by term; the
field is −∇φ (finite differences); the multipole expansion of a small charge cluster matches its exact potential far
away; punch files in bohr with rank 4 sites wrapped over lines; multipoles of a rotated punch geometry come back in
the monomer frame; zero dipoles / quadrupoles reproduce the charge-only cluster energies; the static energy with
dipoles equals that of the equivalent ± charge pairs; CLI polar --multipoles in English and Chinese."""
import os
import subprocess
import sys
import tempfile

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
sys.path.insert(0, ROOT)
os.environ.setdefault("MOBILIS_LANG", "en")
os.environ.setdefault("MPLBACKEND", "Agg")
from mobility_tool import polar as P  # noqa: E402

D = tempfile.mkdtemp()
rng = np.random.default_rng(5)


def test_spherical_term():
    Q = rng.normal(size=9)
    q, mu, th = P.spherical_to_cartesian(Q)
    assert abs(np.trace(th)) < 1e-12 and np.allclose(th, th.T)
    s3 = np.sqrt(3)
    for _ in range(5):
        x, y, z = rng.normal(size=3)
        stone = (Q[4] * (3 * z * z - (x * x + y * y + z * z)) / 2 + s3 * Q[5] * x * z + s3 * Q[6] * y * z
                 + s3 / 2 * Q[7] * (x * x - y * y) + s3 * Q[8] * x * y)
        r = np.array([x, y, z])
        assert abs(r @ th @ r - stone) < 1e-12
        assert abs(mu @ r - (Q[1] * z + Q[2] * x + Q[3] * y)) < 1e-12


def test_field_and_expansion():
    src = rng.normal(scale=0.3, size=(5, 3)); qs = rng.normal(size=5); qs -= qs.mean()
    mu = (qs[:, None] * src).sum(0)
    th = 0.5 * sum(qi * (3 * np.outer(s, s) - s @ s * np.eye(3)) for qi, s in zip(qs, src))
    mol_t, mol_s = np.array([1]), np.array([0])
    for dist in (8.0, 16.0):
        t = np.array([[dist, 0.4 * dist, -0.3 * dist]])
        _, phi = P.multipole_field_potential(t, mol_t, np.zeros((1, 3)), mol_s, mu[None], th[None], field=False)
        exact = (qs / np.linalg.norm(t - src, axis=1)).sum()
        assert abs(phi[0] - exact) < 0.02 * abs(exact) + 5.0 / dist ** 4
    t = np.array([[3.0, -2.0, 4.0]])
    F, _ = P.multipole_field_potential(t, mol_t, np.zeros((1, 3)), mol_s, mu[None], th[None])
    h = 1e-5
    for c in range(3):
        e = np.zeros(3); e[c] = h
        pp = P.multipole_field_potential(t + e, mol_t, np.zeros((1, 3)), mol_s, mu[None], th[None], field=False)[1]
        pm = P.multipole_field_potential(t - e, mol_t, np.zeros((1, 3)), mol_s, mu[None], th[None], field=False)[1]
        assert abs(-(pp - pm)[0] / (2 * h) - F[0, c]) < 1e-6


def benzene():
    sym, Y = [], []
    for ln in open(os.path.join(ROOT, "examples", "benzene.xyz")).read().split("\n")[2:]:
        t = ln.split()
        if len(t) >= 4:
            sym.append(t[0]); Y.append([float(x) for x in t[1:4]])
    Y = np.array(Y)
    return sym, Y - Y.mean(0)


def write_punch(path, sym, X_A, Qsph, rank4_first=False):
    lines = ["! test punch", ""]
    for i, (e, x) in enumerate(zip(sym, X_A / P.BOHR)):
        r = 4 if (rank4_first and i == 0) else 2
        lines.append(f"{e}{i + 1}   {x[0]:.8f}  {x[1]:.8f}  {x[2]:.8f}   Rank {r}")
        comp = list(Qsph[i]) + ([0.1] * 16 if r == 4 else [])
        for k in range(0, len(comp), 5):
            lines.append("   " + "  ".join(f"{v:.8f}" for v in comp[k:k + 5]))
    open(path, "w").write("\n".join(lines) + "\n")


def test_punch_and_rotation():
    sym, Y = benzene()
    Y = Y + rng.normal(scale=0.15, size=Y.shape)          # no symmetry: the atom match is unique
    Qs = rng.normal(scale=0.1, size=(len(sym), 9)); Qs[:, 0] -= Qs[:, 0].mean()
    a = 0.7
    Rz = np.array([[np.cos(a), -np.sin(a), 0], [np.sin(a), np.cos(a), 0], [0, 0, 1.0]])
    Rx = np.array([[1, 0, 0], [0, np.cos(1.1), -np.sin(1.1)], [0, np.sin(1.1), np.cos(1.1)]])
    R = Rz @ Rx                                    # punch geometry = Y rotated: x_p = R y
    Xp = Y @ R.T + np.array([1.0, -2.0, 0.5])
    order = rng.permutation(len(sym))
    cart = [P.spherical_to_cartesian(Q) for Q in Qs]      # in the monomer frame
    Qp = []
    for i in order:                                # rotate each site's multipoles into the punch frame
        q, mu, th = cart[i]
        mu_p, th_p = R @ mu, R @ th @ R.T
        Qp.append([q, mu_p[2], mu_p[0], mu_p[1], th_p[2, 2], 2 * th_p[0, 2] / np.sqrt(3), 2 * th_p[1, 2] / np.sqrt(3),
                   (th_p[0, 0] - th_p[1, 1]) / np.sqrt(3), 2 * th_p[0, 1] / np.sqrt(3)])
    p = os.path.join(D, "b.punch")
    write_punch(p, [sym[i] for i in order], Xp[order], Qp, rank4_first=True)
    s2, X2, q2, mu2, th2 = P.read_punch(p)
    assert np.allclose(X2, Xp[order], atol=1e-6) and len(s2) == len(sym)
    mp = P.multipole_set(sym, Y, p)
    assert mp["rmsd"] < 1e-4
    for i in range(len(sym)):
        q, mu, th = cart[i]
        assert abs(mp["q"][i] - q) < 1e-6
        assert np.allclose(mp["mu"][i], mu * P.BOHR, atol=1e-6)
        assert np.allclose(mp["th"][i], th * P.BOHR ** 2, atol=1e-6)
    return sym, Y, mp


def cluster():
    sym, Y = benzene()
    lat = np.diag([6.6, 6.9, 7.2])
    Xm, _, ci = P.crystal_cluster(lat, [(np.eye(3), np.zeros(3))], Y, 0, 9.0)
    return sym, Y, Xm, ci


def test_cluster_energies():
    sym, Y, Xm, ci = cluster()
    a1 = P.atomic_polarizabilities(sym)
    q0 = np.array([-0.12 if e == "C" else 0.12 for e in sym])
    dq = {"h": np.full(len(sym), 1 / 12)}
    ref, _ = P._cluster_energies(Xm, ci, a1, q0, dq)
    mp0 = {"Y": Y, "q": q0, "mu": np.zeros((len(sym), 3)), "th": np.zeros((len(sym), 3, 3))}
    got, _ = P._cluster_energies(Xm, ci, a1, q0, dq, mp=mp0)
    for k in ("static", "cross", "pol"):
        assert abs(ref["h"][k] - got["h"][k]) < 1e-9
    # dipoles along the C–H bonds ↔ ± point charges ±δ apart: same static energy
    mu = np.zeros((len(sym), 3)); s = 0.02
    for i, e in enumerate(sym):
        if e == "H":
            mu[i] = 0.05 * Y[i] / np.linalg.norm(Y[i])
    mpd = dict(mp0, q=np.zeros(len(sym)), mu=mu)
    got, _ = P._cluster_energies(Xm, ci, a1, None, dq, mp=mpd)
    M, nat, _ = Xm.shape
    X = Xm.reshape(-1, 3)
    pts, qq = [], []
    for m in range(M):
        if m == ci:
            continue
        for i in range(nat):
            if np.any(mu[i]):
                u = mu[i] / np.linalg.norm(mu[i]); qv = np.linalg.norm(mu[i]) / s
                pts += [X[m * nat + i] + 0.5 * s * u, X[m * nat + i] - 0.5 * s * u]; qq += [qv, -qv]
    pts, qq = np.array(pts), np.array(qq)
    phi = (qq[None] / np.linalg.norm(X[ci * nat:(ci + 1) * nat, None] - pts[None], axis=-1)).sum(1)
    assert abs(got["h"]["static"] - P.COUL * dq["h"] @ phi) < 1e-4 * max(1, abs(got["h"]["static"]))


def test_cli():
    from mobility_tool.ceds import CEDS
    from mobility_tool.crystal import find_molecules, read_cif
    cif = os.path.join(ROOT, "examples", "pentacene.cif")
    crys = read_cif(cif); ce = CEDS(crys, find_molecules(crys), cutoff=4.0)
    Qs = np.zeros((len(ce.sym), 9))
    for i, e in enumerate(ce.sym):
        Qs[i, 0] = -0.1 if e == "C" else 0.0
        Qs[i, 4] = -0.3 if e == "C" else 0.0       # π quadrupole (Θzz in the molecular frame)
    Qs[:, 0] -= Qs[:, 0].mean()
    p = os.path.join(D, "pent.punch")
    write_punch(p, ce.sym, np.asarray(ce.Y), Qs)
    for lang in ("en", "zh"):
        r = subprocess.run([sys.executable, "-m", "mobility_tool", "polar", "--cif", cif, "--radii", "7,9",
                            "--multipoles", p, "--quiet"], cwd=ROOT, capture_output=True, text=True, encoding="utf-8",
                           env={**os.environ, "MOBILIS_LANG": lang, "PYTHONIOENCODING": "utf-8"}, timeout=900)
        assert r.returncode == 0, r.stderr
        assert "P+" in r.stdout
        assert ("Distributed multipoles" in r.stdout) if lang == "en" else ("分布多极" in r.stdout), r.stdout[:400]


def main():
    test_spherical_term(); test_field_and_expansion(); test_punch_and_rotation(); test_cluster_energies(); test_cli()
    print("test_v127 ok")


if __name__ == "__main__":
    main()
