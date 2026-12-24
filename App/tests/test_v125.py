# -*- coding: utf-8 -*-
"""v1.72.0: polar --pair, electron–hole (CT) pair binding energy vs distance.

Independent checks: (1) E_bind from pair_energies equals the brute-force difference of total linear-response
energies E(h+e) − E(h) − E(e) of the same cluster (intermolecular Coulomb + Thole induction), and the 1/R tail
added to it is (1 − 1/ε_LL)e²/R; the tail-corrected E_bind of two cluster sizes agree better than the raw ones; (2) with vanishing
polarizabilities E_bind is the bare Coulomb sum and tends to −e²/(4πε0 d); (3) the environment screens the pair
(E_ind > 0, 1 < ε_eff); (4) fit_screening recovers ε of a synthetic −1/(εd) profile; (5) CLI --pair-only writes the
CSV and figure, in English and Chinese."""
import csv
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


def benzene():
    sym, Y = [], []
    for ln in open(os.path.join(ROOT, "examples", "benzene.xyz")).read().split("\n")[2:]:
        t = ln.split()
        if len(t) >= 4:
            sym.append(t[0]); Y.append([float(x) for x in t[1:4]])
    Y = np.array(Y)
    return sym, Y - Y.mean(0)


def system():
    sym, Y = benzene()
    lat = np.diag([6.6, 6.9, 7.2])
    frames = [(np.eye(3), np.zeros(3))]
    nC = sum(e == "C" for e in sym)
    dq = np.array([1.0 / nC if e == "C" else 0.0 for e in sym])
    ch = {"q0": np.zeros(len(sym)), "dq_h": dq, "dq_e": -dq}
    return sym, Y, lat, frames, ch


def total_energy(X, mol, alpha, Q):
    th = P.Thole(X, alpha, mol)
    F = th.charge_field(Q)[:, :, 0]
    mu = th.solve(F[:, :, None], tol=1e-10)[:, :, 0]
    d = np.linalg.norm(X[:, None] - X[None], axis=-1)
    inter = mol[:, None] != mol[None, :]
    ec = 0.5 * P.COUL * float((np.outer(Q, Q)[inter] / d[inter]).sum())
    return ec - 0.5 * P.COUL * float((mu * F).sum())


def test_brute_force():
    sym, Y, lat, frames, ch = system()
    pr = P.pair_energies(lat, frames, sym, Y, ch, 0, 11.0, 7.5)
    Xm, kk, ci = P.crystal_cluster(lat, frames, Y, 0, 11.0)
    M, nat, _ = Xm.shape
    X = Xm.reshape(-1, 3); mol = np.repeat(np.arange(M), nat)
    alpha = np.tile(P.atomic_polarizabilities(sym), M)
    for r in pr["rows"][:3]:
        j = r["partner"]
        Qh = np.zeros(M * nat); Qh[ci * nat:(ci + 1) * nat] = ch["dq_h"]
        Qe = np.zeros(M * nat); Qe[j * nat:(j + 1) * nat] = ch["dq_e"]
        ref = total_energy(X, mol, alpha, Qh + Qe) - total_energy(X, mol, alpha, Qh) - total_energy(X, mol, alpha, Qe)
        assert abs(ref - (r["bind_he"] - pr["tail_eV"])) < 2e-4, (ref, r["bind_he"])
        assert r["ind"] > 0 and r["bind"] > r["coul"]
    assert 1.0 < pr["eps_eff"] < 6.0
    assert abs(pr["tail_eV"] - (1 - 1 / pr["eps_LL"]) * P.COUL / 11.0) < 1e-12
    p2 = P.pair_energies(lat, frames, sym, Y, ch, 0, 15.0, 7.5)
    raw = abs(pr["rows"][0]["ind_R"] - p2["rows"][0]["ind_R"])
    cor = abs(pr["rows"][0]["ind"] - p2["rows"][0]["ind"])
    assert cor < 0.5 * raw, (raw, cor)
    assert all(pr["rows"][i]["d"] <= pr["rows"][i + 1]["d"] for i in range(len(pr["rows"]) - 1))


def test_no_polarizability():
    sym, Y, lat, frames, ch = system()
    tiny = {e: 1e-6 for e in set(sym)}
    pr = P.pair_energies(lat, frames, sym, Y, ch, 0, 9.0, 7.5, alpha_table=tiny)
    assert pr["tail_eV"] < 1e-4
    for r in pr["rows"]:
        assert abs(r["ind"]) < 1e-4
        assert abs(r["bind"] - r["coul"]) < 1e-4
    far = pr["rows"][-1]
    assert abs(far["coul"] / far["point"] - 1) < 0.1


def test_fit_screening():
    d = np.array([5.0, 6.0, 7.5, 9.0, 11.0])
    rows = [{"d": x, "bind": -P.COUL / (2.7 * x)} for x in d]
    f = P.fit_screening(rows)
    assert abs(f["eps_eff"] - 2.7) < 1e-9 and f["n_fit"] == 3


def test_cli():
    d = tempfile.mkdtemp()
    cif = os.path.join(ROOT, "examples", "pentacene.cif")
    for lang in ("en", "zh"):
        out = os.path.join(d, f"p_{lang}.csv")
        p = subprocess.run([sys.executable, "-m", "mobility_tool", "polar", "--cif", cif, "--pair-only", "--pair-r",
                            "11", "--pair-dmax", "6.5", "--out", out], cwd=ROOT, capture_output=True, text=True,
                           encoding="utf-8", env={**os.environ, "MOBILIS_LANG": lang, "PYTHONIOENCODING": "utf-8"},
                           timeout=900)
        assert p.returncode == 0, p.stderr
        assert ("ε_eff" in p.stdout)
        if lang == "zh":
            assert "电子–空穴对结合能" in p.stdout, p.stdout
        rows = list(csv.DictReader(open(os.path.join(d, f"p_{lang}_pairs.csv"), encoding="utf-8")))
        assert len(rows) >= 2 and all(float(r["E_bind_eV"]) < 0 for r in rows)
        assert os.path.exists(os.path.join(d, f"p_{lang}_pairs.png"))


def main():
    test_fit_screening(); test_no_polarizability(); test_brute_force(); test_cli()
    print("test_v125 ok")


if __name__ == "__main__":
    main()
