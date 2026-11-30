"""Solid state (v1.34.0): Holstein aggregate spectra (J = 0 → monomer, H/J chains against the Clark–Spano ratio,
0–0 emission of H and J chains, dilution), crystal aggregate CLI, ONIOM cluster and UFF types, embedded Hessian
(molecule in a fixed environment) and frozen low-frequency modes."""
import json
import math
import os
import re
import subprocess
import sys
import tempfile

import numpy as np

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, ROOT)

# child processes: UTF-8 output and English messages unless a test asks for Chinese (Windows, GUI language)
os.environ["PYTHONIOENCODING"] = "utf-8"  # _WINENV
os.environ.setdefault("MOBILIS_LANG", "en")
from mobility_tool import aggregate as AG, oniom, tvcf  # noqa: E402
from mobility_tool.ceds import CEDS  # noqa: E402
from mobility_tool.crystal import find_molecules, read_cif  # noqa: E402

DEMO = os.path.join(ROOT, "examples", "tvcf_demo")
CIF = os.path.join(ROOT, "tests", "data", "pentacene_RT.cif")


def chain(N, J):
    M = np.zeros((N, N))
    for i in range(N):
        M[i, (i + 1) % N] = M[(i + 1) % N, i] = J
    return M


def test_holstein():
    E = np.linspace(2.3, 3.2, 5000)
    w0, S = 0.17, 1.0
    mono = AG.Aggregate(np.zeros((1, 1)), [1, 0, 0], 2.5, w0, S, 6).spectra(E, 0.01, 0.0)
    assert abs(mono["I00"] - math.exp(-S)) < 1e-9 and abs(mono["I0nu"][0] - S * math.exp(-S)) < 1e-9
    zero = AG.Aggregate(chain(8, 0.0), np.tile([1, 0, 0], (8, 1)), 2.5, w0, S, 6).spectra(E, 0.01, 0.0)
    assert np.abs(zero["absorption"] / zero["absorption"].max() - mono["absorption"] / mono["absorption"].max()).max() < 1e-9
    out = {}
    for J in (5.0, -5.0):
        r = AG.Aggregate(chain(24, J), np.tile([1, 0, 0], (24, 1)), 2.5, w0, S, 5).spectra(E, 0.01, 0.0)
        A = r["absorption"] / E
        a1 = A[(E > 2.44) & (E < 2.59)].sum()
        a2 = A[(E > 2.61) & (E < 2.75)].sum()
        x = 4 * abs(J) / 1000 / w0
        ref = ((1 - 0.24 * x) / (1 + 0.073 * x)) ** 2 if J > 0 else ((1 + 0.24 * x) / (1 - 0.073 * x)) ** 2
        assert abs(a1 / a2 / ref - 1) < 0.01, (J, a1 / a2, ref)
        out[J] = r
    assert out[5.0]["I00"] < 1e-12 * mono["I00"]                          # H chain: 0–0 emission forbidden at 0 K
    assert out[-5.0]["I00"] / mono["I00"] > 0.9 * 24                       # J chain: superradiant, N_coh ≈ N
    rng = np.random.default_rng(3)
    dil = AG.Aggregate(chain(60, -30.0), np.tile([1, 0, 0], (60, 1)), 2.5, w0, S, 5)
    occ = np.zeros(60, bool)
    occ[::7] = True                                                       # isolated emitters: no nearest neighbours
    r = dil.spectra(E, 0.01, 0.0, occupied=occ)
    assert abs(r["I00"] / mono["I00"] - 1) < 1e-9 and r["n_sites"] == occ.sum()
    print("Holstein OPA: J = 0 → monomer; H/J chains match Clark–Spano A1/A2 within 1%; H: no 0–0 emission, "
          f"J: N_coh = {out[-5.0]['I00'] / mono['I00']:.1f} (N = 24); isolated emitters → monomer")


def test_aggregate_cli(d):
    out = os.path.join(d, "agg.json")
    r = subprocess.run([sys.executable, "-m", "mobility_tool", "aggregate", "--cif", CIF, "--supercell", "3,3,2",
                        "--conc", "1,0.1", "--realizations", "3", "--out", out], cwd=ROOT, capture_output=True,
                       text=True, encoding="utf-8", errors="replace", timeout=900, env=dict(os.environ, MOBILIS_LANG="zh"))
    assert r.returncode == 0, r.stderr[-2000:]
    js = json.load(open(out))
    full, dil = js["results"]
    assert len(js["davydov_meV"]) == 2 and abs(js["davydov_meV"][1] - js["davydov_meV"][0]) > 1
    # dilution moves the 0–0/0–1 ratio and the coherence number back towards the monomer
    rm = js["monomer"]["I00_I01"]
    assert abs(dil["I00_I01"] - rm) < abs(full["I00_I01"] - rm) and os.path.exists(out[:-5] + ".png")
    print(f"aggregate CLI (pentacene): Davydov {js['davydov_meV'][1] - js['davydov_meV'][0]:.0f} meV; I00/I01 "
          f"{full['I00_I01']:.2f} (c = 1) → {dil['I00_I01']:.2f} (c = 0.1), monomer {rm:.2f}")


def test_oniom(d):
    crys = read_cif(CIF)
    ce = CEDS(crys, find_molecules(crys))
    cl = oniom.build_cluster(ce, 5.0)
    X0 = cl[0][1]
    ax, c = ce.frames[0]
    assert np.abs(X0 - (np.asarray(c) + np.asarray(ce.Y) @ np.asarray(ax).T)).max() < 1e-9
    cent = np.array([X.mean(0) for _, X in cl])
    dd = np.linalg.norm(cent[:, None] - cent[None], axis=-1) + np.eye(len(cl)) * 99
    assert dd.min() > 3.0 and len(cl) > 8                                  # distinct whole molecules
    t = oniom.uff_types(*cl[0])
    assert set(t) == {"C_R", "H_"}
    s_sym = ["C", "S", "O", "O", "C", "H", "H", "H", "H", "H", "H"]
    s_x = np.array([[0, 0, 0], [1.78, 0, 0], [2.2, 1.4, 0], [2.2, -0.7, 1.2], [2.4, -0.7, -1.4], [-0.36, 1.0, 0],
                    [-0.36, -0.5, 0.87], [-0.36, -0.5, -0.87], [3.5, -0.7, -1.4], [2.0, -1.7, -1.4], [2.0, 0.0, -2.2]])
    ts = oniom.uff_types(s_sym, s_x)
    assert ts[1] == "S_3+6" and ts[2] == "O_2" and ts[0] == "C_3"
    qf = os.path.join(d, "q.chg")
    with open(qf, "w") as fh:
        for s, (x, y, z) in zip(ce.sym, ce.Y):
            fh.write(f"{s} {x:.4f} {y:.4f} {z:.4f} {(-0.12 if s == 'C' else 0.12):.4f}\n")
    q = oniom.read_charges(qf, len(ce.sym))
    gj = os.path.join(d, "c.gjf")
    info = oniom.write_gjf(gj, cl, charges=q)
    txt = open(gj).read()
    assert "embedcharge" in txt and info["n_qm"] == len(ce.sym) and info["embedding"] == "electrostatic"
    atom_lines = [l for l in txt.splitlines() if re.match(r"^ [A-Z][a-z]?-", l)]
    assert len(atom_lines) == info["n_atoms"] and atom_lines[0].endswith(" H") and atom_lines[-1].endswith(" L")
    assert sum(1 for l in atom_lines if " -1 " in l) == info["n_atoms"] - info["n_qm"]
    print(f"ONIOM: {info['n_mol']} molecules ({info['n_atoms']} atoms) within 5 Å, UFF types, embedding charges")


def tethered_fchk(src, dst, k_au):
    """Copy of a freq fchk with an isotropic tether k (hartree bohr⁻² per amu): Hessian + k·m on the diagonal."""
    lines = open(src).read().splitlines()
    i = next(n for n, l in enumerate(lines) if l.startswith("Cartesian Force Constants"))
    nval = int(lines[i].split()[-1])
    vals, j = [], i + 1
    while len(vals) < nval:
        vals += [float(v) for v in lines[j].split()]
        j += 1
    from mobility_tool.gaussian_io import read_fchk_hessian
    g = read_fchk_hessian(src)
    m = np.repeat(np.asarray(g["masses"]), 3)
    n3 = len(m)
    tri = np.array(vals)
    di = np.array([(r * (r + 1)) // 2 + r for r in range(n3)])
    tri[di] += k_au * m
    body = ["".join(f"{v:16.8E}" for v in tri[s:s + 5]) for s in range(0, nval, 5)]
    open(dst, "w").write("\n".join(lines[:i + 1] + body + lines[j:]) + "\n")


def test_embedded(d):
    f = {}
    for st in ("s0", "s1"):
        f[st] = os.path.join(d, st + "_cage.fchk")
        tethered_fchk(os.path.join(DEMO, st + ".fchk"), f[st], 2e-6)
    free = tvcf.Pair.from_fchk(os.path.join(DEMO, "s1.fchk"), os.path.join(DEMO, "s0.fchk"))
    nat = len(free.masses)
    emb = tvcf.Pair.from_fchk(f["s1"], f["s0"], atoms=range(nat))
    assert emb.n == 3 * nat and free.n == 3 * nat - 6 and emb.embedded
    hi_free, hi_emb = np.sort(free.w_i)[-10:], np.sort(emb.w_i)[-10:]
    assert np.abs(hi_emb / hi_free - 1).max() < 0.01
    assert abs(emb.lambda_f() / free.lambda_f() - 1) < 0.05, (emb.lambda_f(), free.lambda_f())
    e_free = tvcf.Emitter(os.path.join(DEMO, "s0.fchk"), os.path.join(DEMO, "s1.fchk"), os.path.join(DEMO, "t1.fchk"),
                          0.8, fosc=0.02)
    kr_free = e_free.rates(300.0)["k_r_S1"]
    fz = tvcf.Pair.from_fchk(os.path.join(DEMO, "s1.fchk"), os.path.join(DEMO, "s0.fchk"), freeze_below=800.0)
    low = free.w_f < 800 * tvcf.CM_EV
    assert np.all(fz.D[low] == 0) and np.allclose(fz.D[~low], free.D[~low]) and fz.lambda_f() <= free.lambda_f()
    print(f"embedded Hessian: {emb.n} modes (cage), high-frequency modes within 1%, λ {1000 * free.lambda_f():.1f} → "
          f"{1000 * emb.lambda_f():.1f} meV; freeze below 800 cm⁻¹: λ {1000 * fz.lambda_f():.1f} meV; k_r {kr_free:.2e}")


def main():
    d = tempfile.mkdtemp()
    test_holstein()
    test_aggregate_cli(d)
    test_oniom(d)
    test_embedded(d)
    print("test_v60 passed")


if __name__ == "__main__":
    main()
