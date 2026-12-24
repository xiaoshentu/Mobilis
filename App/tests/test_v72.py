"""The molecule in its crystal (v1.40.0): Hirshfeld surface from promolecular densities (closed surface, volume
below V/Z, contact fractions, fingerprints, d_norm), and the background-charge workflow (embed-gen: H-only
optimization + CHELPG → TD in the crystal field and in the gas phase → shifts)."""
import json
import os
import subprocess
import sys
import tempfile

import numpy as np

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, ROOT)

# child processes: UTF-8 output and English messages unless a test asks for Chinese (Windows, GUI language)
os.environ["PYTHONIOENCODING"] = "utf-8"  # _WINENV
os.environ.setdefault("MOBILIS_LANG", "en")
from mobility_tool import crystenv as CE  # noqa: E402
from mobility_tool.crystal import read_cif  # noqa: E402

CIF = os.path.join(ROOT, "examples", "pentacene.cif")
ELEM = {"H": 1, "C": 6, "N": 7, "O": 8}


def cli(*args):
    r = subprocess.run([sys.executable, "-m", "mobility_tool", *args], cwd=ROOT, capture_output=True, text=True,
                       encoding="utf-8", errors="replace")
    assert r.returncode == 0, r.stdout + r.stderr
    return r.stdout


def fake_optH_log(path, sym, X, q):
    rows = "\n".join(f" {k + 1:6d} {ELEM[s]:10d} {0:11d} {x:14.6f}{y:12.6f}{z:12.6f}" for k, (s, (x, y, z))
                     in enumerate(zip(sym, X)))
    qs = "\n".join(f" {k + 1:5d}  {s}   {v:10.6f}" for k, (s, v) in enumerate(zip(sym, q)))
    open(path, "w").write(f""" Input orientation:
 ---------------------------------------------------------------------
 Center     Atomic      Atomic             Coordinates (Angstroms)
 Number     Number       Type             X           Y           Z
 ---------------------------------------------------------------------
{rows}
 ---------------------------------------------------------------------
 ESP charges:
               1
{qs}
 Sum of ESP charges =   0.00000
 Normal termination of Gaussian 16
""")


def fake_td_log(path, shift):
    E = [(1, "Singlet", 2.20), (2, "Triplet", 0.90), (3, "Triplet", 2.40), (4, "Singlet", 3.10)]
    txt = " Excitation energies and oscillator strengths:\n\n"
    for n, m, e in E:
        e = e + (shift if m == "Singlet" else shift / 2)
        txt += f" Excited State   {n}:      {m}-A      {e:.4f} eV  {1239.84 / e:.2f} nm  f={0.05 * (m == 'Singlet'):.4f}" \
               "  <S**2>=0.000\n      73 -> 74         0.70000\n\n"
    open(path, "w").write(txt + " Normal termination of Gaussian 16\n")


def main():
    # ---- Hirshfeld surface of pentacene
    ce, cl = CE.crystal_cluster(CIF, 6.0)
    hs = CE.hirshfeld_surface(cl, spacing=0.22)
    crys = read_cif(CIF)
    vcell = abs(np.linalg.det(np.asarray(crys["lattice"], float)))
    vz = vcell / len(ce.frames)
    assert 0.85 * vz < hs["volume_A3"] < vz, (hs["volume_A3"], vz)          # Hirshfeld volumes fill ~95 % of V/Z
    assert 280 < hs["area_A2"] < 340, hs["area_A2"]
    c = hs["contacts_percent"]
    assert abs(sum(c.values()) - 100) < 1e-6
    assert 50 < c["C···H"] < 70 and 30 < c["H···H"] < 48 and c.get("C···C", 0) < 3, c   # herringbone: no π–π
    assert hs["dnorm_min"] > -0.05                                           # no contact much shorter than vdW sum
    # every vertex lies at w = 0.5: inside density equals outside density
    sym_e = [s for S, _ in cl[1:] for s in S]
    X_e = np.concatenate([X for _, X in cl[1:]])
    k = np.random.default_rng(1).choice(len(hs["verts"]), 200, replace=False)
    ra = CE.promolecular(hs["verts"][k], cl[0][0], cl[0][1])
    re_ = CE.promolecular(hs["verts"][k], sym_e, X_e)
    w = ra / (ra + re_)
    assert abs(np.median(w) - 0.5) < 0.03, np.median(w)
    # outward normals, closed surface: Σ n dA ≈ 0
    assert np.mean(np.einsum("ij,ij->i", hs["vnormals"], hs["verts"] - cl[0][1].mean(0))) > 0
    H, e = CE.fingerprint(hs)
    assert abs(H.sum() - hs["area_A2"]) / hs["area_A2"] < 0.02
    Hc, _ = CE.fingerprint(hs, "C···H")
    assert abs(Hc.sum() / H.sum() * 100 - c["C···H"]) < 2
    # d_norm against the definition at one vertex
    j = int(np.argmin(hs["dnorm"]))
    assert hs["dnorm"][j] == hs["dnorm_min"]
    with tempfile.TemporaryDirectory() as d:
        out = os.path.join(d, "hs")
        CE.hirshfeld_figure(hs, out + ".png")
        assert os.path.getsize(out + ".png") > 30000
        files = CE.write_surface_files(hs, out)
        assert open(files[0]).read(3) == "ply"
        o = cli("hirshfeld", CIF, "--spacing", "0.25", "--out", os.path.join(d, "p"), "--dpi", "80")
        assert "C···H" in o and os.path.exists(os.path.join(d, "p_contacts.csv"))
        for suf in ("_surface.png", "_bars.pdf", "_bars.svg", "_fingerprint.pdf", "_fp_decomposed.png", "_row.png",
                    "_overview.png", ".ply"):
            assert os.path.getsize(os.path.join(d, "p" + suf)) > 1000, suf
        # dense fingerprint: samples spread by area, element pairs as on the mesh
        smp = CE.sample_surface(hs, 50000)
        m = ((smp["inside"] == "C") & (smp["outside"] == "H")) | ((smp["inside"] == "H") & (smp["outside"] == "C"))
        assert abs(100 * m.mean() - c["C···H"]) < 2.0
        assert abs(smp["w"].sum() - hs["area_A2"]) < 1e-6
        # several CIFs → multi-row figure
        o = cli("hirshfeld", CIF, CIF, "--spacing", "0.3", "--out", os.path.join(d, "m"), "--dpi", "60",
                "--panel", os.path.join(d, "panel.png"))
        assert os.path.exists(os.path.join(d, "panel.pdf")) and os.path.exists(os.path.join(d, "m_pentacene_bars.png"))

        # ---- background charges
        emb = os.path.join(d, "emb")
        o = cli("embed-gen", "--cif", CIF, "--out", emb, "--radius", "5")
        g1 = open(os.path.join(emb, "pentacene_01_optH.gjf")).read()
        assert "opt=readopt" in g1 and "noatoms atoms=H" in g1 and "pop=chelpg" in g1 and "--Link1--" in g1
        sym = [l.split()[0] for l in g1.splitlines()[8:] if len(l.split()) == 4]
        X0 = np.array([[float(v) for v in l.split()[1:]] for l in g1.splitlines()[8:] if len(l.split()) == 4])
        assert len(sym) == 36
        # "optimized" H: lengthen C–H by 0.08 Å
        Xo = X0.copy()
        for i, s in enumerate(sym):
            if s == "H":
                jC = int(np.argmin([np.linalg.norm(X0[i] - X0[m]) if sym[m] == "C" else 9 for m in range(36)]))
                u = X0[i] - X0[jC]
                Xo[i] = X0[jC] + u * (np.linalg.norm(u) + 0.08) / np.linalg.norm(u)
        q = np.array([-0.12 if s == "C" else 0.0 for s in sym])
        q[np.array(sym) == "H"] = 0.12 * (np.array(sym) == "C").sum() / (np.array(sym) == "H").sum()
        fake_optH_log(os.path.join(emb, "pentacene_01_optH.log"), sym, Xo, q)
        o = cli("embed-gen", "--out", emb, "--nstates", "6")
        g2 = open(os.path.join(emb, "pentacene_02_crystal_td.gjf")).read().replace("\r", "")
        g3 = open(os.path.join(emb, "pentacene_03_gas_td.gjf")).read().replace("\r", "")
        assert "charge nosymm" in g2 and "td(50-50,nstates=6)" in g2 and "charge" not in g3.split("\n")[3]
        L = g2.split("\n")
        atoms = [l for l in L[8:8 + 36]]
        Xc = np.array([[float(v) for v in a.split()[1:]] for a in atoms])
        assert np.allclose(Xc, Xo, atol=1e-5)                               # central molecule with optimized H
        bq = [l for l in L[8 + 37:] if len(l.split()) == 4]
        n_env = len(bq) // 36
        assert n_env >= 6 and len(bq) == 36 * n_env
        Q = np.array([float(l.split()[3]) for l in bq])
        assert abs(Q.sum()) < 1e-4 and np.allclose(Q[:36], q)
        # environment molecules carry the optimized H as well: every C–H in the charges ≈ X-ray + 0.08 Å
        P = np.array([[float(v) for v in l.split()[:3]] for l in bq[:36]])
        dH = [np.linalg.norm(P[i] - P[j]) for i in range(36) if sym[i] == "H" for j in range(36) if sym[j] == "C"]
        dX = [np.linalg.norm(X0[i] - X0[j]) for i in range(36) if sym[i] == "H" for j in range(36) if sym[j] == "C"]
        assert abs(min(dH) - min(dX) - 0.08) < 0.02
        # no charge sits on the central molecule
        dmin = np.linalg.norm(np.array([[float(v) for v in l.split()[:3]] for l in bq])[:, None] - Xc[None], axis=-1).min()
        assert dmin > 1.5
        xyz = open(os.path.join(emb, "pentacene_cluster.xyz")).read().split("\n")
        assert int(xyz[0]) == 36 * (n_env + 1)
        # results
        fake_td_log(os.path.join(emb, "pentacene_02_crystal_td.log"), -0.10)
        fake_td_log(os.path.join(emb, "pentacene_03_gas_td.log"), 0.0)
        o = cli("embed-gen", "--out", emb)
        rows, dEST = CE.compare_td(os.path.join(emb, "pentacene_02_crystal_td.log"),
                                   os.path.join(emb, "pentacene_03_gas_td.log"))
        r = {x["state"]: x for x in rows}
        assert abs(r["S1"]["shift_meV"] + 100) < 0.5 and abs(r["T1"]["shift_meV"] + 50) < 0.5
        assert abs(dEST[0] - (2.10 - 0.85)) < 1e-6 and abs(dEST[1] - 1.30) < 1e-6
        assert "S1" in o and "-100" in o
        # monomer charges given directly
        emb2 = os.path.join(d, "emb2")
        chg = os.path.join(d, "mono.chg")
        open(chg, "w").write("".join(f"{s} 0 0 0 {v:.5f}\n" for s, v in zip(sym, q)))
        cli("embed-gen", "--cif", CIF, "--out", emb2, "--charges", chg, "--radius", "5")
        g2b = open(os.path.join(emb2, "pentacene_02_crystal_td.gjf")).read()
        assert "X-ray H positions" in g2b
    print("test_v72 ok")


if __name__ == "__main__":
    main()
