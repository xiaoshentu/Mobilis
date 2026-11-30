"""v1.55.0: reopt-gen (re-optimization input displaced along imaginary modes; symmetric saddle → nosymm, flat mode)
and the symmetry check of batch1-gen (symmetric start structure → nosymm)."""
import os
import subprocess
import sys
import tempfile

import numpy as np

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, ROOT)
from mobility_tool import reopt as RO  # noqa: E402

# H2O2-like, C2 axis along z
SYM = ["O", "O", "H", "H"]
X = np.array([[0.0, 0.70, 0.0], [0.0, -0.70, 0.0], [0.80, 0.90, 0.45], [-0.80, -0.90, 0.45]])
Z = {"O": 8, "H": 1}


def fake_log(path, freqs, syms, pg, crlf=False, plat="ES64L"):
    """Minimal Gaussian opt+freq output: echo, charge, orientation, point group, three-mode frequency blocks."""
    n = len(SYM)
    L = [f" Gaussian 16:  {plat}-G16RevC.01  3-Jul-2019", " %chk=MOL_03_T1_optfreq.chk", " %nprocshared=32",
         " %mem=40GB", " " + "-" * 70, " #p opt=(maxcycles=300) freq td(triplets,nstates=5,root=1) wb97xd/6-31g",
         " (d) geom=check", " " + "-" * 70, " Symbolic Z-matrix:", " Charge =  0 Multiplicity = 1",
         "                         Standard orientation:", " " + "-" * 69,
         " Center     Atomic      Atomic             Coordinates (Angstroms)",
         " Number     Number       Type             X           Y           Z", " " + "-" * 69]
    L += [f" {i + 1:6d} {Z[s]:10d} {0:11d} {x:15.6f}{y:12.6f}{z:12.6f}" for i, (s, (x, y, z)) in enumerate(zip(SYM, X))]
    L += [" " + "-" * 69, f" Full point group                 {pg}      NOp   2", " Harmonic frequencies (cm**-1)"]
    rng = np.random.default_rng(1)
    modes = [rng.normal(size=(n, 3)) for _ in freqs]
    modes[0] = np.array([[0, 0, 0.3], [0, 0, -0.3], [0.1, 0, 0.5], [-0.1, 0, -0.5]])
    for b in range(0, len(freqs), 3):
        idx = list(range(b, min(b + 3, len(freqs))))
        L.append("".join(f"{i + 1:23d}" for i in idx))
        L.append("".join(f"{syms[i]:>23s}" for i in idx))
        L.append(" Frequencies --" + "".join(f"{freqs[i]:23.4f}" for i in idx))
        L.append(" Red. masses --" + "".join(f"{1.0:23.4f}" for i in idx))
        L.append("  Atom  AN      X      Y      Z" * len(idx))
        for a in range(n):
            L.append(f"{a + 1:6d}{Z[SYM[a]]:4d}" + "".join("  " + "".join(f"{v:7.2f}" for v in modes[i][a]) for i in idx))
    L += [" Normal termination of Gaussian 16 at x."] * 2
    with open(path, "w", newline="\r\n" if crlf else "\n") as fh:
        fh.write("\n".join(L) + "\n")
    return modes[0]


def main():
    with tempfile.TemporaryDirectory() as d:
        # symmetric saddle: C2, imaginary B mode → nosymm, readfc, tight, wrapped route joined, geom=check removed
        p = os.path.join(d, "MOL_03_T1_optfreq.log")
        m0 = fake_log(p, [-50.0, 120.0, 300.0, 900.0, 1500.0, 3600.0], ["B", "A", "A", "B", "A", "A"], "C2", crlf=True,
                      plat="EM64W")
        f, rep = RO.write_reopt(p)
        assert rep["kind"] == "symmetric saddle" and os.path.basename(f) == "MOL_03b_T1_reopt.gjf"
        txt = open(f, "rb").read().decode()
        assert "\r\n" in txt                                             # Windows output → CRLF
        route = [l for l in txt.splitlines() if l.startswith("#")][0]
        assert route == "#p opt=(readfc,tight,maxcycles=300) freq td(triplets,nstates=5,root=1) wb97xd/6-31g(d) nosymm"
        assert "%oldchk=MOL_03_T1_optfreq.chk" in txt and "%chk=MOL_03b_T1_reopt.chk" in txt and "\n0 1\n" in txt.replace("\r", "")
        Y = np.array([[float(v) for v in l.split()[1:]] for l in txt.replace("\r", "").splitlines()
                      if len(l.split()) == 4 and l.split()[0] in ("O", "H")])
        D = Y - X
        assert abs(np.linalg.norm(D, axis=1).max() - 0.10) < 1e-6
        u = m0 / np.linalg.norm(m0, axis=1).max() * 0.10
        assert np.allclose(D, u, atol=1e-6)                              # along the imaginary mode
        # flat mode: C1, imaginary A mode → no nosymm; calcfc → no %oldchk; LF on Linux
        p2 = os.path.join(d, "MOL_02_S1_optfreq.log")
        fake_log(p2, [-30.0, 120.0, 300.0], ["A", "A", "A"], "C1")
        f2, rep2 = RO.write_reopt(p2, fc="calcfc", mem="40GB")
        t2 = open(f2, "rb").read().decode()
        assert rep2["kind"] == "flat mode" and "nosymm" not in t2 and "%oldchk" not in t2 and "calcfc" in t2
        assert "\r\n" not in t2 and "%mem=40GB" in t2
        # minimum: nothing written
        p3 = os.path.join(d, "MOL_01_S0_optfreq.log")
        fake_log(p3, [20.0, 120.0, 300.0], ["A", "A", "A"], "C1")
        assert RO.write_reopt(p3)[0] is None
        # command line
        r = subprocess.run([sys.executable, "-m", "mobility_tool", "reopt-gen", p, p3, "--outdir", os.path.join(d, "new")],
                           cwd=ROOT, capture_output=True, text=True, encoding="utf-8", errors="replace")
        assert r.returncode == 0 and os.path.exists(os.path.join(d, "new", "MOL_03b_T1_reopt.gjf")), r.stdout + r.stderr
        # symmetry of a start structure
        assert "C2(1)" in RO.symmetry_elements(SYM, X) or any(o.startswith("C2") for o in RO.symmetry_elements(SYM, X))
        rng = np.random.default_rng(3)
        assert RO.symmetry_elements(SYM, X + rng.normal(scale=0.2, size=X.shape)) == []
        C2H4 = (["C", "C", "H", "H", "H", "H"],
                [[0, 0, 0.67], [0, 0, -0.67], [0, 0.92, 1.24], [0, -0.92, 1.24], [0, 0.92, -1.24], [0, -0.92, -1.24]])
        assert "i" in RO.symmetry_elements(*C2H4)
        # batch1-gen: symmetric start → nosymm in every route (unless --keep-symmetry)
        xyz = os.path.join(d, "et.xyz")
        with open(xyz, "w") as fh:
            fh.write("6\n\n" + "".join(f"{s} {a} {b} {c}\n" for s, (a, b, c) in zip(*C2H4)))
        r = subprocess.run([sys.executable, "-m", "mobility_tool", "batch1-gen", xyz, "--name", "ET", "--outdir", d,
                            "--states", "S0,CATION"], cwd=ROOT, capture_output=True, text=True, encoding="utf-8",
                           errors="replace")
        assert r.returncode == 0, r.stderr
        for t in ("01_S0_optfreq", "04_cation_optfreq"):
            assert "nosymm" in open(os.path.join(d, "ET", f"ET_{t}.gjf")).read()
        subprocess.run([sys.executable, "-m", "mobility_tool", "batch1-gen", xyz, "--name", "ET2", "--outdir", d,
                        "--states", "S0", "--keep-symmetry"], cwd=ROOT, capture_output=True)
        assert "nosymm" not in open(os.path.join(d, "ET2", "ET2_01_S0_optfreq.gjf")).read()
    print("test_v92 ok")


if __name__ == "__main__":
    main()
