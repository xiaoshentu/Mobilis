"""Readers of other frequency files (v1.37.1): Gaussian freq output without formchk (archive entry, Linux "\\" and
Windows "|" separators, TD total energy) and ORCA .hess, against the fchk reader and in Pair / Emitter; multistate
yields that stay ≤ 1 when the rates span many decades."""
import os
import sys
import tempfile

import numpy as np

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, ROOT)
from mobility_tool.gaussian_io import BOHR2ANG, read_fchk_hessian  # noqa: E402
from mobility_tool.tvcf import Emitter, Pair, multistate_kinetics  # noqa: E402

DEMO = os.path.join(ROOT, "examples", "tvcf_demo")
Z = {"H": 1, "C": 6, "N": 7, "O": 8, "B": 5, "S": 16}


def write_log(path, st, sep="|", td=True):
    n3 = 3 * len(st["symbols"])
    tri = st["hessian"][np.tril_indices(n3)]
    geo = sep.join(f"{s},{x:.10f},{y:.10f},{z:.10f}" for s, (x, y, z) in zip(st["symbols"], st["coords"]))
    arch = (f"1{sep}1{sep}HOST{sep}Freq{sep}RB3LYP TD-FC{sep}6-31G(d){sep}X{sep}USER{sep}17-Nov-2026{sep}0{sep}{sep}#p freq"
            f"{sep}{sep}title{sep}{sep}0,1{sep}{geo}{sep}{sep}Version=EM64W-G16RevA.03{sep}HF=-1.0{sep}NImag=0{sep}{sep}"
            + ",".join(f"{v:.8f}" for v in tri) + f"{sep}{sep}{sep}@")
    lines = [" Entering Link 1"]
    lines += [f" Atom {k + 1:5d} has atomic number {Z[s]:2d} and mass {m:10.5f}"
              for k, (s, m) in enumerate(zip(st["symbols"], st["masses"]))]
    if td:
        lines.append(f" Total Energy, E(TD-HF/TD-DFT) =  {st['energy']:.8f}")
    else:
        lines.append(f" SCF Done:  E(RB3LYP) =  {st['energy']:.8f}     A.U. after    1 cycles")
    lines += [" " + arch[i:i + 70] for i in range(0, len(arch), 70)]
    lines.append(" Normal termination of Gaussian 16")
    open(path, "w", newline="\r\n").write("\n".join(lines) + "\n")


def write_hess(path, st):
    n3 = 3 * len(st["symbols"])
    L = ["", "$orca_hessian_file", "", "$act_energy", f"  {st['energy']:.12f}", "", "$hessian", str(n3)]
    for c0 in range(0, n3, 5):
        cols = list(range(c0, min(c0 + 5, n3)))
        L.append("            " + "".join(f"{c:>19d}" for c in cols))
        for r in range(n3):
            L.append(f"{r:6d}     " + "".join(f"{st['hessian'][r, c]:19.10E}" for c in cols))
    L += ["", "$atoms", str(len(st["symbols"]))]
    L += [f" {s:2s} {m:10.5f} {x / BOHR2ANG:18.12f} {y / BOHR2ANG:18.12f} {z / BOHR2ANG:18.12f}"
          for s, m, (x, y, z) in zip(st["symbols"], st["masses"], st["coords"])]
    L += ["", "$end"]
    open(path, "w").write("\n".join(L) + "\n")


def main():
    d = tempfile.mkdtemp()
    files = {}
    for name in ("s0", "s1", "t1"):
        fchk = os.path.join(DEMO, f"{name}.fchk")
        st = read_fchk_hessian(fchk)
        for kind, sep in (("win", "|"), ("lin", "\\")):
            p = os.path.join(d, f"{name}_{kind}.out")
            write_log(p, st, sep, td=name != "s0")
            r = read_fchk_hessian(p)
            assert r["symbols"] == st["symbols"] and np.allclose(r["coords"], st["coords"], atol=1e-9)
            assert np.allclose(r["hessian"], st["hessian"], atol=1e-7) and np.allclose(r["masses"], st["masses"])
            assert abs(r["energy"] - st["energy"]) < 1e-7
        h = os.path.join(d, f"{name}.hess")
        write_hess(h, st)
        r = read_fchk_hessian(h)
        assert r["symbols"] == st["symbols"] and np.allclose(r["coords"], st["coords"], atol=1e-8)
        assert np.allclose(r["hessian"], st["hessian"], rtol=1e-8, atol=1e-12) and abs(r["energy"] - st["energy"]) < 1e-9
        files[name] = (fchk, os.path.join(d, f"{name}_win.out"), h)
    # the same physics from the three file types
    ref = Pair.from_fchk(files["s1"][0], files["s0"][0])
    for k in (1, 2):
        p = Pair.from_fchk(files["s1"][k], files["s0"][k])
        assert np.allclose(p.w_i, ref.w_i, rtol=1e-6) and abs(p.lambda_f() - ref.lambda_f()) < 1e-6
        assert abs(p.dE_fchk - ref.dE_fchk) < 1e-6
    r0 = Emitter(*[files[n][0] for n in ("s0", "s1", "t1")], soc=0.5, fosc=0.3).rates(300.0)
    r1 = Emitter(*[files[n][1] for n in ("s0", "s1", "t1")], soc=0.5, fosc=0.3).rates(300.0)
    for key in ("k_r_S1", "k_ISC", "k_RISC"):
        assert abs(r1[key] / r0[key] - 1) < 1e-4, key
    # multistate yields: stiff rate matrix (1e11 next to 1e-1) — total from the linear solve, ≤ 1
    rates = {("S1", "T1"): 2e6, ("S1", "T2"): 6e6, ("T2", "T1"): 1e11, ("T1", "T2"): 1e-3, ("T2", "S1"): 0.15,
             ("T1", "S1"): 3e4, ("S1", "S0"): 1e8 + 1e3, ("T1", "S0"): 10.0}
    ms = multistate_kinetics(["S1", "T1", "T2"], rates, k_r=1e8)
    assert ms["PLQY_total"] <= 1 + 1e-9 and abs(ms["PLQY_prompt"] + ms["PLQY_delayed"] - ms["PLQY_total"]) < 1e-12
    kS = 1e8 + 1e3 + 2e6 + 6e6
    assert abs(ms["PLQY_prompt"] - 1e8 / kS) < 0.01
    print("[通过] Gaussian 输出 (归档段，| 与 \\ 分隔) 与 ORCA .hess 读取，与 fchk 结果一致；刚性速率矩阵下的 PLQY ≤ 1")


if __name__ == "__main__":
    main()
