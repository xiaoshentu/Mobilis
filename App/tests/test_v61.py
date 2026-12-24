"""Low-frequency modes (v1.34.0): curvilinear (internal-coordinate) displacements against the rectilinear artefact
for a large methyl torsion of a model ethane; mode diagnostics (leave-one-out) on the benzene model; CLI modes."""
import math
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
from mobility_tool import modediag, tvcf  # noqa: E402
from mobility_tool.decomposition import _q_values, build_internal_coords  # noqa: E402
from mobility_tool.gaussian_io import BOHR2ANG  # noqa: E402

DEMO = os.path.join(ROOT, "examples", "tvcf_demo")


def ethane(phi_deg):
    """Ethane with the second methyl rotated by phi (staggered at 60°)."""
    c1, c2 = np.array([0.0, 0, 0]), np.array([0.0, 0, 1.53])
    hs = []
    for k in range(3):
        a = math.radians(120 * k)
        hs.append(c1 + [1.02 * math.cos(a), 1.02 * math.sin(a), -0.36])
    for k in range(3):
        a = math.radians(120 * k + phi_deg)
        hs.append(c2 + [1.02 * math.cos(a), 1.02 * math.sin(a), 0.36])
    return ["C", "C"] + ["H"] * 6, np.array([c1, c2] + hs)


def model_hessian(sym, x_ang):
    """Numerical Hessian (hartree/bohr²) of bond + angle springs and a soft threefold torsion."""
    ic = build_internal_coords(sym, x_ang)
    q0 = _q_values(x_ang / BOHR2ANG, ic)
    nb, na = len(ic["bond"]), len(ic["angle"])

    def V(xb):
        q = _q_values(xb.reshape(-1, 3), ic)
        dq = q - q0
        e = 0.35 * (dq[:nb] ** 2).sum() + 0.08 * (dq[nb:nb + na] ** 2).sum()
        e += 0.0015 * (1 - np.cos(3 * (q[nb + na:] - q0[nb + na:]))).sum()
        return e
    x = (x_ang / BOHR2ANG).ravel()
    h = 1e-3
    n = x.size
    H = np.zeros((n, n))
    for i in range(n):
        for j in range(i, n):
            xpp, xpm, xmp, xmm = x.copy(), x.copy(), x.copy(), x.copy()
            xpp[i] += h; xpp[j] += h; xpm[i] += h; xpm[j] -= h; xmp[i] -= h; xmp[j] += h; xmm[i] -= h; xmm[j] -= h
            H[i, j] = H[j, i] = (V(xpp) - V(xpm) - V(xmp) + V(xmm)) / (4 * h * h)
    return H


def write_fchk(path, sym, x_ang, H, energy):
    z = {"H": 1, "C": 6}
    m = {"H": 1.00782504, "C": 12.0}
    n3 = 3 * len(sym)
    tri = H[np.tril_indices(n3)]

    def arr(key, typ, vals, fmt):
        out = [f"{key:<40s}   {typ}   N={len(vals):12d}"]
        per = 6 if typ == "I" else 5
        for s in range(0, len(vals), per):
            out.append("".join(fmt.format(v) for v in vals[s:s + per]))
        return out
    lines = ["model", "Freq      RB3LYP                                                      6-31G(d)",
             f"{'Number of atoms':<40s}   I     {len(sym):12d}", f"{'Total Energy':<40s}   R     {energy:22.15E}"]
    lines += arr("Atomic numbers", "I", [z[s] for s in sym], "{:12d}")
    lines += arr("Current cartesian coordinates", "R", list((x_ang / BOHR2ANG).ravel()), "{:16.8E}")
    lines += arr("Real atomic weights", "R", [m[s] for s in sym], "{:16.8E}")
    lines += arr("Cartesian Force Constants", "R", list(tri), "{:16.8E}")
    open(path, "w").write("\n".join(lines) + "\n")


def main():
    d = tempfile.mkdtemp()
    sa, xa = ethane(60.0)
    sb, xb = ethane(60.0 + 40.0)                       # methyl turned by 40°
    Ha, Hb = model_hessian(sa, xa), model_hessian(sb, xb)
    fa, fb = os.path.join(d, "a.fchk"), os.path.join(d, "b.fchk")
    write_fchk(fa, sa, xa, Ha, -79.0)
    write_fchk(fb, sb, xb, Hb, -78.9)
    cart = tvcf.Pair.from_fchk(fb, fa)
    curv = tvcf.Pair.from_fchk(fb, fa, curvilinear=True)
    lam_c = cart.huang_rhys_f() * cart.w_f
    lam_i = curv.huang_rhys_f() * curv.w_f
    k_t = int(np.argmin(cart.w_f))                     # torsion: the softest mode
    share_c, share_i = lam_c[k_t] / lam_c.sum(), lam_i[k_t] / lam_i.sum()
    assert share_i > 0.98 and share_c < share_i and lam_c.sum() > 1.2 * lam_i.sum(), (share_c, share_i,
                                                                                      lam_c.sum(), lam_i.sum())
    # small distortion: both give the same displacement
    sc, xc = ethane(60.0 + 2.0)
    write_fchk(os.path.join(d, "c.fchk"), sc, xc, model_hessian(sc, xc), -78.99)
    p1 = tvcf.Pair.from_fchk(os.path.join(d, "c.fchk"), fa)
    p2 = tvcf.Pair.from_fchk(os.path.join(d, "c.fchk"), fa, curvilinear=True)
    assert abs(p1.lambda_f() / p2.lambda_f() - 1) < 0.01
    print(f"40° methyl torsion: λ Cartesian {1000 * lam_c.sum():.1f} meV ({100 * share_c:.0f}% in the torsion), "
          f"curvilinear {1000 * lam_i.sum():.1f} meV ({100 * share_i:.0f}%); 2° torsion: equal within 1%")
    # mode diagnostics on the benzene model
    p = tvcf.Pair.from_fchk(os.path.join(DEMO, "s1.fchk"), os.path.join(DEMO, "s0.fchk"))
    nac = p.project_cartesian(np.loadtxt(os.path.join(DEMO, "nac.txt")))
    r = modediag.diagnose(p, 300.0, p.dE_fchk, nac, top=4)
    assert len(r["modes"]) == p.n and r["leave_one_out"] and all(m["rate_without"] > 0 for m in r["leave_one_out"])
    k = r["leave_one_out"][0]
    assert k["ratio"] < 0.9                            # the main promoting mode
    env = dict(os.environ, MOBILIS_LANG="zh")
    q = subprocess.run([sys.executable, "-m", "mobility_tool", "modes", "--initial", fb, "--final", fa, "--top", "3"],
                       cwd=ROOT, capture_output=True, text=True, encoding="utf-8", errors="replace", timeout=600, env=env)
    assert q.returncode == 0, q.stderr[-2000:]
    q = subprocess.run([sys.executable, "-m", "mobility_tool", "tadf", "--s0", os.path.join(DEMO, "s0.fchk"),
                        "--s1", os.path.join(DEMO, "s1.fchk"), "--t1", os.path.join(DEMO, "t1.fchk"), "--fosc", "0.02",
                        "--soc", "0.8", "--curvilinear", "--freeze-below", "300", "--temps", "300"],
                       cwd=ROOT, capture_output=True, text=True, encoding="utf-8", errors="replace", timeout=600, env=env)
    assert q.returncode == 0, q.stderr[-2000:]
    print(f"modes: leave-one-out finds mode {k['mode']} ({k['freq_cm']:.0f} cm⁻¹, k_IC × {k['ratio']:.2f}); "
          "CLI modes, tadf --curvilinear --freeze-below")
    print("test_v61 passed")


if __name__ == "__main__":
    main()
