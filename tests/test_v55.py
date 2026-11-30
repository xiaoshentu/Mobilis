"""External MD trajectories as CEDS thermal sampling (v1.32.0, exttraj.py).

A rigid-body MD of pentacene is written out as if it came from another program: the whole system rotated and
shifted, atoms wrapped into the box one by one, molecules and the atoms inside every molecule in random order, and a
four-carbon side chain attached to every molecule that the reference monomer does not have. The pair coordinates
recovered from the GRO, PDB and LAMMPS files must equal those of the rigid-body MD (to the precision of each format);
constant-pressure box fluctuations must drop out; atomic noise must show up as core deformation; md_couplings, TLT,
frame-resolved TLT and the lattice-stability check run on the result; the `ceds traj` command runs end to end."""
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
from mobility_tool import exttraj  # noqa: E402
from mobility_tool.ceds import CEDS, OPS  # noqa: E402
from mobility_tool.crystal import find_molecules, read_cif  # noqa: E402
from mobility_tool.rigidmd import RigidCrystalMD, analyze_frames, md_pair_params, run_temperature  # noqa: E402

CIF = os.path.join(ROOT, "tests", "data", "pentacene_RT.cif")


class FakeSurface:
    """Smooth analytic V(q), fast; same interface as the CEDS surfaces."""
    source, frozen = "fake", []

    def __init__(self, v0, q0):
        self.v0, self.q0 = v0, np.asarray(q0, float)

    def __call__(self, Q, carrier):
        d = np.atleast_2d(Q) - self.q0
        s = 1.0 if carrier == "hole" else 0.8
        return s * self.v0 * np.exp(-d[:, 0] / 0.45) * np.cos(0.9 * d[:, 1]) * np.cos(0.7 * d[:, 2]) \
            * np.cos(np.radians(d[:, 3] + 2 * d[:, 5]))

    def coverage(self, Q):
        return 1.0

    def describe(self):
        return "analytic test surface"


def setup():
    crys = read_cif(CIF)
    ce = CEDS(crys, find_molecules(crys), cutoff=4.0)
    surf = {p["gid"]: FakeSurface(60.0 if p["r_centroid"] < 5.5 else 35.0, p["q0"])
            for p in ce.pairs if p["r_centroid"] < 7.0}
    return ce, surf


def write_like_other_program(md, fr, d, rng, noise=0.0, npt=0.0):
    """GRO, PDB and LAMMPS files of the rigid-body frames, scrambled; returns the paths."""
    nat = len(md.sym)
    names = []
    cnt = {}
    for e in md.sym:
        cnt[e] = cnt.get(e, 0) + 1
        names.append(f"{e}{cnt[e]}")
    R = np.linalg.qr(rng.normal(size=(3, 3)))[0]
    R *= np.sign(np.linalg.det(R))
    shift = rng.normal(size=3) * 3
    mol_order = rng.permutation(md.N)
    atom_orders = [rng.permutation(nat) for _ in range(md.N)]
    gro, pdb, lmp = [], [], []
    for f in range(len(fr["c"])):
        X = md.atoms(fr["c"][f], fr["Q"][f])                      # (N, nat, 3), crystal frame
        if noise:
            X = X + rng.normal(scale=noise, size=X.shape)
        s = 1.0 + (rng.normal(scale=npt) if npt else 0.0)
        box = md.box * s
        X = X * s
        # side chain: four carbons pointing outwards from the outermost carbon of every molecule, moving at random
        hv = np.array([e == "C" for e in md.sym])
        cen = X[:, hv].mean(1)
        if f == 0:                                                 # chain fixed on one atom of every molecule
            far = np.argmax(np.linalg.norm(X[:, hv] - cen[:, None], axis=-1), axis=1)
        tip = X[:, hv][np.arange(md.N), far]
        u = (tip - cen) / np.linalg.norm(tip - cen, axis=1)[:, None]
        ch = tip[:, None, :] + (np.arange(1, 5)[None, :, None] * 1.5) * u[:, None, :] \
            + rng.normal(scale=0.3, size=(md.N, 4, 3))
        allX, allN, resid = [], [], []
        for r, n in enumerate(mol_order):
            xs = np.vstack([X[n][atom_orders[n]], ch[n]])
            allX.append(xs)
            allN += [names[a] for a in atom_orders[n]] + ["CT1", "CT2", "CT3", "CT4"]
            resid += [r + 1] * (nat + 4)
        Xall = np.vstack(allX) @ R + shift
        B = box @ R
        fa = (Xall - shift) @ np.linalg.inv(B)
        Xall = (fa - np.floor(fa)) @ B + shift                     # every atom wrapped into the box
        Xall = Xall - shift                                        # GRO / LAMMPS boxes start at the origin
        gro.append((Xall, B, allN, resid, f * 20.0 / 1000))
    paths = {}
    p = os.path.join(d, "traj.gro")
    with open(p, "w") as fh:
        for X, B, nm, rs, t in gro:
            fh.write(f"pentacene t= {t:.3f}\n{len(X):5d}\n")
            for a, (x, n, r) in enumerate(zip(X / 10, nm, rs)):
                fh.write(f"{r % 100000:5d}{'PEN':<5s}{n:>5s}{(a + 1) % 100000:5d}{x[0]:8.3f}{x[1]:8.3f}{x[2]:8.3f}\n")
            b = B / 10
            fh.write(" ".join(f"{v:10.5f}" for v in (b[0, 0], b[1, 1], b[2, 2], b[0, 1], b[0, 2], b[1, 0], b[1, 2],
                                                     b[2, 0], b[2, 1])) + "\n")
    paths["gro"] = p
    # LAMMPS needs a lower-triangular box: rotate into it
    p = os.path.join(d, "traj.lammpstrj")
    with open(p, "w") as fh:
        for k, (X, B, nm, rs, t) in enumerate(gro):
            Qb, Rb = np.linalg.qr(B.T)
            Sg = np.diag(np.sign(np.diag(Rb)))
            Qb, Rb = Qb @ Sg, Sg @ Rb
            L = Rb.T                                               # rows: a = (ax,0,0), b = (bx,by,0), c
            Xl = X @ Qb
            xlo = ylo = zlo = 0.0
            xy, xz, yz = L[1, 0], L[2, 0], L[2, 1]
            fh.write(f"ITEM: TIMESTEP\n{k * 20}\nITEM: NUMBER OF ATOMS\n{len(X)}\n")
            fh.write("ITEM: BOX BOUNDS xy xz yz pp pp pp\n")
            fh.write(f"{xlo + min(0, xy, xz, xy + xz)} {xlo + L[0, 0] + max(0, xy, xz, xy + xz)} {xy}\n")
            fh.write(f"{ylo + min(0, yz)} {ylo + L[1, 1] + max(0, yz)} {xz}\n{zlo} {zlo + L[2, 2]} {yz}\n")
            fh.write("ITEM: ATOMS id mol element x y z\n")
            perm = rng.permutation(len(X))                         # LAMMPS dumps are not sorted by id
            for a in perm:
                e = "C" if nm[a].startswith("CT") else nm[a].rstrip("0123456789")
                fh.write(f"{a + 1} {rs[a]} {e} {Xl[a, 0]:.10f} {Xl[a, 1]:.10f} {Xl[a, 2]:.10f}\n")
    paths["lammps"] = p
    p = os.path.join(d, "traj.pdb")

    def cell_params(B):
        a, b, c = np.linalg.norm(B, axis=1)
        ang = lambda u, v: np.degrees(np.arccos(np.dot(u, v) / np.linalg.norm(u) / np.linalg.norm(v)))  # noqa: E731
        return a, b, c, ang(B[1], B[2]), ang(B[0], B[2]), ang(B[0], B[1])
    with open(p, "w") as fh:
        for X, B, nm, rs, t in gro:
            a, b, c, al, be, ga = cell_params(B)
            fh.write(f"CRYST1{a:9.3f}{b:9.3f}{c:9.3f}{al:7.2f}{be:7.2f}{ga:7.2f} P 1           1\nMODEL\n")
            # PDB boxes are in the standard orientation: rotate the coordinates into it
            from mobility_tool.crystal import cell_matrix
            Bs = np.asarray(cell_matrix(a, b, c, al, be, ga), float)
            M = np.linalg.solve(B, Bs)
            Xs = X @ M
            for k, (x, n, r) in enumerate(zip(Xs, nm, rs)):
                e = "C" if n.startswith("CT") else n.rstrip("0123456789")
                fh.write(f"HETATM{k + 1:5d} {n:<4s} PEN A{r % 10000:4d}    {x[0]:8.3f}{x[1]:8.3f}{x[2]:8.3f}  1.00  0.00"
                         f"          {e:>2s}\n")
            fh.write("ENDMDL\n")
    paths["pdb"] = p
    return paths


def q_all(ce, md, fr):
    out = {}
    for p in ce.pairs:
        if p["r_centroid"] < 7.0:
            G = np.diag(OPS[p["g"]]).astype(float)
            out[p["gid"]] = md_pair_params(md, fr, p, G, recenter=False)[0]
    return out


def relabel(md, fr, ext):
    """Site labels of ext in md order. The origin of an external file is only known up to a lattice vector, so the
    labels can differ by one global cell shift (same crystal, same pairs)."""
    import itertools
    sc = np.array(md.sc)
    Q0, Qe = np.asarray(fr["Q"][0]), np.asarray(ext.frames["Q"][0])
    best = None
    for s in itertools.product(*[range(n) for n in sc]):
        perm = np.array([ext.index(tuple((np.array(cl) + s) % sc), k) for cl in md.cells for k in range(md.nk)])
        e = np.abs(Qe[perm] - Q0).max()
        if best is None or e < best[0]:
            best = (e, perm, s)
    _, perm, s = best
    cl = np.array([c for c in md.cells for _ in range(md.nk)])
    shift = (((cl + s) % sc) - cl) @ md.lat
    out = dict(ext.frames)
    out["Q"], out["c"] = ext.frames["Q"][:, perm], ext.frames["c"][:, perm] - shift[None]
    return out


def main():
    ce, surf = setup()
    md = RigidCrystalMD(ce.crys, ce.frames, (ce.sym, ce.Y), (4, 3, 2))
    fr = run_temperature(md, 300.0, dict(equil_ps=0.5, prod_ps=1.0, dt=5.0, every=4))
    print(f"rigid-body MD: {len(fr['c'])} frames, {md.N} molecules")
    core = exttraj.default_core(ce.sym, ce.Y)
    assert len(core) == 22 and all(ce.sym[i] == "C" for i in core)
    # core of a ring with an alkyl chain: the chain is excluded
    ring = [("C", np.cos(t) * 1.39, np.sin(t) * 1.39, 0.0) for t in np.arange(6) * np.pi / 3]
    chain = [("C", 1.39 + 1.5 * k, 0.0, 0.3 * (k % 2)) for k in range(1, 5)]
    syms = [a[0] for a in ring + chain]
    xyz = np.array([a[1:] for a in ring + chain])
    assert sorted(exttraj.default_core(syms, xyz)) == list(range(6))
    q_ref = q_all(ce, md, fr)
    rng = np.random.default_rng(4)
    with tempfile.TemporaryDirectory() as d:
        paths = write_like_other_program(md, fr, d, rng)
        for kind, tol in (("lammps", 1e-6), ("gro", 0.03), ("pdb", 0.01)):
            ext = exttraj.ExternalCrystalMD(ce, paths[kind])
            qe = q_all(ce, ext, relabel(md, fr, ext))
            dev = max(np.abs(qe[g][:, :3] - q_ref[g][:, :3]).max() for g in q_ref)
            dang = max(np.abs(((qe[g][:, 3:] - q_ref[g][:, 3:] + 180) % 360) - 180).max() for g in q_ref)
            print(f"  {kind:7s}: {ext.n_frames} frames, max |Δq| {dev:.2e} Å, {dang:.2e}°, "
                  f"core RMSD {ext.frames['core_rmsd'].mean():.3f} Å")
            assert ext.n_frames == len(fr["c"]) and dev < tol and dang < 50 * tol, (kind, dev, dang)
            if kind == "gro":
                assert abs(ext.frames["dt_frame_fs"] - 20.0) < 1e-6 and ext.dt_known
                assert ext.ueq_atomic < 0.2, ext.ueq_atomic
        print(exttraj.summary_text(ext))
        assert not ext.dt_known
        # constant pressure: per-frame isotropic box scaling drops out of the pair coordinates
        d2 = os.path.join(d, "npt")
        os.makedirs(d2)
        paths = write_like_other_program(md, fr, d2, np.random.default_rng(4), npt=0.004)
        ext = exttraj.ExternalCrystalMD(ce, paths["lammps"])
        qe = q_all(ce, ext, relabel(md, fr, ext))
        q_scaled = {g: q_ref[g] for g in q_ref}
        dev = max(np.abs(qe[g][:, :3] - q_scaled[g][:, :3] * 1.0).std() for g in q_ref)
        print(f"  NPT box fluctuation {100 * ext.box_rel_std:.2f}%: spread of Δq {dev:.2e} Å")
        assert ext.box_rel_std > 0.002 and dev < 0.02
        # atomic noise: core deformation reported, σ_V close to the rigid trajectory, same downstream analysis
        d3 = os.path.join(d, "noise")
        os.makedirs(d3)
        paths = write_like_other_program(md, fr, d3, np.random.default_rng(5), noise=0.04)
        ext = exttraj.ExternalCrystalMD(ce, paths["lammps"])
        r_rig = analyze_frames(ce, md, fr, surf, 300.0, n_real=4, static=False)
        r_ext = analyze_frames(ce, ext, ext.frames, surf, 300.0, n_real=4, static=False)
        cr = ext.frames["core_rmsd"].mean()
        print(f"  noise 0.04 Å: core RMSD {cr:.3f} Å; U_eq rigid {r_rig['U_eq']:.4f}, external {r_ext['U_eq']:.4f}")
        assert 0.05 < cr < 0.08                               # ≈ 0.04·√3·√(1 − 6/66)
        for g in surf:
            for c in ("hole", "electron"):
                a, b = r_rig["res"][g][c]["std"], r_ext["res"][g][c]["std"]
                assert abs(b / a - 1) < 0.05, (g, c, a, b)
        print(f"  μ_h rigid {r_rig['mu_hole']:.3g}, external {r_ext['mu_hole']:.3g}; "
              f"stability flags {r_ext['stability']['flags']}")
        assert abs(r_ext["mu_hole"] / r_rig["mu_hole"] - 1) < 0.08
        # command line: EHT surfaces, GRO with times, a few frames
        d4 = os.path.join(d, "cli")
        os.makedirs(d4)
        short = {k: v[:6] for k, v in fr.items() if k in ("c", "Q")}
        paths = write_like_other_program(md, short, d4, np.random.default_rng(6))
        out = os.path.join(d4, "ext.csv")
        r = subprocess.run([sys.executable, "-m", "mobility_tool", "ceds", "traj", "--cif", CIF, "--source", "eht",
                            "--traj", paths["gro"], "--temps", "300", "--out", out], cwd=ROOT, capture_output=True,
                           text=True, encoding="utf-8", errors="replace", timeout=1800)
        print(r.stdout[r.stdout.find("T = 300 K"):][:900])
        assert r.returncode == 0, r.stderr[-3000:]
        assert ("外部轨迹：6 帧" in r.stdout or "External trajectory: 6 frames" in r.stdout) and os.path.exists(out) and os.path.exists(out[:-4] + ".png")
        r = subprocess.run([sys.executable, "-m", "mobility_tool", "ceds", "traj", "--cif", CIF, "--source", "eht",
                            "--traj", paths["gro"] + "," + paths["pdb"], "--temps", "300"], cwd=ROOT,
                           capture_output=True, text=True, encoding="utf-8", errors="replace", timeout=600)
        assert r.returncode != 0 and ("一一对应" in r.stdout + r.stderr or "one to one" in r.stdout + r.stderr)
    print("test_v55 ok")


if __name__ == "__main__":
    main()
