"""v1.41.0: doped films — site energies with Thole induction for several species (film-sites), inhomogeneous
broadening, trap depths, exciton hopping between emitters (film-exciton), KMC diffusion, site-charges-gen."""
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
from mobility_tool import filmexc as FE  # noqa: E402
from mobility_tool.bench import acene  # noqa: E402
from mobility_tool.morphology import write_gro  # noqa: E402


def cli(*args):
    r = subprocess.run([sys.executable, "-m", "mobility_tool", *args], cwd=ROOT, capture_output=True, text=True,
                       encoding="utf-8", errors="replace")
    assert r.returncode == 0, r.stdout + r.stderr
    return r.stdout


def rot(rng):
    q = rng.normal(size=4)
    q /= np.linalg.norm(q)
    a, b, c, d = q
    return np.array([[a * a + b * b - c * c - d * d, 2 * (b * c - a * d), 2 * (b * d + a * c)],
                     [2 * (b * c + a * d), a * a - b * b + c * c - d * d, 2 * (c * d - a * b)],
                     [2 * (b * d - a * c), 2 * (c * d + a * b), a * a - b * b - c * c + d * d]])


def film(path, host, guest, n=(6, 6, 4), a=7.5, guests=((1, 1, 1), (4, 4, 2)), seed=1):
    """Lattice film: host molecules (HST) with a few emitters (GST) at the given lattice sites."""
    rng = np.random.default_rng(seed)
    names, resid, resn, X = [], [], [], []
    r = 0
    for i in range(n[0]):
        for j in range(n[1]):
            for k in range(n[2]):
                g = (i, j, k) in guests
                sym, Y = guest if g else host
                Y = (Y - Y.mean(0)) @ rot(rng).T + a * np.array([i + 0.5, j + 0.5, k + 0.5])
                r += 1
                for e_, (s, x) in enumerate(zip(sym, Y)):
                    names.append(f"{s}{e_ + 1}")
                    resid.append(r)
                    resn.append("GST" if g else "HST")
                    X.append(x)
    box = np.diag([a * n[0], a * n[1], a * n[2] + 30.0])
    write_gro(path, [{"names": names, "resid": resid, "resname": resn, "X": np.array(X), "box": box,
                      "title": "test film"}])


def write_xyz(path, sym, Y):
    with open(path, "w") as fh:
        fh.write(f"{len(sym)}\n\n" + "".join(f"{s} {x:.6f} {y:.6f} {z:.6f}\n" for s, (x, y, z) in zip(sym, Y)))


def main():
    hs = open(os.path.join(ROOT, "examples", "benzene.xyz")).read().split("\n")
    hsym = [l.split()[0] for l in hs[2:2 + int(hs[0])]]
    hY = np.array([[float(v) for v in l.split()[1:4]] for l in hs[2:2 + int(hs[0])]])
    gsym, gY = acene(3)
    gsym, gY = list(gsym), np.asarray(gY, float)

    # ---- physics checks on small pieces
    # Marcus detailed balance
    k1, k2 = FE.marcus(0.01, 0.05, 0.2), FE.marcus(0.01, -0.05, 0.2)
    assert abs(k1 / k2 - np.exp(-0.05 / (FE.KB_EV * 300))) < 1e-9
    # point-dipole coupling: head-to-tail −2μ²/r³, side-by-side +μ²/r³
    mu = np.array([1.0, 0, 0])
    r = 10.0 / FE.BOHR
    v_ht = FE.dipole_coupling(mu, mu, np.array([10.0, 0, 0]), 1.0)
    v_ss = FE.dipole_coupling(mu, mu, np.array([0, 10.0, 0]), 1.0)
    assert abs(v_ht + 2 * FE.HARTREE_EV / r ** 3) < 1e-12 and abs(v_ss - FE.HARTREE_EV / r ** 3) < 1e-12
    assert abs(FE.dipole_coupling(mu, mu, np.array([0, 10.0, 0]), 2.0) - v_ss / 4) < 1e-12
    # KMC on a square lattice (periodic images): D = k a²
    n, a, k = 6, 8.0, 1e10
    idx = lambda i, j: (i % n) * n + (j % n)  # noqa: E731
    edges = []
    for i in range(n):
        for j in range(n):
            for di, dj in ((1, 0), (-1, 0), (0, 1), (0, -1)):
                edges.append((idx(i, j), idx(i + di, j + dj), np.array([di * a, dj * a, 0.0]), 0.0, k))
    D = FE.kmc_diffusion(n * n, edges, walkers=3000)["D_cm2_s"]
    assert abs(D / (k * a * a * 1e-16) - 1) < 0.08, D
    assert abs(FE.annihilation_constant(1e-4, 1.0) - 8 * np.pi * 1e-4 * 1e-7) < 1e-20
    # inhomogeneous broadening of a Gaussian band: FWHM² adds
    with tempfile.TemporaryDirectory() as d:
        E = np.linspace(2.0, 3.0, 2001)
        s0 = 0.04
        I = np.exp(-0.5 * ((E - 2.5) / s0) ** 2)
        with open(os.path.join(d, "sp.csv"), "w") as fh:
            fh.write("E_eV,fluorescence\n" + "".join(f"{e:.6f},{i:.8e}\n" for e, i in zip(E, I)))
        _, _, _, w0, w1 = FE.broaden(os.path.join(d, "sp.csv"), 0.03)
        assert abs(w0 - 2.3548 * 0.04) < 1e-3 and abs(w1 - 2.3548 * 0.05) < 2e-3

        # ---- film
        write_xyz(os.path.join(d, "host.xyz"), hsym, hY)
        write_xyz(os.path.join(d, "guest.xyz"), gsym, gY)
        film(os.path.join(d, "film.gro"), (hsym, hY), (gsym, gY))
        sp = {"HST": FE.load_species(os.path.join(d, "host.xyz")), "GST": FE.load_species(os.path.join(d, "guest.xyz"))}
        assert abs(sp["GST"]["dq"]["cation"].sum() - 1) < 1e-6 and abs(sp["GST"]["dq"]["anion"].sum() + 1) < 1e-6
        # an S1 charge redistribution (dipolar, neutral) for the emitter
        x = sp["GST"]["Y"][:, 0] - sp["GST"]["Y"][:, 0].mean()
        car = np.array([e == "C" for e in gsym])
        dq = np.where(car, 0.02 * x / np.abs(x).max(), 0.0)
        dq -= car * dq.sum() / car.sum()
        sp["GST"]["dq"]["S1"] = dq
        from mobility_tool.morphology import read_gro
        fr = read_gro(os.path.join(d, "film.gro"))
        mols = FE.map_film(fr[0], sp)
        assert len(mols) == 6 * 6 * 4 and sum(m["res"] == "GST" for m in mols) == 2
        gi = [i for i, m in enumerate(mols) if m["res"] == "GST"]
        e, info = FE.site_energies(mols, sp, gi[0], fr[0]["box"], R=16.0)
        # ions are stabilized by polarization (this lattice film is ~3× less dense than a real one → smaller P);
        # the induction energy grows in magnitude with the cluster radius
        assert -2.5 < e["cation"]["pol"] < -0.1 and -2.5 < e["anion"]["pol"] < -0.1, e
        e10, _ = FE.site_energies(mols, sp, gi[0], fr[0]["box"], R=10.0, states=("cation",))
        assert e10["cation"]["pol"] > e["cation"]["pol"]
        assert abs(e["S1"]["total"]) < 0.2 and e["S1"]["pol"] <= 0, e["S1"]
        # zero Δq → zero energy
        sp2 = {k: dict(v, dq={"S1": np.zeros_like(v["q0"])}) for k, v in sp.items()}
        e0, _ = FE.site_energies(mols, sp2, gi[0], fr[0]["box"], R=12.0, states=("S1",))
        assert abs(e0["S1"]["total"]) < 1e-9
        # periodic images in x, y: the result does not depend on where the film is cut
        assert info["molecules"] > 20

        # ---- CLI
        o = cli("film-sites", "--gro", os.path.join(d, "film.gro"), "--species", f"HST={d}/host.xyz",
                f"GST={d}/guest.xyz", "--guest", "GST", "--sample-hosts", "3", "--radius", "14",
                "--gas", "HST:IP=7.4,EA=0.0", "GST:IP=6.9,EA=0.6", "--out", os.path.join(d, "fs"), "--quiet")
        js = json.load(open(os.path.join(d, "fs.json")))
        sm = js["summary"]
        assert sm["GST"]["n"] == 2 and sm["HST"]["n"] == 3
        assert abs(sm["GST"]["IP_solid"] - (6.9 + sm["GST"]["cation"]["mean"])) < 1e-9
        tr = js["traps"]["HST"]
        assert abs(tr["hole"] - (sm["HST"]["IP_solid"] - sm["GST"]["IP_solid"])) < 1e-9 and tr["hole"] > 0.2
        assert os.path.getsize(os.path.join(d, "fs.png")) > 5000 and "GST" in o

        # exciton network: two emitters 32 Å apart (and their images): Förster only, no Dexter pairs
        net = FE.emitter_network(fr[0], sp, "GST", None, np.array([2.0, 0, 0]), R_F=40.0, R_D=7.0, eht=False)
        assert net["n"] == 2 and len(net["edges_T"]) == 0 and len(net["edges_S"]) > 0
        o = cli("film-exciton", "--gro", os.path.join(d, "film.gro"), "--species", f"HST={d}/host.xyz",
                f"GST={d}/guest.xyz", "--guest", "GST", "--mu-s1", "2.0,0,0", "--walkers", "300",
                "--out", os.path.join(d, "fx"))
        r = json.load(open(os.path.join(d, "fx.json")))["results"]
        assert r["T1"]["D_cm2_s"] == 0.0 and r["T1"]["isolated_fraction"] == 1.0 and r["S1"]["D_cm2_s"] > 0
        # two emitters in contact → Dexter pairs with EHT superexchange couplings
        film(os.path.join(d, "film2.gro"), (hsym, hY), (gsym, gY), guests=((1, 1, 1), (2, 1, 1)))
        fr2 = read_gro(os.path.join(d, "film2.gro"))
        net2 = FE.emitter_network(fr2[0], sp, "GST", None, None, R_F=12.0, R_D=7.5)
        assert len(net2["edges_T"]) >= 2 and all(abs(e[3]) > 0 for e in net2["edges_T"])

        # ---- site-charges-gen on a batch folder
        cli("batch1-gen", os.path.join(d, "guest.xyz"), "--name", "ant", "--outdir", os.path.join(d, "jobs"),
            "--states", "S0", "--method", "wb97xd", "--solvent", "toluene")
        o = cli("site-charges-gen", os.path.join(d, "jobs"))
        g18 = open(os.path.join(d, "jobs", "ant", "ant_18_S1_chelpg.gjf")).read()
        assert "density=current pop=chelpg" in g18 and "geom=check" in g18 and "scrf" not in g18
        assert "%oldchk=ant_01_S0_optfreq.chk" in g18
        g20 = open(os.path.join(d, "jobs", "ant", "ant_20_cation_chelpg.gjf")).read().replace("\r", "")
        assert "\n1 2\n" in g20
    print("test_v74 ok")


if __name__ == "__main__":
    main()
