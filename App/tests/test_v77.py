"""v1.42.0: low-frequency modes held by the environment (envcage): uniform cage, per-mode stiffening from MD
(lowmode-env), use in Pair / tadf / spectrum / emitter-report."""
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
from mobility_tool import envcage as EC  # noqa: E402
from mobility_tool.morphology import write_gro  # noqa: E402
from mobility_tool.tvcf import Pair  # noqa: E402

DEMO = os.path.join(ROOT, "examples", "tvcf_demo")
S0, S1, T1 = (os.path.join(DEMO, f"{s}.fchk") for s in ("s0", "s1", "t1"))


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


def harmonic_samples(c, n, T, factor, below, rng):
    """Classical samples of the S0 modes: ⟨Q²⟩ = kT/ω², divided by factor² for modes below `below` (stiffer)."""
    w = np.sqrt(np.abs(c.w2))
    var = EC.KB_AU * T / w ** 2
    var = np.where(w * EC.AU2CM < below, var / factor ** 2, var)
    Q = rng.normal(size=(n, len(w))) * np.sqrt(var)
    sm = np.repeat(np.sqrt(c.masses * EC.AMU_ME), 3)
    dx = (Q @ c.L.T) / sm * EC.BOHR
    X = c.coords[None] + dx.reshape(n, -1, 3)
    out = []
    for x in X:                                    # random orientation and position of every sample
        out.append((x - x.mean(0)) @ rot(rng).T + rng.normal(size=3) * 5)
    return np.array(out)


def write_xyz(path, sym, frames):
    with open(path, "w") as fh:
        for X in frames:
            fh.write(f"{len(sym)}\nframe\n" + "".join(f"{s} {x:.6f} {y:.6f} {z:.6f}\n" for s, (x, y, z) in zip(sym, X)))


def main():
    # ---- cage of strength zero = the free molecule; a stiffer cage lowers λ and raises the caged frequencies
    p0 = Pair.from_fchk(S1, S0)
    pz = Pair.from_fchk(S1, S0, env=EC.EnvCage.uniform(S0, 0.0, 500))
    assert np.allclose(np.sort(pz.w_f), np.sort(p0.w_f)) and np.allclose(np.sort(pz.w_i), np.sort(p0.w_i))
    assert abs(pz.lambda_f() - p0.lambda_f()) < 1e-9 and abs(pz.lambda_i() - p0.lambda_i()) < 1e-9   # degenerate
    # pairs may come out in another basis: compare invariants
    lam = [Pair.from_fchk(S1, S0, env=EC.EnvCage.uniform(S0, w, 500)).lambda_f() for w in (0, 200, 400, 800)]
    assert all(a > b for a, b in zip(lam, lam[1:])), lam
    pc = Pair.from_fchk(S1, S0, env=EC.EnvCage.uniform(S0, 300, 500))
    c = EC.EnvCage(S0, {})
    w0 = np.sqrt(np.abs(c.w2)) * EC.AU2CM
    lowest = np.sort(pc.w_f / 1.239841984e-4)[:2]                  # eV → cm⁻¹; S0 is the final state here
    assert np.allclose(lowest, np.hypot(w0[:2], 300), rtol=1e-3), (lowest, w0[:2])
    # the same cage for S1 → T1 (both excited; cage centred at S0) runs and keeps the mode count
    assert Pair.from_fchk(S1, T1, env=EC.EnvCage.uniform(S0, 300, 500)).n == p0.n

    # ---- MD: per-mode stiffening from the variance of the S0 mode coordinates
    rng = np.random.default_rng(3)
    ref = harmonic_samples(c, 4000, 300.0, 1.0, 500, rng)
    env = harmonic_samples(c, 4000, 300.0, 2.0, 500, rng)
    cm = EC.EnvCage.from_md(S0, env, ref, 300.0, 500)
    st = [r["stiffening"] for r in cm.rows]
    assert len(st) == 4 and all(abs(x - 2) < 0.12 for x in st), st
    assert all(abs(r["w_new_cm"] / (2 * r["w_cm"]) - 1) < 0.06 for r in cm.rows)
    assert all(abs(r["w_md_ref_cm"] / r["w_cm"] - 1) < 0.06 for r in cm.rows)       # equipartition recovers ω
    with tempfile.TemporaryDirectory() as d:
        write_xyz(os.path.join(d, "env.xyz"), c.symbols, env[:1500])
        write_xyz(os.path.join(d, "ref.xyz"), c.symbols, ref[:1500])
        o = cli("lowmode-env", "--s0", S0, "--traj", os.path.join(d, "env.xyz"), "--ref", os.path.join(d, "ref.xyz"),
                "--below", "500", "--out", os.path.join(d, "lm.json"))
        js = json.load(open(os.path.join(d, "lm.json"), encoding="utf-8"))
        assert len(js["kappa_au"]) == 4 and all(abs(r["stiffening"] - 2) < 0.2 for r in js["rows"])
        c2 = EC.EnvCage.from_json(os.path.join(d, "lm.json"))
        assert c2.kappa.keys() == cm.kappa.keys()
        # .gro: two copies of the molecule per frame, made whole across the box
        frames = []
        for k in range(20):
            X = np.concatenate([env[2 * k], env[2 * k + 1] + 30.0])
            X[: len(c.symbols)] -= np.array([X[0, 0] - 0.5, 0, 0])   # first copy straddles x = 0
            names = [f"{e}{i + 1}" for i, e in enumerate(c.symbols)] * 2
            frames.append({"names": names, "resid": [1] * len(c.symbols) + [2] * len(c.symbols),
                           "resname": ["EMT"] * (2 * len(c.symbols)), "X": X % 60.0,
                           "box": np.diag([60.0, 60.0, 60.0]), "title": "t"})
        write_gro(os.path.join(d, "film.gro"), frames)
        smp = EC.samples_from_traj([os.path.join(d, "film.gro")], c.symbols, "EMT")
        assert smp.shape == (40, len(c.symbols), 3)
        assert np.ptp(smp[0][:, 0]) < 10                              # whole again
        # ---- use in tadf, spectrum, emitter-report
        o = cli("spectrum", "--s0", S0, "--s1", S1, "--t1", T1, "--temps", "300", "--out", os.path.join(d, "a"))
        o = cli("spectrum", "--s0", S0, "--s1", S1, "--t1", T1, "--temps", "300", "--env-modes",
                os.path.join(d, "lm.json"), "--out", os.path.join(d, "b"))
        fa = json.load(open(os.path.join(d, "a_summary.json")))[0]["fluorescence"]["fwhm_meV"]
        fb = json.load(open(os.path.join(d, "b_summary.json")))[0]["fluorescence"]["fwhm_meV"]
        assert fb < fa, (fa, fb)
        o = cli("tadf", "--s0", S0, "--s1", S1, "--t1", T1, "--soc", "0.5", "--fosc", "0.3", "--temps", "300",
                "--env-cage", "300", "--env-below", "500", "--out", os.path.join(d, "t.json"))
        r = json.load(open(os.path.join(d, "t.json")))
        assert r["lambda_S1S0_eV"] < Pair.from_fchk(S1, S0).lambda_f() + 1e-9
    print("test_v77 ok")


if __name__ == "__main__":
    main()
