"""v1.50.0: faster polarizable site energies — sparse dipole–dipole tensor (SparseThole, r_dd) and a two-zone model
(self-consistent inside r_pol, screened first-order induction up to R)."""
import json
import os
import sys
import tempfile

import numpy as np

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, ROOT)
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from test_v74 import cli, film, write_xyz  # noqa: E402

from mobility_tool import filmexc as FE  # noqa: E402
from mobility_tool.bench import acene  # noqa: E402
from mobility_tool.morphology import read_gro  # noqa: E402
from mobility_tool.polar import SparseThole, Thole  # noqa: E402


def main():
    rng = np.random.default_rng(0)
    X = rng.uniform(0, 14, (240, 3))
    al = rng.uniform(0.5, 1.5, 240)
    mol = np.arange(240) // 12
    mu = rng.normal(size=(240, 3, 2))
    dense, sparse = Thole(X, al, mol), SparseThole(X, al, mol, r_dd=100.0)
    assert np.abs(dense.dipole_field(mu) - sparse.dipole_field(mu)).max() < 1e-5      # float32 geometry in dense
    F = dense.charge_field(rng.normal(size=(240, 2)) * 0.1)
    assert np.abs(dense.solve(F) - sparse.solve(F)).max() < 1e-4
    cut = SparseThole(X, al, mol, r_dd=5.0)
    assert cut.n_pairs < sparse.n_pairs

    hsym, hY = acene(2)
    gsym, gY = acene(3)
    hsym, hY, gsym, gY = list(hsym), np.asarray(hY, float), list(gsym), np.asarray(gY, float)
    with tempfile.TemporaryDirectory() as d:
        write_xyz(os.path.join(d, "h.xyz"), hsym, hY)
        write_xyz(os.path.join(d, "g.xyz"), gsym, gY)
        film(os.path.join(d, "f.gro"), (hsym, hY), (gsym, gY), n=(5, 5, 4), a=7.0, seed=3, guests=((2, 2, 1),))
        sp = {"HST": FE.load_species(os.path.join(d, "h.xyz")), "GST": FE.load_species(os.path.join(d, "g.xyz"))}
        fr = read_gro(os.path.join(d, "f.gro"))[0]
        mols = FE.map_film(fr, sp)
        box = np.asarray(fr["box"], float)
        I = [k for k, m in enumerate(mols) if m["res"] == "GST"][0]
        ref, _ = FE.site_energies(mols, sp, I, box, 14.0, ("cation", "anion"))
        # no truncation: identical to the dense solver; r_pol = R: identical
        same, _ = FE.site_energies(mols, sp, I, box, 14.0, ("cation", "anion"), r_dd=100.0)
        full, _ = FE.site_energies(mols, sp, I, box, 14.0, ("cation", "anion"), r_pol=14.0)
        for st in ("cation", "anion"):
            assert abs(same[st]["total"] - ref[st]["total"]) < 1e-5
            assert abs(full[st]["total"] - ref[st]["total"]) < 1e-12
        # truncations: same static term; induction within a few tens of meV of the full model here (small cluster)
        for kw in ({"r_dd": 8.0}, {"r_pol": 9.0}):
            e, info = FE.site_energies(mols, sp, I, box, 14.0, ("cation", "anion"), **kw)
            for st in ("cation", "anion"):
                assert abs(e[st]["static"] - ref[st]["static"]) < 1e-12
                assert e[st]["pol"] < 0 and abs(e[st]["total"] - ref[st]["total"]) < 0.08, (kw, st, e[st], ref[st])
            if "r_pol" in kw:
                assert info["outer_molecules"] > 0
        # differences between sites are kept much better than absolute values (uniform offset)
        hs = [k for k, m in enumerate(mols) if m["res"] == "HST" and abs(m["c"][2] - mols[I]["c"][2]) < 1][:6]
        a = np.array([FE.site_energies(mols, sp, k, box, 14.0, ("cation",))[0]["cation"]["total"] for k in hs])
        b = np.array([FE.site_energies(mols, sp, k, box, 14.0, ("cation",), r_dd=8.0)[0]["cation"]["total"] for k in hs])
        assert np.std(b - a) < 0.3 * abs(np.mean(b - a)) + 0.005, (a, b)
        # command line
        out = os.path.join(d, "sd")
        txt = cli("site-disorder", "--gro", os.path.join(d, "f.gro"), "--species", f"HST={d}/h.xyz", f"GST={d}/g.xyz",
                  "--radius", "12", "--max-sites", "6", "--r-dd", "8", "--quiet", "--out", out)
        assert "8 Å" in txt, txt
        txt = cli("site-disorder", "--gro", os.path.join(d, "f.gro"), "--species", f"HST={d}/h.xyz", f"GST={d}/g.xyz",
                  "--radius", "12", "--max-sites", "6", "--r-dd", "0", "--r-pol", "9", "--quiet", "--out", out)
        assert json.load(open(out + ".json", encoding="utf-8"))["stats"][0]["n"] == 6
    print("test_v85 ok")


if __name__ == "__main__":
    main()
