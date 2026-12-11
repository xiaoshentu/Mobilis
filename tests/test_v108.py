"""v1.65.0: multi-orbital couplings (film-couplings --orbitals n): J = √(ΣJ_ij²/n²) over the n frontier orbitals of
each molecule, invariant under mixing within the group (to O(S²)); the Gaussian reference (ti_analysis.block_coupling) uses the
same definition; ADF reference and mismatched CSVs are refused."""
import os
import subprocess
import sys
import tempfile

import numpy as np

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, ROOT)
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from test_v74 import cli, film, write_xyz  # noqa: E402

from mobility_tool import eht as E  # noqa: E402
from mobility_tool import filmcoupling as FC  # noqa: E402
from mobility_tool.bench import acene  # noqa: E402
from mobility_tool.ti_analysis import block_coupling  # noqa: E402


def pair():
    s, Y = acene(2)
    s, Y = list(s), np.asarray(Y, float)
    Y2 = Y + np.array([0.6, 0.3, 3.6])
    return s, Y, Y2


def main():
    s, Y, Y2 = pair()
    A, B = E.monomer(s, Y), E.monomer(s, Y2)
    sab, hab = E._coupling_block(A, B)
    ha, hb = A["nocc"] - 1, B["nocc"] - 1
    # n = 1: |J_eff| of eht_transfer_integrals
    r = E.eht_transfer_integrals([(x, *p) for x, p in zip(s, Y)], [(x, *p) for x, p in zip(s, Y2)], esd=False,
                                 n_orb=2)["results"]
    j1 = 1000 * E.multi_orbital_coupling(A["C"][:, [ha]], A["e"][[ha]], B["C"][:, [hb]], B["e"][[hb]], sab, hab)
    assert abs(j1 - abs(r["HOMO"]["J_eff_meV"])) < 1e-9, (j1, r["HOMO"])
    # invariance under mixing of two degenerate orbitals (same energy)
    ka, kb = [ha - 1, ha], [hb - 1, hb]
    ea = np.full(2, A["e"][ha])
    eb = np.full(2, B["e"][hb])
    j2 = E.multi_orbital_coupling(A["C"][:, ka], ea, B["C"][:, kb], eb, sab, hab)
    th = 0.7
    U = np.array([[np.cos(th), -np.sin(th)], [np.sin(th), np.cos(th)]])
    j2r = E.multi_orbital_coupling(A["C"][:, ka] @ U, ea, B["C"][:, kb] @ U.T, eb, sab, hab)
    assert abs(j2 - j2r) < 1e-3 * abs(j2), (j2, j2r)      # exact for J; J_eff to O(S²)
    assert abs(r["HOMO"]["J_multi_meV"] - 1000 * E.multi_orbital_coupling(A["C"][:, ka], A["e"][ka], B["C"][:, kb],
                                                                         B["e"][kb], sab, hab)) < 1e-9
    # Gaussian-side definition = EHT definition (dimer Fock/overlap built from the EHT blocks)
    na, nb = A["nbf"], B["nbf"]
    sA = E.overlap_matrix(A["shells"], na)
    sB = E.overlap_matrix(B["shells"], nb)
    S = np.block([[sA, sab], [sab.T, sB]])
    F = np.block([[E.hamiltonian(A["shells"], sA), hab], [hab.T, E.hamiltonian(B["shells"], sB)]])
    cA = np.vstack([A["C"], np.zeros((nb, A["C"].shape[1]))])
    cB = np.vstack([np.zeros((na, B["C"].shape[1])), B["C"]])
    data = {"F": F, "S": S, "cA": cA, "cB": cB, "noccA": A["nocc"], "noccB": B["nocc"], "units": "eV"}
    for car, lab in (("hole", "HOMO"), ("electron", "LUMO")):
        assert abs(block_coupling(data, car, 2) - r[lab]["J_multi_meV"]) < 1e-6 * max(1, r[lab]["J_multi_meV"])

    with tempfile.TemporaryDirectory() as d:
        write_xyz(os.path.join(d, "nap.xyz"), s, Y)
        g = os.path.join(d, "f.gro")
        film(g, (s, Y), (s, Y), n=(3, 3, 2), a=7.0, guests=(), seed=1)
        sp = ["--gro", g, "--species", f"HST={d}/nap.xyz", "--quiet"]
        out = cli("film-couplings", *sp, "--out", os.path.join(d, "m2"), "--orbitals", "2")
        assert "J = √(ΣJ_ij²/n²)" in out or "frontier orbitals per molecule" in out, out
        recs = FC.read_pairs_csv(os.path.join(d, "m2_pairs.csv"))
        assert all(r_["n_orb"] == 2 and r_["J_hole"] >= 0 and r_["J_electron"] >= 0 for r_ in recs)
        one = FC.read_pairs_csv(os.path.join(d, "m2_pairs.csv"))
        cli("film-couplings", *sp, "--out", os.path.join(d, "m1"))
        r1 = FC.read_pairs_csv(os.path.join(d, "m1_pairs.csv"))
        assert all(x["n_orb"] == 1 for x in r1) and len(r1) == len(one)
        # mismatched CSV / ADF with --orbitals 2: clear message, no traceback

        def fails(*args):
            p = subprocess.run([sys.executable, "-m", "mobility_tool", "film-couplings", *sp, *args], cwd=ROOT,
                               capture_output=True, text=True, encoding="utf-8", errors="replace")
            assert p.returncode != 0 and "Traceback" not in p.stderr, p.stderr
            return p.stderr
        e = fails("--out", os.path.join(d, "x"), "--pairs", os.path.join(d, "m1_pairs.csv"), "--orbitals", "2",
                  "--export-dimers", os.path.join(d, "dd"))
        assert "--orbitals" in e, e
        e = fails("--out", os.path.join(d, "y"), "--pairs", os.path.join(d, "m2_pairs.csv"), "--orbitals", "2",
                  "--export-dimers", os.path.join(d, "da"), "--engine", "adf")
        assert "ADF" in e, e
        os.makedirs(os.path.join(d, "adf"))
        open(os.path.join(d, "adf", "pair_00000_full.txt"), "w").write("V(hole)\n 0.001\nV(electron)\n 0.001\n")
        try:
            FC.read_dimers(os.path.join(d, "adf"), 10, n_orb=2)
            raise AssertionError("ADF multi-orbital not refused")
        except ValueError as ex:
            assert "ADF" in str(ex)
    print("test_v108 ok")


if __name__ == "__main__":
    main()
