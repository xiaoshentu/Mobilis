# -*- coding: utf-8 -*-
"""v2.14.2 crystal graph with symmetry-inequivalent molecules. Only the new parts are tested:
- kmc.graph_from_crystal no longer drops dimers that match no coupling group without notice: it warns and counts them;
- workflow.eht_couplings_for_crystal(all_refs=True) adds the groups of the other molecules of the cell, so that the graph
  of pentacene (two inequivalent molecules, 24 dimers) is complete and equals a graph built dimer by dimer from the
  geometry, signs included;
- tlt / kmc / crystal-bench use it; crystal-bench and lattice bond maps accept string group ids;
- crystals with one kind of molecule are unchanged."""
import os
import sys
import warnings

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
sys.path.insert(0, ROOT)
PENT = os.path.join(ROOT, "tests", "data", "pentacene_RT.cif")
NAPH = os.path.join(ROOT, "tests", "data", "naphthalene_benchmark.cif")


def _direct_graph(crys, mols, k=1.0, carrier="hole"):
    from mobility_tool.crystal import find_dimers
    from mobility_tool.eht import eht_transfer_integrals
    orb = "HOMO" if carrier == "hole" else "LUMO"
    E = []
    for r in range(len(mols)):
        d = find_dimers(crys, mols, r, 4.0)
        A = [(s, *x) for s, x in d["atoms_a"]]
        for x in d["dimers"]:
            j = k * eht_transfer_integrals(A, [(s, *y) for s, y in x["atoms_b"]], esd=False)["results"][orb]["J_eff_meV"]
            E.append((r, x["mol"], np.asarray(x["vector"]), j / 1000.0, 1.0, tuple(x["translation"])))
    return {"n_sites": len(mols), "edges": E, "kind": "crystal", "periodic": True}


def test_graph_complete():
    from mobility_tool.crystal import find_molecules, read_cif
    from mobility_tool.kmc import graph_from_crystal
    from mobility_tool.workflow import eht_couplings_for_crystal
    c = read_cif(PENT); m = find_molecules(c)
    _, old = eht_couplings_for_crystal(c, m, 4.0)
    with warnings.catch_warnings(record=True) as w:
        warnings.simplefilter("always")
        g0 = graph_from_crystal(c, m, old, 4.0, signed=True)
    assert g0["unmatched_dimers"] == 6 and len(g0["edges"]) == 18
    assert any("match no coupling group" in str(x.message) for x in w), [str(x.message) for x in w]
    res, new = eht_couplings_for_crystal(c, m, 4.0, all_refs=True)
    extra = [k for k in new if isinstance(k, str)]
    assert extra and all(k.startswith("m1-") and new[k]["fingerprint"] for k in extra), extra
    assert res["other_molecule_groups"] == extra
    with warnings.catch_warnings():
        warnings.simplefilter("error")                      # no warning for a complete graph
        for car in ("hole", "electron"):
            g = graph_from_crystal(c, m, new, 4.0, carrier=car, signed=True)
            assert g["unmatched_dimers"] == 0 and len(g["edges"]) == 24
            gd = _direct_graph(c, m, carrier=car)
            key = lambda e: (e[0], e[1], tuple(e[5]))      # noqa: E731
            a = {key(e): e[3] for e in g["edges"]}; b = {key(e): e[3] for e in gd["edges"]}
            assert a.keys() == b.keys() and max(abs(a[k] - b[k]) for k in a) < 1e-12, car
    print("graph ok")


def test_hopping_and_tlt():
    from mobility_tool.crystal import find_molecules, read_cif
    from mobility_tool.hopping import homogenized_tensor
    from mobility_tool.kmc import KB_EV, graph_from_crystal, rate_marcus
    from mobility_tool.transport import tlt_mobility
    from mobility_tool.workflow import eht_couplings_for_crystal
    c = read_cif(PENT); m = find_molecules(c)
    _, coup = eht_couplings_for_crystal(c, m, 4.0, all_refs=True)
    g = graph_from_crystal(c, m, coup, 4.0, signed=True)
    gd = _direct_graph(c, m)
    E = lambda gr: [(i, j, v, float(rate_marcus(abs(x), 0.092, 0, 300))) for i, j, v, x, *_ in gr["edges"]]  # noqa
    mu = np.linalg.eigvalsh(homogenized_tensor(2, E(g)) / (KB_EV * 300))
    mud = np.linalg.eigvalsh(homogenized_tensor(2, E(gd)) / (KB_EV * 300))
    assert np.allclose(mu, mud, rtol=1e-10)
    t = tlt_mobility(g, 300.0, "hole", 0.3, 0.005, (8, 8, 1), (0, 1), 2)["mu_principal"]
    td = tlt_mobility(gd, 300.0, "hole", 0.3, 0.005, (8, 8, 1), (0, 1), 2)["mu_principal"]
    assert np.allclose(t, td, rtol=1e-8), (t, td)
    print("hopping / tlt ok")


def test_single_molecule_kind_unchanged():
    from mobility_tool.crystal import find_molecules, read_cif
    from mobility_tool.kmc import graph_from_crystal
    from mobility_tool.workflow import eht_couplings_for_crystal
    c = read_cif(NAPH); m = find_molecules(c)
    _, a = eht_couplings_for_crystal(c, m, 4.0)
    _, b = eht_couplings_for_crystal(c, m, 4.0, all_refs=True)
    assert a == b
    ga = graph_from_crystal(c, m, a, 4.0, signed=True)
    assert ga["unmatched_dimers"] == 0 and len(ga["edges"]) == 28
    print("naphthalene ok")


def test_string_group_ids_in_bond_maps():
    from mobility_tool import crystalbench as CB
    from mobility_tool.crystal import find_molecules, read_cif
    from mobility_tool.workflow import eht_couplings_for_crystal
    c = read_cif(PENT); m = find_molecules(c)
    _, coup = eht_couplings_for_crystal(c, m, 4.0, all_refs=True)
    gid = CB._bond_groups(c, m, coup, "hole", 4.0, (0, 1))
    assert set(gid) <= set(coup) and any(isinstance(x, str) for x in gid)
    assert CB.d_eff(coup, "hole") == CB.d_eff({k: v for k, v in coup.items() if not isinstance(k, str)}, "hole")
    print("bond maps ok")


if __name__ == "__main__":
    test_graph_complete()
    test_hopping_and_tlt()
    test_single_molecule_kind_unchanged()
    test_string_group_ids_in_bond_maps()
    print("ok")
