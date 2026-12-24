"""Fast gauge checks. Pass --full for 16-realization tests against archived R4 data."""
import json
import os
from pathlib import Path
import sys

if not __debug__:
    raise RuntimeError("Run without -O to enable scientific checks")
for key in ("OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "OMP_NUM_THREADS"):
    os.environ[key] = "1"
import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
from mobility_tool import compare, frametlt, __version__
from mobility_tool.ceds import CEDS
from mobility_tool.periodic_layer import select_axes, layer_audit, layer_edges
from mobility_tool.transport import supercell_hamiltonian, bond_index


def test_crystals(full=False):
    rng = np.random.default_rng(2171)
    for case in json.loads((HERE / "data/layers_2171.json").read_text(encoding="utf-8")):
        ce = CEDS.__new__(CEDS)
        ce.crys = {"lattice": np.array(case["lattice"])}
        ce.mols = [{"centroid": np.array(p)} for p in case["centroids"]]
        raw = [(i, j, np.array(v), tuple(t), g) for i,j,v,t,g in case["edges"]]
        stats = {int(g): r for g,r in case["stats"].items()}
        axes, count = ((1, 2), 12) if case["name"] == "rubrene" else ((0, 1), 6)
        sizes = tuple(4 if i in axes else 1 for i in range(3))
        for carrier in ("hole", "electron"):
            ce.edges = raw
            graph = ce.graph(stats, carrier)
            ix = bond_index(graph, axes)
            assert len(ix) == count
            assert select_axes(graph) == compare.keep_axes(graph) == axes
            assert layer_audit(graph)["excluded_indices"] == []
            if case["name"] == "DNTT":
                assert layer_audit(graph)["reindexed"] == 4
                assert len(bond_index(graph,(0,2))) == 4

            def matrices(g):
                idx = bond_index(g, axes)
                assert idx == ix
                sigma = {k: stats[g["edge_group"][e]][carrier]["std"]/1000 for k,e in enumerate(idx)}
                return supercell_hamiltonian(g,sizes,carrier,sigma,np.random.default_rng(1),axes)[:2]

            hd = matrices(graph)
            def small():
                return ce.tlt(stats,carrier,case['T'],sizes=sizes,n_real=2,seed=42,sigma_E=.005)
            ref = small()
            for _ in range(5):
                s = rng.integers(-7,8,(len(ce.mols),3))
                ce.edges = [(i,j,v,tuple(t+s[i]-s[j]),g) for i,j,v,t,g in raw]
                moved = ce.graph(stats,carrier)
                assert select_axes(moved) == axes
                assert frametlt.keep_axes(ce,{g:r[carrier]['mean'] for g,r in stats.items()}) == axes
                for x,y in zip(hd,matrices(moved)):
                    np.testing.assert_array_equal(x,y)
                got = small()
                assert got["keep_axes"] == axes and got["n_bonds"] == count
                np.testing.assert_allclose(got['mu_tensor_cm2_Vs'],ref['mu_tensor_cm2_Vs'],atol=1e-10,rtol=1e-10)
            ce.edges = raw
            print(case['name'],carrier,axes,count,"5 image shifts OK",flush=True)
            if full:
                for rate,m1,m2 in case['cases'][carrier]:
                    result = ce.tlt(stats,carrier,case['T'],hbar_tau=rate/1000,n_real=16,seed=1)
                    mu = result['mu_principal'][:2]
                    np.testing.assert_allclose(mu,[m1,m2],rtol=1e-6,atol=1e-7)
                    print(f"  {rate:.6f} meV  {mu[0]:.6f}  {mu[1]:.6f}",flush=True)


def test_cycles():
    # A connected cycle with inconsistent c labels must keep its net translation.
    edges = [(0,1,[1,0,0],.1,1,(0,0,2)),(1,2,[0,1,0],.1,1,(0,0,3)),
             (0,2,[1,1,1],.1,1,(0,0,6)),(3,4,[1,2,3],.3,1,(3,-2,7))]
    g = dict(n_sites=5,edges=edges)
    assert layer_audit(g,(0,1))['retained'] == 3
    assert len(layer_edges(g,(0,1,2))) == 4
    assert json.loads(json.dumps(layer_audit(g)))['retained'] == 4
    assert layer_edges(g,(0,1))[-1][1] == (0,0,0)
    bravais = dict(n_sites=1,edges=[(0,0,t,j,1,t) for t,j in zip(np.eye(3,dtype=int),(.3,.2,.1))])
    assert select_axes(bravais) == (0,1)
    assert layer_audit(bravais)['excluded_indices'] == [2]
    assert abs(layer_audit(bravais)['excluded_J2_fraction']-1/14)<1e-12
    for raw in (None,(0,1),(0,.4,1),(0,0,float("nan"))):
        try:
            select_axes(dict(edges=[(0,1,[1,0,0],.1,1,raw)]))
        except ValueError:
            continue
        raise AssertionError("invalid translation accepted")


if __name__ == "__main__":
    print("Mobilis",__version__)
    test_cycles()
    test_crystals("--full" in sys.argv)
    print("PASS")
