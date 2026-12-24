"""v1.45.0: crystal display (shading, depth fog, a/b/c cell edges, view fitting, short contacts, empty viewer),
space-group short symbols, one summary line for CIF disorder."""
import os
import sys
import tempfile

import numpy as np

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, ROOT)
os.environ["PYTHONIOENCODING"] = "utf-8"  # _WINENV
os.environ.setdefault("MOBILIS_LANG", "en")

import matplotlib  # noqa: E402

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

from mobility_tool.crystal import find_molecules, pretty_spacegroup, read_cif  # noqa: E402
from mobility_tool.render import AXIS_COLORS, MolRenderer, VDW  # noqa: E402
from mobility_tool.viewer import bonds_for  # noqa: E402

PENT = os.path.join(ROOT, "examples", "pentacene.cif")


def scene(path):
    c = read_cif(path)
    mols = find_molecules(c)
    syms, xyz, bonds, own, off = [], [], [], [], 0
    for i, m in enumerate(mols):
        syms += m["symbols"]
        xyz.append(m["cart"])
        bonds.append(np.asarray(bonds_for(m["symbols"], m["cart"]), int).reshape(-1, 2) + off)
        own += [i] * len(m["symbols"])
        off += len(m["symbols"])
    return c, syms, np.vstack(xyz), np.vstack(bonds), np.array(own)


def main():
    # ---- space-group short symbols
    assert pretty_spacegroup("P 1 21/c 1") == "P2₁/c"
    assert pretty_spacegroup("P 21 21 21") == "P2₁2₁2₁"
    assert pretty_spacegroup("C 1 2/c 1") == "C2/c"
    assert pretty_spacegroup("P -1") == "P1̄"
    assert pretty_spacegroup("") == ""

    # ---- renderer: empty viewer draws background + hint, no axis triad
    fig = plt.figure(figsize=(6, 5))
    ax = fig.add_axes([0, 0, 1, 1])
    r = MolRenderer(ax)
    r.empty_hint = "open a structure"
    r.draw()
    texts = [t.get_text() for t in ax.texts]
    assert "open a structure" in texts and "a" not in texts, texts

    # ---- crystal: fit fills the view, cell edges from the origin are coloured a/b/c, fog, contacts
    c, syms, xyz, bonds, own = scene(PENT)
    r.set_scene(syms, xyz, lattice=c["lattice"], bonds=bonds, reset=True)
    r.view_along(c["lattice"][0])
    r.fit()
    pts = np.vstack([xyz] + [np.array([p, q]) for p, q, _ in r._cell_segments()])
    scr, _, _ = r.project(pts)
    L = r.radius / r.zoom
    half = (scr.max(0) - scr.min(0)) / 2
    w_in, h_in = fig.get_size_inches()
    asp = w_in / h_in
    used = max(half[1] / L, half[0] / (L * asp))
    assert 0.7 < used < 0.9, used                            # 84 % of the view
    tags = [t for _, _, t in r._cell_segments()]
    assert sorted(t for t in tags if t.startswith("axis")) == ["axis0", "axis1", "axis2"]
    # contacts between molecules (C-H···π in the herringbone)
    rv = np.array([VDW[e] for e in syms])
    from scipy.spatial import cKDTree
    pr = cKDTree(xyz).query_pairs(2 * rv.max(), output_type="ndarray")
    pr = pr[own[pr[:, 0]] != own[pr[:, 1]]]
    d = np.linalg.norm(xyz[pr[:, 0]] - xyz[pr[:, 1]], axis=1)
    pr = pr[rv[pr[:, 0]] + rv[pr[:, 1]] > d]
    assert len(pr) > 0
    r.contacts = pr
    r.draw()
    from matplotlib.colors import to_rgb
    pc = max((a for a in r._artists if hasattr(a, "get_paths")), key=lambda a: len(a.get_paths()))
    fc = pc.get_facecolors()[:, :3]
    assert any(np.allclose(f, to_rgb("#4FD1FF"), atol=1e-3) for f in fc)          # dashed contact lines
    for col in AXIS_COLORS:
        assert any(np.allclose(f, to_rgb(col), atol=1e-3) for f in fc), col     # a / b / c edges
    labels = [t.get_text() for t in ax.texts]
    assert "O" in labels and ("b" in labels or "c" in labels)
    # depth fog: far atoms blend towards the background
    fm, bgc = r._fog_mix(np.array([0.0, 1.0, 2.0]))
    assert fm[0] > fm[1] > fm[2] == 0 and abs(fm[0] - r.fog) < 1e-9
    r.fog = 0
    assert not r._fog_mix(np.array([0.0, 1.0]))[0].any()
    with tempfile.TemporaryDirectory() as dd:
        r.save(os.path.join(dd, "x.png"), dpi=80)

    # ---- CIF disorder: one summary warning instead of one line per atom
    with tempfile.TemporaryDirectory() as dd:
        # add an occupancy column: two partially occupied atoms and one minor disorder site
        res = read_cif(PENT)
        assert not any("无序" in w for w in res["warnings"])
        cif = os.path.join(dd, "dis.cif")
        a, b, c_, al, be, ga = res["cell"]
        body = (f"data_t\n_cell_length_a {a}\n_cell_length_b {b}\n_cell_length_c {c_}\n_cell_angle_alpha {al}\n"
                f"_cell_angle_beta {be}\n_cell_angle_gamma {ga}\nloop_\n_symmetry_equiv_pos_as_xyz\n'x,y,z'\n"
                "loop_\n_atom_site_label\n_atom_site_type_symbol\n_atom_site_fract_x\n_atom_site_fract_y\n"
                "_atom_site_fract_z\n_atom_site_occupancy\n_atom_site_disorder_group\n"
                "C1 C 0.10 0.10 0.10 1 .\nC2 C 0.20 0.10 0.10 0.6 1\nC3 C 0.30 0.10 0.10 0.6 1\n"
                "C4 C 0.25 0.30 0.10 0.4 2\n")
        open(cif, "w").write(body)
        w = read_cif(cif)["warnings"]
        dis = [x for x in w if "无序" in x]
        assert len(dis) == 1 and "1 个次要位置" in dis[0] and "2 个保留原子" in dis[0], w
    print("test_v78 ok")


if __name__ == "__main__":
    main()
