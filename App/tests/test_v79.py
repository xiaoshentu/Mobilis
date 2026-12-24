"""v1.46.0: packing views (π-stack direction, molecular plane), Hirshfeld surface in the 3D view, publication export,
boxed labels (dimer J)."""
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

from mobility_tool import crystenv as CE  # noqa: E402
from mobility_tool.crystal import find_molecules, pi_stack_vector, plane_normal, read_cif  # noqa: E402
from mobility_tool.render import MolRenderer  # noqa: E402

DATA = os.path.join(ROOT, "tests", "data")


def main():
    # ---- π stack: TAPy stacks along a (3.5 Å planes); pentacene is herringbone (no parallel neighbour)
    c = read_cif(os.path.join(DATA, "TAPy_CF2CF3_938130.cif"))
    m = find_molecules(c)
    v, info = pi_stack_vector(c, m)
    a = c["lattice"][0] / np.linalg.norm(c["lattice"][0])
    assert v is not None and abs(abs(v @ a) - 1) < 1e-6, (v, info)
    assert 3.0 <= info["interplanar"] <= 4.2 and info["parallel"] > 0.99
    assert abs(info["slip"] ** 2 + info["interplanar"] ** 2 - info["centroid_dist"] ** 2) < 1e-6
    n = plane_normal(m[0]["symbols"], m[0]["cart"])
    assert abs(np.linalg.norm(n) - 1) < 1e-9
    p = read_cif(os.path.join(ROOT, "examples", "pentacene.cif"))
    pm = find_molecules(p)
    v2, info2 = pi_stack_vector(p, pm)
    assert v2 is None and "reason" in info2
    # pentacene is planar: every heavy atom lies within 0.1 Å of the fitted plane
    X = np.asarray(pm[0]["cart"])
    Y = X[[e != "H" for e in pm[0]["symbols"]]]
    assert np.abs((Y - Y.mean(0)) @ plane_normal(pm[0]["symbols"], X)).max() < 0.1

    # ---- Hirshfeld surface around a molecule placed as in the viewer (a translated copy)
    t = p["lattice"][1]
    X0 = np.asarray(pm[0]["cart"]) + t
    cl = CE.cluster_around(p, pm, pm[0]["symbols"], X0, radius=6.0)
    assert np.allclose(cl[0][1], X0) and len(cl) > 6
    assert not any(len(x) == len(X0) and np.abs(np.asarray(x) - X0).max() < 0.05 for _, x in cl[1:])
    hs = CE.hirshfeld_surface(cl, spacing=0.35, smooth=2)
    mesh = CE.surface_mesh(hs)
    assert mesh["face_rgb"].shape == (len(hs["faces"]), 3) and 0 <= mesh["face_rgb"].min() <= mesh["face_rgb"].max() <= 1
    # the surface encloses the molecule it was built for
    assert np.all(hs["verts"].min(0) < X0.min(0)) and np.all(hs["verts"].max(0) > X0.max(0))
    for col in ("de", "di"):
        assert CE.surface_mesh(hs, col)["face_rgb"].shape[0] == len(hs["faces"])

    # ---- renderer: mesh + boxed labels + cylinders; export keeps the view, white background, size and dpi
    fig = plt.figure(figsize=(6, 4))
    ax = fig.add_axes([0, 0, 1, 1])
    r = MolRenderer(ax)
    sym = list(pm[0]["symbols"])
    r.set_scene(sym, X0, reset=True)
    r.meshes = [mesh]
    c0 = X0.mean(0)
    r.cylinders = [(c0, c0 + t, 0.06, "#d62728")]
    r.labels3d = [(c0 + t / 2, "P1  6.0 Å\nJh 50.0 · Je 40.0 meV", "#d62728")]
    r.view_along(plane_normal(sym, X0))
    r.fit()
    r.draw()
    assert any(getattr(tx, "get_bbox_patch", lambda: None)() is not None and "Jh" in tx.get_text() for tx in ax.texts)
    R0, z0 = r.R.copy(), r.zoom
    from PIL import Image
    with tempfile.TemporaryDirectory() as d:
        out = r.export(os.path.join(d, "pub.png"), width_in=8.5 / 2.54, dpi=300)
        im = Image.open(out)
        assert abs(im.size[0] - round(8.5 / 2.54 * 300)) <= 2, im.size
        assert abs(im.size[1] / im.size[0] - 4 / 6) < 0.01
        px = np.asarray(im.convert("RGB"))
        assert (px[0, 0] == 255).all() and (px[-1, -1] == 255).all()          # white background
        out2 = r.export(os.path.join(d, "pub.pdf"), width_in=7.0, dpi=300)
        assert os.path.getsize(out2) > 1000
    assert np.allclose(r.R, R0) and r.zoom == z0 and r.background == "深蓝渐变"   # screen view untouched
    print("test_v79 ok")


if __name__ == "__main__":
    main()
