# -*- coding: utf-8 -*-
"""Multi-panel figures (File → 论文多面板图): grid shape, panel labels, composed size at a journal width, export at
600 dpi, and figures added from a command window. Only the new parts are tested."""
import os
import sys
import tempfile
from pathlib import Path

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(HERE))
os.environ.setdefault("MPLBACKEND", "Agg")
TMP = Path(tempfile.mkdtemp())


def make_png(path, w, h):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    fig = plt.figure(figsize=(w, h))
    fig.add_subplot(111).plot([0, 1], [0, 1])
    fig.savefig(path, dpi=50)
    plt.close(fig)


def main():
    from mobility_tool.figpanel import compose, grid_shape, panel_labels
    assert grid_shape(1) == (1, 1) and grid_shape(4) == (2, 2) and grid_shape(5) == (2, 3) and grid_shape(5, 1) == (5, 1)
    assert panel_labels(3) == ["(a)", "(b)", "(c)"] and panel_labels(2, "A") == ["A", "B"]
    ps = []
    for k, (w, h) in enumerate(((4, 3), (4, 3), (4, 2))):
        p = TMP / f"f{k}.png"
        make_png(p, w, h)
        ps.append(p)
    r = compose(ps, TMP / "out.png", 8.5, 0, "(a)", 300)
    assert (r["rows"], r["cols"]) == (2, 2) and r["size_cm"][0] == 8.5 and 5 < r["size_cm"][1] < 9, r
    import matplotlib.image as mpimg
    im = mpimg.imread(str(TMP / "out.png"))
    assert abs(im.shape[1] - 8.5 / 2.54 * 300) < 3
    compose(ps, TMP / "out.pdf", 17.8, 3, "", 300)
    assert (TMP / "out.pdf").stat().st_size > 1000
    try:
        import tkinter as tk
        tk.Tk().destroy()
    except Exception:  # noqa: BLE001
        print("gui skipped")
        return
    from mobility_tool import gui
    gui.CONFIG = TMP / "config.json"
    gui.CONFIG.write_text('{"overview_seen": true}', encoding="utf-8")
    errors = []
    gui._messagebox.showerror = lambda t, m, **k: errors.append(m)
    app = gui.App()
    app.sync = True
    try:
        w = app.open_figpanel()
        w.add(ps)
        w.add([ps[0]])                                              # no duplicates
        assert len(w.paths) == 3 and w.lb.get(0).startswith("(a)")
        w.lb.selection_set(2)
        w.move(-1)
        assert w.paths[1] == str(ps[2])
        r = w.preview()
        assert r["cols"] == 2
        w.width.set("单栏 8.5 cm")
        r = w.export(str(TMP / "exp.tif"))
        assert (TMP / "exp.tif").is_file() and r["size_cm"][0] == 8.5
        d = app.open_command("kmc-validate")                        # a command window adds its figure
        d.images = [ps[0]]
        d.img_var = tk.StringVar(value=ps[0].name)
        assert d.to_figpanel() is w
        assert not errors, errors
    finally:
        app.destroy()
    print("test_gui_figpanel ok")


if __name__ == "__main__":
    main()
