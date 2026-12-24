# -*- coding: utf-8 -*-
"""v1.79.1 interface: mlj2 / --lam-split in film-kmc and film-network, per-residue --multipoles in site-disorder and
film-sites (main options, marked new, several RES=FILE values on one line). Only the new parts are tested."""
import os
import sys
import tempfile
from pathlib import Path

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(HERE))
os.environ.setdefault("MPLBACKEND", "Agg")
TMP = Path(tempfile.mkdtemp())


def main():
    from mobility_tool import gui_domains as GD
    for c, f in (("film-kmc", "--lam-split"), ("film-network", "--lam-split"), ("site-disorder", "--multipoles"),
                 ("film-sites", "--multipoles")):
        assert f in GD.KEY_OPTS[c] and f in GD.NEW_OPTS[c], (c, f)
    try:
        import tkinter as tk
        tk.Tk().destroy()
    except Exception:  # noqa: BLE001
        print("gui skipped")
        return
    from mobility_tool import gui
    gui.CONFIG = TMP / "config.json"
    gui.CONFIG.write_text('{"overview_seen": true}', encoding="utf-8")
    app = gui.App()
    app.sync = True
    try:
        d = app.open_command("site-disorder")
        for a, k, v, f in d.widgets:
            if f == "--multipoles":
                (v.var if hasattr(v, "var") else v).set("TMBT=t.punch HOST=h.punch")
            elif a.required or not a.option_strings:
                (v.var if hasattr(v, "var") else v).set("X=x" if f == "--species" else "x")
        argv = d.argv()
        i = argv.index("--multipoles")
        assert argv[i + 1:i + 3] == ["TMBT=t.punch", "HOST=h.punch"], argv
        k = app.open_command("film-kmc")
        rate = next(v for a, kk, v, f in k.widgets if f == "--rate")
        assert "mlj2" in [str(c) for a, kk, v, f in k.widgets if f == "--rate" for c in a.choices]
        rate.set("mlj2")
    finally:
        app.destroy()
    print("test_gui_v1791 ok")


if __name__ == "__main__":
    main()
