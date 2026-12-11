# -*- coding: utf-8 -*-
"""Guided workflows (Help → 引导式流程): every step points to an existing page or command, steps are found from the
files of the output folder or ticked by hand (kept in the configuration), the first open step is the next one, and
"打开" opens the page or command window. Only the new parts are tested."""
import os
import sys
import tempfile
from pathlib import Path

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(HERE))
os.environ.setdefault("MPLBACKEND", "Agg")
TMP = Path(tempfile.mkdtemp())


def main():
    from mobility_tool.gui import CommandTab
    from mobility_tool.gui_guide import GUIDES, step_done_by_files
    subs = CommandTab._subparsers()
    for g in GUIDES:
        assert g["experiment"] and len(g["steps"]) >= 3
        for st in g["steps"]:
            if st[2] == "cmd":
                assert st[3] in subs, st
    film = next(g for g in GUIDES if g["key"] == "film")
    (TMP / "x_sites.csv").write_text("x")
    wf = next(st for st in film["steps"] if st[3] == "film-workflow")
    assert step_done_by_files(wf, [str(TMP)]).endswith("x_sites.csv")
    try:
        import tkinter as tk
        tk.Tk().destroy()
    except Exception:  # noqa: BLE001
        print("gui skipped")
        return
    from mobility_tool import gui, gui_extras as GX
    gui.CONFIG = TMP / "config.json"
    gui.CONFIG.write_text('{"overview_seen": true}', encoding="utf-8")
    errors = []
    gui._messagebox.showerror = lambda t, m, **k: errors.append(m)
    app = gui.App()
    app.sync = True
    app.config_data["workdir"] = str(TMP)
    try:
        pages = set(GX.page_names(app))
        for g in GUIDES:
            for st in g["steps"]:
                if st[2] == "page":
                    assert st[3] in pages, st
        w = app.open_guide()
        w.show(1)                                                   # film: workflow step found from x_sites.csv
        k = next(i for i, r in enumerate(w.rows) if r["step"][3] == "film-workflow")
        assert w.rows[k]["found"] and w.rows[k]["var"].get()
        assert w.next_step == 0                                     # film-setup still open
        w.toggle(0, True)
        w.toggle(1, True)
        assert w.next_step == next(i for i, r in enumerate(w.rows) if not r["var"].get())
        assert 0 in app.config_data["guide_done"]["film"]
        w.rows[0]["button"].invoke()                                # opens the film-setup command window
        app.update()
        assert any(isinstance(x, gui.CommandDialog) and x.cmd.get() == "film-setup" for x in app.winfo_children())
        w.show(5)
        w.rows[0]["button"].invoke()                                # IP/EA page
        assert app.open_guide() is w
        assert not errors, errors
    finally:
        app.destroy()
    print("test_gui_guide ok")


if __name__ == "__main__":
    main()


def check_faq():
    from mobility_tool.gui_guide import FAQ, faq_match
    assert len(FAQ) >= 10 and faq_match("") == list(range(len(FAQ)))
    assert any("Tg" in FAQ[i][0] for i in faq_match("Tg"))
    try:
        import tkinter as tk
        tk.Tk().destroy()
    except Exception:  # noqa: BLE001
        return
    from mobility_tool import gui
    from mobility_tool.gui import CommandTab
    subs = CommandTab._subparsers()
    for q, a, act in FAQ:
        if act and act[0] == "cmd":
            assert act[1] in subs, act
    gui.CONFIG = TMP / "config2.json"
    gui.CONFIG.write_text('{"overview_seen": true}', encoding="utf-8")
    app = gui.App()
    app.sync = True
    try:
        w = app.open_faq()
        w.q.set("Tg")
        assert w.shown and "Tg" in FAQ[w.current][0]
        d = w.do_action()                                           # opens tg-calib
        assert d is not None and d.cmd.get() == "tg-calib"
        w.q.set("")
        for k in range(len(w.shown)):
            w.lb.selection_clear(0, "end")
            w.lb.selection_set(k)
            w.show()
        assert app.open_faq() is w
    finally:
        app.destroy()
    print("faq ok")


check_faq()
