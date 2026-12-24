# -*- coding: utf-8 -*-
"""v1.75.0 interface: every command reachable from the menus, command windows (main options first, new options
marked, last values remembered, defaults restored, files of a run listed, figures switchable), the search window
(Ctrl+K), the "what is new" window, the EOM-CCSD / level comparison section of the IP/EA page and the e–h pair section
of the polarization page. Only the new parts are tested."""
import os
import sys
import tempfile
from pathlib import Path

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
sys.path.insert(0, ROOT)
os.environ["PYTHONIOENCODING"] = "utf-8"  # _WINENV
os.environ.setdefault("MOBILIS_LANG", "en")
os.environ.setdefault("MPLBACKEND", "Agg")

TMP = Path(tempfile.mkdtemp())


def check_tables():
    import argparse
    from mobility_tool import gui_domains as GD
    from mobility_tool.gui import CommandTab, _default_text
    subs = CommandTab._subparsers()
    known = {c for d in GD.DOMAINS for c in d.commands}
    missing = sorted(set(subs) - known - {"gui"})
    assert not missing, missing                                    # every command has a menu entry
    assert not [c for c in subs if c != "gui" and c not in GD.LABELS]
    for c in list(GD.KEY_OPTS) + list(GD.NEW_OPTS) + [r[1] for r in GD.NEWS]:
        assert c in subs, c
    for c, flags in GD.NEW_OPTS.items():                           # the new options exist (v1.72 polar / ipea too)
        have = {f for a in subs[c][0]._actions for f in a.option_strings}
        have.update(a.dest for a in subs[c][0]._actions if not a.option_strings)
        assert flags <= have, (c, flags - have)
    act = lambda **k: argparse.Action(**{"option_strings": ["--x"], "dest": "x", **k})  # noqa: E731
    assert _default_text(act(default=["D"], nargs="+")) == "D" and _default_text(act(default=None)) == ""
    assert CommandTab._kind(act(default=300.0, help="table temperature")) == "text"
    assert CommandTab._kind(argparse.Action([], "ion", help="ionic frequency job")) == "file"
    p = subs["isotope"][0]
    sub = next(x for x in p._actions if "--sub" in x.option_strings)
    assert "[" not in _default_text(sub)
    print("tables ok")


def check_gui():
    try:
        import tkinter as tk
    except ImportError:
        print("gui skipped (no tkinter)")
        return
    if sys.platform.startswith("linux") and not os.environ.get("DISPLAY"):
        print("gui skipped (no display)")
        return
    try:
        tk.Tk().destroy()
    except tk.TclError:
        print("gui skipped (no window)")
        return
    from mobility_tool import gui, gui_extras as GX
    gui.CONFIG = TMP / "config.json"
    gui.CONFIG.write_text('{"overview_seen": true}', encoding="utf-8")
    errors = []
    gui._messagebox.showerror = lambda t, m, **k: errors.append(f"{t}: {m}")
    gui._messagebox.showinfo = lambda *a, **k: None
    gui._messagebox.askyesno = lambda *a, **k: False
    app = gui.App()
    app.sync = True
    app.config_data["workdir"] = str(TMP)
    try:
        app.update()
        # menus: the new groups are there
        labels = []
        def walk(m):
            for i in range((m.index("end") or -1) + 1):
                if m.type(i) == "cascade":
                    labels.append(m.entrycget(i, "label"))
                    walk(app.nametowidget(m.entrycget(i, "menu")))
                elif m.type(i) == "command":
                    labels.append(m.entrycget(i, "label"))
        walk(app.nametowidget(app["menu"]))
        for want in ("玻璃化温度", "取向与形貌", "玻璃化温度 Tg：拟合…", "分子筛选与排序…", "查找功能…", "新功能导览…"):
            assert any(want in x for x in labels), want
        # command window: main options first, new options marked, list default without brackets
        d = app.open_command("isotope")
        boxes = []
        def frames_of(w):
            for c in w.winfo_children():
                if c.winfo_class() == "TLabelframe":
                    boxes.append(c.cget("text"))
                frames_of(c)
        frames_of(d)
        assert "常用参数" in boxes and any(b.startswith("其它可选参数") for b in boxes), boxes
        sub = next(v for a, k, v, f in d.widgets if f == "--sub")
        assert sub.get() == "D"
        fk = app.open_command("film-kmc")
        lab = []
        def labels_of(w):
            for c in w.winfo_children():
                if c.winfo_class() == "TLabel":
                    lab.append(str(c.cget("text")))
                labels_of(c)
        labels_of(fk)
        assert any("(新)" in x for x in lab)
        # remember / restore / defaults
        temps = next(v for a, k, v, f in d.widgets if f == "--temps")
        temps.set("200,300")
        GX.remember(app, "isotope", d.values())
        d.destroy()
        app._cmd_dialogs.pop("isotope", None)
        d2 = app.open_command("isotope")
        assert next(v for a, k, v, f in d2.widgets if f == "--temps").get() == "200,300"
        d2.reset_defaults()
        assert next(v for a, k, v, f in d2.widgets if f == "--temps").get() == "100,150,200,250,300"
        assert GX.recall(app, "isotope") == {}
        # a run: files listed, figure shown, output folder button enabled
        kv = app.open_command("kmc-validate")
        for a, k, v, f in kv.widgets:
            if f == "--quick":
                v.set(True)
            if f == "--out":
                v.var.set(str(TMP / "kv.csv"))
        kv.run()
        assert not errors, errors
        assert kv.images and str(kv.folder_btn.cget("state")) == "normal"
        assert "kv.csv" in kv.text.get("1.0", "end")
        assert GX.recall(app, "kmc-validate").get("quick") is True
        # search window
        s = app.open_search()
        s.q.set("tg")
        keys = [r[1] for r in s.found]
        assert keys[:2] and set(keys[:2]) == {"tg-fit", "tg-calib"}, keys[:4]
        s.q.set("玻璃化")
        assert "tg-fit" in [r[1] for r in s.found]
        s.q.set("ipea eom")
        assert s.found and s.found[0][1] == "ipea"
        s.q.set("tg fit")
        w = s.choose()
        assert w is app._cmd_dialogs["tg-fit"]
        s.q.set("基准")
        assert any(r[0] == "page" and r[1] == "基准/诊断" for r in s.found)
        # what is new
        n = app.open_news()
        assert len(n.rows) >= 15
        # IP/EA page: EOM-CCSD and level comparison sections build the ipea command line
        t = app.show_page("IP/EA")
        from mobility_tool.gui_extras import EmbeddedCommand
        assert t.text is not None
        ec = EmbeddedCommand(app, t._hl_parent, "ipea", ["--eom-ip", "--eom-ea", "--eom-ea-sign"], text=t.text)
        for a, k, v, f in ec.widgets:
            if f == "--eom-ip":
                v.set("ip.out")
        argv = ec.argv()
        assert argv[0] == "ipea" and argv[argv.index("--eom-ip") + 1] == "ip.out"
        app.data["reorg_dir"] = "R"
        assert t._ipea_dir() == ["--dir", "R"]
        # polarization page: pair section needs the crystal of the page
        pt = app.show_page("极化位点能")
        try:
            pt._pair_inputs()
            raise AssertionError("pair run without crystal accepted")
        except ValueError:
            pass
        pt.cif.var.set("x.cif")
        assert pt._pair_inputs() == ["--cif", "x.cif", "--pair"]
        # English interface: the search finds by English label
        gui.i18n.set_lang("en")
        try:
            assert "tg-fit" in [r[1] for r in GX.match(GX.search_entries(app), "glass transition")]
        finally:
            gui.i18n.set_lang("zh")
        assert not errors, errors
    finally:
        app.destroy()
    print("gui ok")


if __name__ == "__main__":
    check_tables()
    check_gui()
    print("test_gui_v175 ok")
