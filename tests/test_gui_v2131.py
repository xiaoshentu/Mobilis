# -*- coding: utf-8 -*-
"""v2.13.1 interface: superseded commands hidden from the domain menus and the module overview by default and shown
with View → 显示已被取代的旧命令 (saved in the settings, menus rebuilt); main-path commands marked ★; mobility window
with --table (CSV filter, hint); English for all new texts. Only the new parts are tested."""
import os
import sys
import tempfile
from pathlib import Path

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(HERE))
os.environ.setdefault("MPLBACKEND", "Agg")
TMP = Path(tempfile.mkdtemp())


def labels_of(app):
    out = []
    bar = app.nametowidget(app["menu"])

    def walk(m):
        e = m.index("end")
        for i in range((-1 if e is None else e) + 1):           # a menu with one entry has index("end") == 0
            if m.type(i) in ("cascade", "command", "checkbutton"):
                out.append(m.entrycget(i, "label"))
            if m.type(i) == "cascade":
                walk(app.nametowidget(m.entrycget(i, "menu")))
    walk(bar)
    return out


def main():
    from mobility_tool import gui_domains as GD, i18n
    i18n.set_lang("en")
    for s in [GD.LEGACY_GROUP, "显示已被取代的旧命令"] + [GD.LABELS[c] for c in GD.LEGACY] + \
            [n[2] for n in GD.NEWS if n[0] == "2.13.1"] + \
            [v for (c, f), v in GD.FIELD_HINTS.items() if c == "mobility"]:
        assert not i18n._HAN.search(i18n.tr(s)), (s, i18n.tr(s))
    i18n.set_lang("zh")
    from mobility_tool import gui
    gui.CONFIG = TMP / "config.json"
    gui.CONFIG.write_text('{"overview_seen": true}', encoding="utf-8")
    app = gui.App()
    app.sync = True
    try:
        app.update()
        labs = labels_of(app)
        assert "显示已被取代的旧命令" in labs
        assert GD.LEGACY_GROUP not in labs
        assert not any(GD.LABELS["mobility2d"] in x for x in labs)
        assert any(x.startswith("★ " + GD.LABELS["tadf"]) for x in labs), [x for x in labs if "TADF" in x][:3]
        assert any(x.startswith(GD.LABELS["rraman"]) for x in labs)            # expert: no mark
        app._legacy_var.set(True)
        app.toggle_legacy()
        app.update()
        labs = labels_of(app)
        assert GD.LEGACY_GROUP in labs and any(GD.LABELS["morph"] in x for x in labs)
        import json
        assert json.loads(gui.CONFIG.read_text(encoding="utf-8"))["show_legacy"] is True
        ov = app.open_overview()
        app.update()
        texts = []

        def collect(w):
            for c in w.winfo_children():
                try:
                    texts.append(str(c.cget("text")))
                except Exception:  # noqa: BLE001
                    pass
                collect(c)
        collect(ov)
        assert any(GD.LABELS["morph"] in t for t in texts) and any(t.startswith("★ ") for t in texts)
        app._legacy_var.set(False)
        app.toggle_legacy()
        ov = app.open_overview()
        app.update()
        texts.clear()
        collect(ov)
        assert not any(GD.LABELS["morph"] in t for t in texts)
        d = app.open_command("mobility")
        flags = {f for a, k, v, f in d.widgets}
        assert {"--table", "--lam-e", "--lam-h", "--plot"} <= flags, flags
    finally:
        app.destroy()
    print("test_gui_v2131 ok")


if __name__ == "__main__":
    main()
