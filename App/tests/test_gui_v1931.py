# -*- coding: utf-8 -*-
"""v1.93.1 interface: bench-ref exp4 (experimental reference values with sources): --dataset / --detail marked new,
comparison table with values outside the measured range in red, sources table of --detail --write, Help entry for the
reference table document. Only the new parts are tested."""
import json
import os
import sys
import tempfile
from pathlib import Path

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(HERE))
os.environ.setdefault("MPLBACKEND", "Agg")
TMP = Path(tempfile.mkdtemp())


def main():
    from mobility_tool import gui_domains as GD, gui_extras as GX
    assert {"--dataset", "--detail"} <= GD.NEW_OPTS["bench-ref"] and "--detail" in GD.KEY_OPTS["bench-ref"]
    assert GX.REF_DOC.is_file(), GX.REF_DOC
    from mobility_tool import gui
    gui.CONFIG = TMP / "config.json"
    gui.CONFIG.write_text('{"overview_seen": true}', encoding="utf-8")
    app = gui.App()
    app.sync = True
    try:
        labels = []

        def walk(m):
            for i in range((m.index("end") or -1) + 1):
                if m.type(i) in ("cascade", "command"):
                    labels.append(m.entrycget(i, "label"))
                if m.type(i) == "cascade":
                    walk(app.nametowidget(m.entrycget(i, "menu")))
        walk(app.nametowidget(app["menu"]))
        assert any(gui.T("实验参考值表") in x for x in labels)
        d = app.open_command("bench-ref")
        q = TMP / "bench_ref.json"
        q.write_text(json.dumps({"Tg_C": {"rows": [
            {"name": "TAPC", "mobilis": 80.0, "exp": 78.0, "lit_sim": None, "exp_range": [76, 82], "in_range": True},
            {"name": "NPB", "mobilis": 120.0, "exp": 96.0, "lit_sim": None, "exp_range": [95, 100], "in_range": False}],
            "vs_exp": {"n": 2}, "vs_lit_sim": {}, "lit_sim_vs_exp": {}}}))
        GX.after_run(d, [q])
        assert d.ref_outside == 1 and len(d.res_rows) == 2 and "mob_warn" in d.text.tag_names("1.0")
        tv = d._res_table.winfo_children()[0]
        assert "mob_out" in tv.item(tv.get_children()[1], "tags")
        s = TMP / "ref_exp4_sources.csv"
        s.write_text("name,quantity,value,lo,hi,source\nTAPC,Tg_C,78,76,82,ref A\n", encoding="utf-8")
        GX.after_run(d, [s])
        assert d.res_rows[0][4] == "ref A"
    finally:
        app.destroy()
    print("test_gui_v1931 ok")


if __name__ == "__main__":
    main()
