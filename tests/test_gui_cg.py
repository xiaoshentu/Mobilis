# -*- coding: utf-8 -*-
"""Coarse-graining and force-field commands in the interface: menu group, bead table of cg-map, bonded parameter table
of cg-bonded (bimodal warning), cg-ibi figures (target g(r), U(r), RDF deviation per iteration) and the cg-map →
cg-bonded / cg-ibi → next cg-ibi file chain. Only the new parts are tested."""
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
    from mobility_tool import gui_domains as GD
    assert {"cg-map", "cg-bonded", "cg-ibi", "ff-charges"} <= {c for d in GD.DOMAINS for c in d.commands}
    from mobility_tool.gui_extras import _ranges
    assert _ranges([1, 2, 3, 5, 7, 8]) == "1-3,5,7-8"
    try:
        import tkinter as tk
        tk.Tk().destroy()
    except Exception:  # noqa: BLE001
        print("gui skipped")
        return
    from mobility_tool import gui, gui_extras as GX
    gui.CONFIG = TMP / "config.json"
    gui.CONFIG.write_text('{"overview_seen": true}', encoding="utf-8")
    app = gui.App()
    app.sync = True
    try:
        d = app.open_command("cg-map")
        labels = [str(c.cget("text")) for c in GX._walk(d) if c.winfo_class() == "TLabel"]
        assert any("MD" in x for x in labels)                         # hint beside the positional structure
        mp, gro = TMP / "m_mapping.json", TMP / "m.gro"
        mp.write_text(json.dumps({"beads": [{"name": "B1", "atoms": [0, 1, 2, 3, 4, 5], "mass": 72.0, "type": "R"},
                                            {"name": "B2", "atoms": [6, 8], "mass": 28.0, "type": "C"}]}))
        gro.write_text("x")
        GX.after_run(d, [mp, gro])
        assert d.res_rows[0][4] == "1-6" and d.res_rows[1][4] == "7,9"
        b = app.open_command("cg-bonded")
        wb = {f: (v.var if hasattr(v, "var") else v) for a, k, v, f in b.widgets}
        assert wb["--mapping"].get() == str(mp) and wb["--gro"].get() == str(gro)
        bj = TMP / "m_bonded.json"
        bj.write_text(json.dumps({"bonds": [{"i": 0, "j": 1, "r0_nm": 0.35, "k_kJ_nm2": 5000, "bimodal": True}],
                                  "angles": []}))
        GX.after_run(b, [bj])
        assert len(b.res_rows) == 1 and "mob_warn" in b.text.tag_names("1.0")
        i = app.open_command("cg-ibi")
        wi = {f: (v.var if hasattr(v, "var") else v) for a, k, v, f in i.widgets}
        assert wi["--mapping"].get() == str(mp) and wi["--target"].get() == str(gro)
        i.rundir = str(TMP)
        (TMP / "cg_ibi").mkdir()
        st = {"r_A": [1, 2, 3], "target": {"R-R": [0, 1, 1]}, "U": {"R-R": [5, 0, 0]}, "iteration": 2,
              "history": [{"iteration": 1, "rdf_error": {"R-R": 0.2}}, {"iteration": 2, "rdf_error": {"R-R": 0.199}}]}
        (TMP / "cg_ibi" / "ibi_state.json").write_text(json.dumps(st))
        GX.after_run(i, [])                                           # state found in the output folder
        assert i.ibi_iteration == 2 and len(i.plot.fig.axes) == 3
        assert "不再下降" in i.text.get("1.0", "2.0") or "no longer" in i.text.get("1.0", "2.0")
        assert wi["--state"].get().endswith("ibi_state.json") and not wi["--mapping"].get()   # next iteration
    finally:
        app.destroy()
    print("test_gui_cg ok")


if __name__ == "__main__":
    main()
