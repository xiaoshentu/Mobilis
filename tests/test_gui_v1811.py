# -*- coding: utf-8 -*-
"""v1.81.1 interface: refractive window (new options first and marked) and its result view (n_o / n_e dispersion and
depth profile drawn from the JSON, n at 550 nm on top). Only the new parts are tested."""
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
    from mobility_tool.gui import CommandTab
    have = {f for a in CommandTab._subparsers()["refractive"][0]._actions for f in a.option_strings}
    assert GD.NEW_OPTS["refractive"] <= have and set(GD.KEY_OPTS["refractive"]) <= have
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
        d = app.open_command("refractive")
        q = TMP / "refractive.json"
        q.write_text(json.dumps({"E0_eV": 3.5, "dispersion": [
            {"lambda_nm": L, "n_o": 1.7 + 50 / L, "n_e": 1.6 + 40 / L, "birefringence": -0.1} for L in (400, 550, 700)],
            "depth_profile": [{"z0": z, "z1": z + 10, "n_o": 1.75, "n_e": 1.65} for z in (0, 10, 20)]}))
        GX.after_run(d, [q])
        assert d.res_plot == (3, 3) and len(d.plot.fig.axes) == 2
        top = d.text.get("1.0", "2.0")
        assert "550" in top and "1.791" in top, top
        q.write_text(json.dumps({"n_o": 1.7}))                      # no dispersion, no profile: nothing drawn
        GX.after_run(d, [q])
    finally:
        app.destroy()
    print("test_gui_v1811 ok")


if __name__ == "__main__":
    main()
