# -*- coding: utf-8 -*-
"""v1.77.1 interface: result views of state-track (root-flip banner), diabat (diabatic states / couplings table) and
film-network (μ vs box size, convergence banner); film files of film-workflow filled into later forms; distributed
multipoles on the polarization page. Only the new parts are tested."""
import json
import os
import sys
import tempfile
import time
from pathlib import Path

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
sys.path.insert(0, ROOT)
os.environ["PYTHONIOENCODING"] = "utf-8"  # _WINENV
os.environ.setdefault("MPLBACKEND", "Agg")

TMP = Path(tempfile.mkdtemp())


def check_tables():
    from mobility_tool import gui_domains as GD
    from mobility_tool.gui import CommandTab
    subs = CommandTab._subparsers()
    for c in ("polar", "morph"):
        have = {f for a in subs[c][0]._actions for f in a.option_strings}
        assert "--multipoles" in have and "--multipoles" in GD.NEW_OPTS[c], c
    print("tables ok")


def check_gui():
    try:
        import tkinter as tk
        tk.Tk().destroy()
    except Exception:  # noqa: BLE001
        print("gui skipped (no window)")
        return
    from mobility_tool import gui, gui_extras as GX
    gui.CONFIG = TMP / "config.json"
    gui.CONFIG.write_text('{"overview_seen": true}', encoding="utf-8")
    errors = []
    gui._messagebox.showerror = lambda t, m, **k: errors.append(f"{t}: {m}")
    gui._messagebox.showinfo = lambda *a, **k: None
    app = gui.App()
    app.sync = True
    app.config_data["workdir"] = str(TMP)
    try:
        app.update()
        # state-track: root flip banner
        d = app.open_command("state-track")
        f = TMP / "opt_track.json"
        f.write_text(json.dumps({"flips": [{"step": 4}], "restart": {"file": "re.gjf", "step": 3, "root": 2}}))
        GX.after_run(d, [f])
        top = d.text.get("1.0", "3.0")
        assert "re.gjf" in top and "mob_warn" in d.text.tag_names("1.0"), top
        f.write_text(json.dumps({"flips": []}))
        GX.after_run(d, [f])
        assert "mob_ok" in d.text.tag_names("1.0")
        # diabat: table of diabatic states and couplings
        d = app.open_command("diabat")
        f = TMP / "x_diabat.json"
        f.write_text(json.dumps({"methods": {"fcd": {"E_diabatic_eV": [3.0, 3.4], "delta_q_diabatic": [0.02, 1.9],
                                                     "couplings": [{"i": 1, "j": 2, "V_meV": 85.0}]}},
                                 "two_state_fcd_meV": 80.0}))
        GX.after_run(d, [f])
        assert len(d.res_rows) == 4 and "85.0" in d.res_rows[2][2] and "电荷转移" in d.res_rows[1][3], d.res_rows
        GX.after_run(d, [f])                                         # a second run replaces the table
        # film-workflow files reach film-network; network view warns when not converged
        sites, pairs = TMP / "f_sites.csv", TMP / "f_pairs.csv"
        sites.write_text("x"), pairs.write_text("x")
        w = app.open_command("film-workflow")
        GX.after_run(w, [sites, pairs])
        n = app.open_command("film-network")
        vals = {f: v.var.get() for a, k, v, f in n.widgets if f in ("--sites", "--pairs")}
        assert vals == {"--sites": str(sites), "--pairs": str(pairs)}, vals
        f = TMP / "f_network.json"
        f.write_text(json.dumps({"carriers": {"hole": {"sizes": [{"L_A": 80, "sites": 1000, "mu": 1e-3}],
                                                       "mu_inf": 2e-3, "converged": False}}}))
        GX.after_run(n, [f])
        assert "--sizes" in n.text.get("1.0", "2.0") and len(n.res_rows) == 2
        # polarization page: multipoles field goes into the pair command line
        pt = app.show_page("极化位点能")
        pt.cif.var.set("x.cif")
        pt.q_mp.var.set("m.punch")
        assert pt._pair_inputs() == ["--cif", "x.cif", "--pair"]   # e–h binding: no multipoles
        assert not errors, errors
    finally:
        app.destroy()
    print("gui ok")


if __name__ == "__main__":
    t0 = time.time()
    check_tables()
    check_gui()
    print(f"test_gui_v1771 ok ({time.time() - t0:.0f} s)")
