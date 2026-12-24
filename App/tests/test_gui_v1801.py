# -*- coding: utf-8 -*-
"""v1.80.1 interface: result view of film-kmc-mc (μ(n) table, single-carrier μ and Coulomb / exclusion ratio),
film files and λ1 / λ2 of film-lambda filled into film-kmc, film-network and film-kmc-mc (per carrier, never over a
typed value). Only the new parts are tested."""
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
    from mobility_tool import gui_extras as GX
    js = {"species": {"HOST": {"hole": {"lambda1_eV": 0.1, "lambda2_eV": 0.12}, "electron": {"notes": []}},
                      "DOP": {"hole": {"lambda1_eV": 0.2, "lambda2_eV": 0.22},
                              "electron": {"lambda1_eV": 0.3, "lambda2_eV": 0.31}}}}
    assert GX._lam_split_text(js, "hole") == "HOST=0.1000,0.1200 DOP=0.2000,0.2200"
    assert GX._lam_split_text(js, "electron") == "DOP=0.3000,0.3100"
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
        sites, pairs, lj = TMP / "f_sites.csv", TMP / "f_pairs.csv", TMP / "film_lambda.json"
        for f in (sites, pairs):
            f.write_text("x")
        lj.write_text(json.dumps(js))
        GX.after_run(app.open_command("film-workflow"), [sites, pairs])
        GX.after_run(app.open_command("film-lambda"), [lj])
        d = app.open_command("film-kmc-mc")
        w = {f: (v.var if hasattr(v, "var") else v) for a, k, v, f in d.widgets}
        assert w["--sites"].get() == str(sites) and w["--pairs"].get() == str(pairs)
        assert w["--lam-split"].get() == "HOST=0.1000,0.1200 DOP=0.2000,0.2200"
        w["--carrier"].set("electron")                               # follows the carrier
        assert w["--lam-split"].get() == "DOP=0.3000,0.3100"
        w["--lam-split"].set("DOP=1,1")                              # a typed value is kept
        w["--carrier"].set("hole")
        assert w["--lam-split"].get() == "DOP=1,1"
        k = app.open_command("film-kmc")
        wk = {f: (v.var if hasattr(v, "var") else v) for a, kk, v, f in k.widgets}
        assert wk["--lambda-json"].get() == str(lj)
        # result view
        out = TMP / "f_mc_hole.json"
        out.write_text(json.dumps({"mu_single_cm2_Vs": 1e-3, "rows": [
            {"fraction": 0.001, "carriers": 1, "coulomb": None, "exclusion": {"mu_cm2_Vs": 1e-3}, "mean_field": 1e-3},
            {"fraction": 0.03, "carriers": 30, "coulomb": {"mu_cm2_Vs": 5e-4, "mu_err": 1e-4},
             "exclusion": {"mu_cm2_Vs": 1e-3}, "mean_field": 1.1e-3}]}))
        GX.after_run(d, [out])
        assert len(d.res_rows) == 2 and d.res_rows[0][2] == "—" and d.res_rows[1][2].startswith("0.0005"), d.res_rows
        top = d.text.get("1.0", "2.0")
        assert "0.50" in top and "mob_warn" in d.text.tag_names("1.0"), top
    finally:
        app.destroy()
    print("test_gui_v1801 ok")


if __name__ == "__main__":
    main()
