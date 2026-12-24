# -*- coding: utf-8 -*-
"""v2.1.0 interface: film-units in the film mobility group with its main options and result view (units table,
split / keep banners), --ion-multipoles among the main options of site-disorder and film-sites, calibration view of
film-couplings, news entries. Only the new parts are tested."""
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
    assert "--ion-multipoles" in GD.KEY_OPTS["site-disorder"] and "--ion-multipoles" in GD.KEY_OPTS["film-sites"]
    assert "--units" in GD.KEY_OPTS["film-units"] and GD.LABELS["film-units"]
    assert sum(1 for n in GD.NEWS if n[0] == "2.1") == 3
    assert "film-units" in str(GD._RAW)
    from mobility_tool import gui, gui_extras as GX
    gui.CONFIG = TMP / "config.json"
    gui.CONFIG.write_text('{"overview_seen": true}', encoding="utf-8")
    app = gui.App()
    app.sync = True
    try:
        d = app.open_command("film-units")
        q = TMP / "film_units.json"
        q.write_text(json.dumps({"units": {"TAPC": [[0], [1]]}, "report": {
            "TAPC:hole": {"units": 2, "population_mean": 0.99, "rms_J_intra_meV": 27.8, "median_gap_meV": 57,
                          "frac_localized": 0.63},
            "TAPC:electron": {"units": 2, "population_mean": 0.9, "rms_J_intra_meV": 40.0, "median_gap_meV": 20,
                              "frac_localized": 0.2}}}))
        s_ = TMP / "film_units_sites.csv"
        s_.write_text("frame,res,mol\n", encoding="utf-8")
        GX.after_run(d, [q, s_])
        assert len(d.res_rows) == 2 and d.units_split and d.units_keep
        assert app.config_data["film_last"]["sites"].endswith("film_units_sites.csv")
        d = app.open_command("film-couplings")
        q = TMP / "cpl.json"
        q.write_text(json.dumps({"calibration": {"hole": {"k": 1.6}, "advice": {
            "hole": {"k": 1.6, "k_median": 1.55, "R2": 0.8, "n": 18, "quality": "good", "outliers": [], "advice": []},
            "electron": {"k": 0.4, "k_median": 1.0, "R2": -0.5, "n": 18, "quality": "poor",
                         "outliers": [{"pair": 3}], "advice": ["outliers"]}}}}))
        GX.after_run(d, [q])
        assert len(d.res_rows) == 2 and d.calib_poor and "mob_warn" in d.text.tag_names("1.0")
        d = app.open_command("site-disorder")
        assert "--ion-multipoles" in {f for a, k, v, f in d.widgets}
    finally:
        app.destroy()
    print("test_gui_v210 ok")


if __name__ == "__main__":
    main()
