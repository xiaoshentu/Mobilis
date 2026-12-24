# -*- coding: utf-8 -*-
"""v1.97.1 interface: site-conf --conf-model / --seed marked new among the main options, calibration table with the
model of the conformational term (map / gauss / none, none in a warning). Only the new parts are tested."""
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
    assert {"--conf-model", "--seed"} <= GD.NEW_OPTS["site-conf"]
    from mobility_tool import gui, gui_extras as GX
    gui.CONFIG = TMP / "config.json"
    gui.CONFIG.write_text('{"overview_seen": true}', encoding="utf-8")
    app = gui.App()
    app.sync = True
    try:
        d = app.open_command("site-conf")
        w = {f: (v.var if hasattr(v, "var") else v) for a, k, v, f in d.widgets}
        assert w["--conf-model"].get() == "auto"
        q = TMP / "site_conf.json"
        q.write_text(json.dumps({"frames": 5, "fits": {"NPB": {
            "IP": {"b": 0.8, "R2": 0.2, "rmse_eV": 0.03, "n": 20}, "EA": {"b": 0.9, "R2": 0.1, "rmse_eV": 0.04, "n": 20},
            "model": {"IP": {"kind": "gauss", "sigma_static_eV": 0.05}, "EA": {"kind": "none"}}}},
            "sigma": {"NPB": {"IP": {"sigma_total_eV": 0.06, "sigma_static_corr_eV": 0.05}}}}))
        GX.after_run(d, [q])
        assert len(d.res_rows) == 2 and d.conf_none == ["NPB EA"] and "mob_warn" in d.text.tag_names("1.0")
        assert d.res_rows[0][6] == "50"
    finally:
        app.destroy()
    print("test_gui_v1971 ok")


if __name__ == "__main__":
    main()
