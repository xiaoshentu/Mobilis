# -*- coding: utf-8 -*-
"""v1.92.1 interface: refractive --lineshape / --td-shift among the main options (marked new) and shown in the title
of the dispersion plot. Only the new parts are tested."""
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
    assert {"--lineshape", "--td-shift"} <= GD.NEW_OPTS["refractive"] and "--td-shift" in GD.KEY_OPTS["refractive"]
    from mobility_tool import gui, gui_extras as GX
    gui.CONFIG = TMP / "config.json"
    gui.CONFIG.write_text('{"overview_seen": true}', encoding="utf-8")
    app = gui.App()
    app.sync = True
    try:
        d = app.open_command("refractive")
        w = {f: (v.var if hasattr(v, "var") else v) for a, k, v, f in d.widgets}
        assert w["--lineshape"].get() == "gauss"
        q = TMP / "r.json"
        q.write_text(json.dumps({"dispersion": [{"lambda_nm": L, "n_o": 1.8, "n_e": 1.7, "birefringence": -0.1,
                                                 "k_o": 0.0, "k_e": 0.0} for L in (400, 550, 700)],
                                 "sos": {"lineshape": "gauss", "td_shift_eV": -0.15}}))
        GX.after_run(d, [q])
        assert "-0.15" in d.res_sos and GX.T("高斯线形") in d.res_sos
    finally:
        app.destroy()
    print("test_gui_v1921 ok")


if __name__ == "__main__":
    main()
