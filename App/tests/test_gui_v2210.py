# -*- coding: utf-8 -*-
"""v2.21.0 interface: measuring conditions of film-network and film-workflow, their result tables, notes of the optional
conformational model. Only the new parts are tested."""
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
    new = {"--experiment", "--thickness", "--voltages", "--density", "--eps-r", "--tof-films"}
    assert new <= GD.NEW_OPTS["film-network"] and new <= set(GD.KEY_OPTS["film-network"])
    assert {"film-network", "film-kmc", "site-conf", "film-workflow"} == {c for v, c, _ in GD.NEWS if v == "2.21.0"}
    from mobility_tool import gui, gui_extras as GX
    from mobility_tool._i18n_table import ZH_EN
    assert all(d in ZH_EN for v, _, d in GD.NEWS if v == "2.21.0")
    gui.CONFIG = TMP / "config.json"
    gui.CONFIG.write_text('{"overview_seen": true}', encoding="utf-8")
    app = gui.App()
    app.sync = True
    try:
        d = app.open_command("film-workflow")
        w = {f: v for _, _, v, f in d.widgets}
        assert {"--experiment", "--thickness", "--voltages", "--conf-dir", "--conf-model"} <= set(w)
        assert str(w["--conf-dir"].get()).strip() == "" and w["--conf-model"].get() == "auto"      # off by default
        d = app.open_command("site-conf")
        assert {f: v for _, _, v, f in d.widgets}["--conf-model"].get() == "auto"
        d = app.open_command("film-network")
        assert new <= {f for _, _, _, f in d.widgets}
        q = TMP / "x_network.json"
        cond = [{"V": 50.0, "F": 4.17e5, "density_cm3": 5.8e15, "mu": 5.43e-5, "mu_single": 5.41e-5, "ln_se": 0.28}]
        tof = {"rows": [{"F": 4.17e5, "mu_tangent": 6.1e-5, "mu_half": 4.2e-5, "slopes": [-0.72, -1.55]}]}
        q.write_text(json.dumps({"carriers": {"hole": {
            "sizes": [{"L_A": 54, "sites": 250, "mu": 1e-5}], "mu_inf": 1e-5, "converged": True, "conditions": cond,
            "tof": tof}}}), encoding="utf-8")
        GX.after_run(d, [q])

        def texts(x):
            out = []
            for c in x.winfo_children():
                if c.winfo_class() == "Treeview":
                    out += [str(v) for i in c.get_children() for v in c.item(i, "values")]
                out += texts(c)
            return out
        seen = " ".join(texts(d.win if hasattr(d, "win") else d))
        assert all(x in seen for x in ("5.8e+15", "5.43e-05", "6.1e-05", "-0.72 / -1.55")), seen[-800:]
    finally:
        app.destroy()
    print("test_gui_v2210 ok")


if __name__ == "__main__":
    main()
