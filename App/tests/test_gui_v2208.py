# -*- coding: utf-8 -*-
"""v2.20.8 interface: film-network --fields among the main options, result table of μ(F), renamed ref-pairs dialog.
Only the new parts are tested."""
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
    assert "--fields" in GD.NEW_OPTS["film-network"] and "--fields" in GD.KEY_OPTS["film-network"]
    assert "ref-pairs" in GD.LABELS and "votca-pairs" not in GD.LABELS
    from mobility_tool import gui, gui_extras as GX
    gui.CONFIG = TMP / "config.json"
    gui.CONFIG.write_text('{"overview_seen": true}', encoding="utf-8")
    app = gui.App()
    app.sync = True
    try:
        assert app.open_command("ref-pairs")
        d = app.open_command("film-network")
        assert "--fields" in [f for _, _, _, f in d.widgets]
        q = TMP / "x_network.json"
        mu_f = [{"F": 0.0, "mu": 1e-5, "ratio": 1.0}, {"F": 4.13e5, "mu": 1.7e-5, "ratio": 1.7}]
        q.write_text(json.dumps({"carriers": {"hole": {
            "sizes": [{"L_A": 54, "sites": 250, "mu": 1e-5}], "mu_inf": 1e-5, "converged": True, "mu_F": mu_f,
            "beta_PF": {"beta_cm_V_half": 2.4e-3, "mu0_extrapolated": 1e-5}}}}), encoding="utf-8")
        GX.after_run(d, [q])

        def texts(w):
            out = []
            for c in w.winfo_children():
                try:
                    out.append(str(c.cget("text")))
                except Exception:  # noqa: BLE001
                    pass
                if c.winfo_class() == "Treeview":
                    out += [str(v) for i in c.get_children() for v in c.item(i, "values")]
                out += texts(c)
            return out
        seen = " ".join(texts(d.win if hasattr(d, "win") else d)) + d.text.get("1.0", "end")
        assert "4.13e+05" in seen and "1.70" in seen and "2.40e-03" in seen, seen[-800:]
    finally:
        app.destroy()
    print("test_gui_v2208 ok")


if __name__ == "__main__":
    main()
