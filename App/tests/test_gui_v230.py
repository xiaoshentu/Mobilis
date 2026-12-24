# -*- coding: utf-8 -*-
"""v2.3.0 interface: film-units main options (--induction, --unit-lambda, --lambda-json), new marks, hints, file
filter and news; result view with the induction and unit-λ banners; the unit λ file is remembered for film-kmc.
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
    for f in ("--induction", "--unit-lambda", "--lambda-json"):
        assert f in GD.KEY_OPTS["film-units"] and f in GD.NEW_OPTS["film-units"]
    for f in ("--induction", "--induction-inner", "--unit-lambda", "--lambda-json", "--export-fragments"):
        assert ("film-units", f) in GD.FIELD_HINTS
    assert ("film-units", "--lambda-json") in GD.FILE_TYPES
    assert sum(1 for n in GD.NEWS if n[0] == "2.3") == 2
    from mobility_tool import gui, gui_extras as GX
    gui.CONFIG = TMP / "config.json"
    gui.CONFIG.write_text('{"overview_seen": true}', encoding="utf-8")
    app = gui.App()
    app.sync = True
    try:
        d = app.open_command("film-units")
        assert {"--induction", "--unit-lambda", "--export-fragments"} <= {f for a, k, v, f in d.widgets}
        q = TMP / "u.json"
        q.write_text(json.dumps({"units": {"TAPC": [[0], [1]]}, "induction": True, "report": {
            "TAPC:hole": {"units": 2, "population_mean": 0.99, "rms_J_intra_meV": 27.8, "median_gap_meV": 57,
                          "frac_localized": 0.63, "mean_E_ind_meV": -95.0, "sigma_E_ind_meV": 21.0,
                          "sigma_E_loc_static_meV": 40.0}},
            "unit_lambda": {"lambda_eV": {"TAPC": {"hole": [0.228, 0.211]}}}}), encoding="utf-8")
        lj = TMP / "u_lambda.json"
        lj.write_text("{}", encoding="utf-8")
        GX.after_run(d, [q, lj])
        assert d.units_induction == ["TAPC -95 meV (σ 21)"] and d.units_lambda == ["TAPC 0.228/0.211 eV"]
        assert app.config_data["film_last"]["lambda_json"].endswith("u_lambda.json")
        d = app.open_command("film-kmc")
        w = {f: v for a, k, v, f in d.widgets}
        v = w["--lambda-json"]
        assert str((v.var if hasattr(v, "var") else v).get()).endswith("u_lambda.json")
    finally:
        app.destroy()
    print("test_gui_v230 ok")


if __name__ == "__main__":
    main()
