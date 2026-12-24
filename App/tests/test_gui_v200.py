# -*- coding: utf-8 -*-
"""v2.0.0 interface: new options among the main options (site-conf --conf-source / --extend-frames, film-kmc
--nondispersive / --no-auto-range, film-network --lambda-json / --temperatures), 2.0 entries in the news, result views
(film-kmc mobility range, film-network μ(T) fit, site-conf gas → film screening). Only the new parts are tested."""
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
    assert {"--conf-source", "--extend-frames"} <= GD.NEW_OPTS["site-conf"]
    assert {"--nondispersive", "--no-auto-range"} <= set(GD.KEY_OPTS["film-kmc"])
    assert {"--lambda-json", "--temperatures"} <= set(GD.KEY_OPTS["film-network"])
    assert sum(1 for n in GD.NEWS if n[0] == "2.0") == 3
    from mobility_tool import gui, gui_extras as GX
    gui.CONFIG = TMP / "config.json"
    gui.CONFIG.write_text('{"overview_seen": true}', encoding="utf-8")
    app = gui.App()
    app.sync = True
    try:
        d = app.open_command("site-conf")
        w = {f: (v.var if hasattr(v, "var") else v) for a, k, v, f in d.widgets}
        assert w["--conf-source"].get() == "gas"
        q = TMP / "site_conf.json"
        sg = {"sigma_static_corr_eV": 0.066, "sigma_dyn_eV": 0.09}
        se = {"sigma_static_corr_eV": 0.027, "sigma_dyn_eV": 0.05}
        q.write_text(json.dumps({"frames": 5, "conf_source": "env", "fits": {"TAPC": {
            "IP": {"b": 0.8, "R2": 0.3, "rmse_eV": 0.03, "n": 20},
            "model": {"IP": {"kind": "gauss", "sigma_static_eV": 0.027}}}},
            "screening": {"TAPC": {"IP": {"gas": sg, "env": se, "ratio_static": 0.41}}}}))
        GX.after_run(d, [q])
        assert d.conf_screening == ["TAPC IP 66 → 27 meV"], d.conf_screening
        d = app.open_command("film-kmc")
        q = TMP / "film_kmc.json"
        rep = {"mu": 1.2e-4, "low": 1.2e-4, "high": 3.8e-4, "extrapolated": 3.8e-4, "n_eff_sites": 1.0,
               "sigma_kT": 4.7, "converged": False}
        q.write_text(json.dumps({"rate": "mlj", "T": 300, "carriers": {"hole": [{"mu_inplane": 1.2e-4,
                                                                                  "mu_report": rep}]}}))
        GX.after_run(d, [q])
        assert len(d.res_rows) == 1 and d.res_rows[0][3] == "1.20e-04 – 3.80e-04" and d.kmc_small
        assert "mob_warn" in d.text.tag_names("1.0")
        d = app.open_command("film-network")
        q = TMP / "x_network.json"
        q.write_text(json.dumps({"carriers": {"hole": {"sizes": [{"L_A": 54, "sites": 250, "mu": 2e-4}], "mu_inf": 3e-4,
                                                       "converged": True,
                                                       "mu_T_fit": {"sigma_GDM_eV": 0.077, "Ea_arrhenius_eV": 0.2}}}}))
        GX.after_run(d, [q])
        assert d.net_mu_t and "77 meV" in d.net_mu_t[0]
    finally:
        app.destroy()
    print("test_gui_v200 ok")


if __name__ == "__main__":
    main()
