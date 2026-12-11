# -*- coding: utf-8 -*-
"""v1.94.1 / v1.95.1 interface: adp-disorder (σ table, σ/J̄ banner, "run tlt with σ/J̄"), tlt-map (anisotropy table,
frustrated loop in red, --adp-json filled from the CIF folder), tlt --optcond view, fet-check (r factor, warnings),
mu-t (fits and comparisons), CIF / table filters, error advice for a CIF without U_ij; site-disorder / film-sites
--multipoles accept itp. Only the new parts are tested."""
import json
import os
import sys
import tempfile
from pathlib import Path

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(HERE))
os.environ.setdefault("MPLBACKEND", "Agg")
TMP = Path(tempfile.mkdtemp())


def W(d):
    return {(f or a.dest): (v.var if hasattr(v, "var") else v) for a, k, v, f in d.widgets}


def main():
    from mobility_tool import gui_domains as GD, errorhelp as EH
    assert {"--optcond", "--omega-max"} <= GD.NEW_OPTS["tlt"] and "--density" in GD.NEW_OPTS["dp"]
    h = EH.diagnose("ValueError: x.cif: no anisotropic displacement parameters (_atom_site_aniso_U_11 …) in the CIF")
    assert h and "U_ij" in h[0]["why"]
    from mobility_tool import gui, gui_extras as GX
    gui.CONFIG = TMP / "config.json"
    gui.CONFIG.write_text('{"overview_seen": true}', encoding="utf-8")
    app = gui.App()
    app.sync = True
    try:
        cif = TMP / "rub.cif"
        cif.write_text("x")
        d = app.open_command("adp-disorder")
        ent = next(v for a, k, v, f in d.widgets if a.dest == "cif")
        assert any("*.cif" in p for _, p in ent.filetypes)
        W(d)["cif"].set(str(cif))
        adp = {"cif": str(cif), "groups": [{"id": 1, "hole": {"J0_meV": 80.0, "sigma_meV": 30.0, "sigma_lib_meV": 15.0,
                                                               "sigma_lin_meV": 28.0, "shares": {"T_long": 0.5, "R_normal": 0.3}}}],
               "summary": {"hole": {"sigma_over_J": 0.4, "sigma_over_J_lib": 0.2, "sigma_over_J_mid": 0.283}},
               "tlt": {"hole": {"mu_upper_sigma": 3.0, "mu_lower_sigma": 8.0}}}
        q = TMP / "rub_adp.json"
        q.write_text(json.dumps(adp))
        GX.after_run(d, [q])
        assert len(d.res_rows) == 1 and app.config_data["adp_last"]["sigma"]["hole"] == 0.283
        t = GX.tlt_from_adp(app, "hole")
        assert W(t)["--sigma"].get() == "0.283" and W(t)["cif"].get() == str(cif)
        oc = TMP / "rub_optcond_hole.json"
        oc.write_text(json.dumps({"omega_THz": [0, 1, 2], "mu_omega": [1, 2, 1], "peak_THz": 1.0, "displaced_drude": True}))
        GX.after_run(t, [oc])
        assert t.optcond_peak == 1.0
        m = app.open_command("tlt-map")
        W(m)["cif"].set(str(cif))
        assert W(m)["--adp-json"].get() == str(q)
        tm = TMP / "rub_tltmap.json"
        tm.write_text(json.dumps({"carriers": {"hole": {"map": {"J_a": 80, "J_b": 40, "J_c": -40, "J_bar": 60, "theta": 1.9,
                                                                 "phi": 0.5, "loop": True, "frustrated": True},
                                                         "tlt": {"gain_ideal": 3.1, "gain_unfrustrated": 2.0,
                                                                 "actual": {"mu_mean": 4.0}}}}}))
        GX.after_run(m, [tm])
        assert m.tltmap_frustrated and "mob_warn" in m.text.tag_names("1.0")
        f = app.open_command("fet-check")
        fj = TMP / "dev_fet.json"
        fj.write_text(json.dumps({"mu_claimed": 10.0, "r": 0.3, "mu_eff": 3.0, "Vth": -5.0, "warnings": ["kink"],
                                  "tlm": {"Rc_W_ohm_cm": 2e3, "mu_intrinsic": 5.0}}))
        GX.after_run(f, [fj])
        assert f.fet_warn == 1 and len(f.res_rows) == 6
        u = app.open_command("mu-t")
        uj = TMP / "mu_t.json"
        uj.write_text(json.dumps({"series": [{"name": "calc", "kind": "calc", "fit": {"n": 1.5, "Ea_eV": 0.0, "signature": "band-like"}},
                                             {"name": "exp", "kind": "exp", "fit": {"n": -1, "Ea_eV": 0.05, "signature": "activated"}}],
                                  "comparisons": [{"calc": "calc", "exp": "exp", "delta_n": 2.5, "delta_Ea_meV": -50,
                                                   "same_signature": False}]}))
        GX.after_run(u, [uj])
        assert u.mut_diff == 1 and len(u.res_rows) == 2
        for c in ("site-disorder", "film-sites"):
            dd = app.open_command(c)
            e = [v for a, k, v, f_ in dd.widgets if f_ == "--multipoles"]
            assert not e or not hasattr(e[0], "filetypes") or any("*.itp" in p for _, p in e[0].filetypes)
    finally:
        app.destroy()
    print("test_gui_v1941 ok")


if __name__ == "__main__":
    main()
