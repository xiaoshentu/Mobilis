# -*- coding: utf-8 -*-
"""v1.87.1 interface: cg-speedup / cg-backmap / gsp / tsl in the menus with result views, CG files filled into
film-setup when --cg is ticked, back-mapped film filled into theta / refractive, k(λ) on the refractive plot.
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
    assert {"cg-speedup", "cg-backmap", "gsp", "tsl"} <= {c for d in GD.DOMAINS for c in d.commands}
    try:
        import tkinter as tk
        tk.Tk().destroy()
    except Exception:  # noqa: BLE001
        print("gui skipped")
        return
    from mobility_tool import gui, gui_extras as GX
    gui.CONFIG = TMP / "config.json"
    gui.CONFIG.write_text('{"overview_seen": true}', encoding="utf-8")
    errors = []
    gui._messagebox.showerror = lambda t, m, **k: errors.append(m)
    app = gui.App()
    app.sync = True
    try:
        # CG chain into film-setup
        mp, itp = TMP / "m_mapping.json", TMP / "m.itp"
        mp.write_text(json.dumps({"beads": []}))
        itp.write_text("x")
        bj = TMP / "m_bonded.json"
        bj.write_text(json.dumps({"bonds": [], "angles": []}))
        GX.after_run(app.open_command("cg-map"), [mp])
        GX.after_run(app.open_command("cg-bonded"), [bj])
        sp = app.open_command("cg-speedup")
        sj = TMP / "x_speedup.json"
        sj.write_text(json.dumps({"speedup": 4.2, "D_aa_A2_ps": 0.01, "D_cg_A2_ps": 0.042}))
        GX.after_run(sp, [sj])
        assert "4.20" in sp.text.get("1.0", "2.0")
        fs = app.open_command("film-setup")
        w = {f: (v.var if hasattr(v, "var") else v) for a, k, v, f in fs.widgets}
        assert not w["--guest-itp"].get()                           # all-atom film: nothing filled
        w["--cg"].set(True)
        assert w["--guest-itp"].get() == str(itp) and w["--guest-geom"].get() == str(mp)
        assert float(w["--speedup"].get()) == 4.2
        # back-mapping: table, next steps, relax.gro into theta
        bm = app.open_command("cg-backmap")
        bm.rundir = str(TMP)
        (TMP / "backmap").mkdir()
        (TMP / "backmap" / "backmap.json").write_text(json.dumps({"molecules": 100, "rmsd_mean_A": 0.4,
                                                                   "rmsd_max_A": 2.0, "clashing_molecules": 3,
                                                                   "per_species": {"HOS": {"n": 90, "conformers": 12}}}))
        (TMP / "backmap" / "relax.gro").write_text("x")
        GX.after_run(bm, [])
        assert bm.res_rows == [("HOS", "90", "12")] and "mob_warn" in bm.text.tag_names("1.0")
        th = app.open_command("theta")
        wt = {f: (v.var if hasattr(v, "var") else v) for a, k, v, f in th.widgets}
        assert wt["--film"].get().endswith("relax.gro")
        # gsp, tsl
        g = app.open_command("gsp")
        gj = TMP / "g.json"
        gj.write_text(json.dumps({"slope_mV_nm": 45.0, "P_z_mC_m2": 1.2, "dipole_order": 0.05}))
        GX.after_run(g, [gj])
        assert "+45.0" in g.text.get("1.0", "2.0")
        t = app.open_command("tsl")
        tj = TMP / "tsl.json"
        tj.write_text(json.dumps({"T_peak_K": 120, "fwhm_K": 40, "E_initial_rise_eV": 0.15,
                                  "exp": {"T_peak_K": 160, "sigma_gauss_eV": 0.09}}))
        GX.after_run(t, [tj])
        assert len(t.res_rows) == 2 and "-40" in t.text.get("1.0", "2.0") and "90" in t.text.get("1.0", "2.0")
        # refractive with k
        r = app.open_command("refractive")
        rj = TMP / "refractive.json"
        rj.write_text(json.dumps({"dispersion": [{"lambda_nm": L, "n_o": 1.8, "n_e": 1.7, "k_o": 0.01, "k_e": 0.005,
                                                  "birefringence": -0.1} for L in (400, 550)]}))
        GX.after_run(r, [rj])
        assert getattr(r, "res_k", False)
        assert not errors, errors
    finally:
        app.destroy()
    print("test_gui_v1871 ok")


if __name__ == "__main__":
    main()
