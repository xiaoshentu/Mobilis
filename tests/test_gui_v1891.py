# -*- coding: utf-8 -*-
"""v1.89.1 interface: cg-lj in the coarse-grained film group (recommended before cg-ibi) with its result view (RDF of
the best iteration, density history) and the chain cg-map / cg-bonded → cg-lj → film-setup --cg; cg-speedup refuses
the time-scale factor of a glassy all-atom run; cg-backmap --max-conf / --k-best and the first / final overlap count.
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
    grp = {g: cs for d in GD.DOMAINS for g, _, cs in d.groups}["粗粒化成膜"]
    assert grp.index("cg-lj") < grp.index("cg-ibi")
    assert "推荐" in GD.LABELS["cg-lj"] and {"--max-conf", "--k-best"} <= GD.NEW_OPTS["cg-backmap"]
    from mobility_tool import gui, gui_extras as GX
    gui.CONFIG = TMP / "config.json"
    gui.CONFIG.write_text('{"overview_seen": true}', encoding="utf-8")
    app = gui.App()
    app.sync = True
    try:
        mp, gro, itp = TMP / "m_mapping.json", TMP / "m.gro", TMP / "m.itp"
        for f in (mp, gro, itp):
            f.write_text("x")
        app.config_data["cg_last"] = {"mapping": str(mp), "gro": str(gro), "itp": str(itp), "itp_bonded": str(itp)}
        d = app.open_command("cg-lj")
        w = {f: (v.var if hasattr(v, "var") else v) for a, k, v, f in d.widgets}
        assert w["--mapping"].get() == str(mp) and w["--itp"].get() == str(itp) and w["--target"].get() == str(gro)
        out = TMP / "cg_lj"
        out.mkdir()
        (out / "m_lj.itp").write_text("x")
        (out / "nonbond_params.itp").write_text("x")
        res = {"mapping": str(mp), "itp": str(itp), "target_density_g_cm3": 1.10, "r_A": [1, 2, 3],
               "target": {"R-R": [0, 1.2, 1]}, "best_rdf": {"R-R": [0, 1.1, 1]},
               "best": {"iteration": 3, "density_g_cm3": 1.09, "rdf_error": {"R-R": 0.04}},
               "history": [{"iteration": i, "density_g_cm3": x} for i, x in ((1, 0.9), (2, 1.05), (3, 1.09))]}
        (out / "cg_lj.json").write_text(json.dumps(res))
        d.rundir = str(TMP)
        GX.after_run(d, [])                                           # found in the --out folder
        assert d.lj_best[0] == 3 and len(d.plot.fig.axes) == 2
        cg = app.config_data["cg_last"]
        assert cg["itp"] == str(out / "m_lj.itp") and cg["nonbond"] == str(out / "nonbond_params.itp")
        assert cg["itp_bonded"] == str(itp)                          # the next cg-lj still starts from cg-bonded
        assert "mob_warn" not in d.text.tag_names("1.0")
        fs = app.open_command("film-setup")
        wf = {f: (v.var if hasattr(v, "var") else v) for a, k, v, f in fs.widgets}
        wf["--cg"].set(True)
        assert wf["--guest-itp"].get() == str(out / "m_lj.itp") and wf["--nonbond"].get() == str(out / "nonbond_params.itp")
        # glassy all-atom run: no speed-up factor
        cg["speedup"] = 3.0
        sp = app.open_command("cg-speedup")
        sj = TMP / "g_speedup.json"
        sj.write_text(json.dumps({"speedup": 9.0, "D_aa_A2_ps": 1e-4, "D_cg_A2_ps": 1e-3, "msd_exponent_aa": 0.4,
                                  "msd_exponent_cg": 1.0, "msd_end_aa_A2": 2.0}))
        GX.after_run(sp, [sj])
        assert "speedup" not in cg and "mob_warn" in sp.text.tag_names("1.0")
        sj.write_text(json.dumps({"speedup": 5.0, "D_aa_A2_ps": 1e-2, "D_cg_A2_ps": 5e-2, "msd_exponent_aa": 0.95}))
        GX.after_run(sp, [sj])
        assert cg["speedup"] == 5.0
        # back-mapping: new options first, overlap counts reported
        bm = app.open_command("cg-backmap")
        flags = [f for a, k, v, f in bm.widgets]
        assert "--max-conf" in flags and "--k-best" in flags
        bj = TMP / "backmap.json"
        bj.write_text(json.dumps({"molecules": 10, "rmsd_mean_A": 0.5, "rmsd_max_A": 0.9, "clashing_molecules": 1,
                                  "clashing_molecules_first": 6, "per_species": {"TAP": {"n": 10, "conformers": 8}}}))
        GX.after_run(bm, [bj])
        assert "6" in bm.text.get("1.0", "end") and GX.T("首轮") in bm.text.get("1.0", "end")
    finally:
        app.destroy()
    print("test_gui_v1891 ok")


if __name__ == "__main__":
    main()
