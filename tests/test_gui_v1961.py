# -*- coding: utf-8 -*-
"""v1.96.1 interface: ff-build first in the force-field group, result view (summary table, "bulk-setup with this force
field", one torsion-gen button per soft torsion with i,j,k,l taken from the itp). Only the new parts are tested."""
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
    from mobility_tool import gui_domains as GD
    grp = {g: cs for d in GD.DOMAINS for g, _, cs in d.groups}["力场与分子动力学"]
    assert grp[0] == "ff-build" and "ff-build" in GD.LABELS
    from mobility_tool import gui, gui_extras as GX
    gui.CONFIG = TMP / "config.json"
    gui.CONFIG.write_text('{"overview_seen": true}', encoding="utf-8")
    app = gui.App()
    app.sync = True
    try:
        out = TMP / "ff"
        out.mkdir()
        itp, gro = out / "TAP.itp", out / "TAP.gro"
        itp.write_text("[ moleculetype ]\nTAP 3\n[ dihedrals ]\n  1  2  3  4  9  0.0 1.0 2 ; x\n  5  3  6  7  9  0 1 2\n")
        gro.write_text("x")
        js = out / "TAP_ffbuild.json"
        js.write_text(json.dumps({"name": "TAP", "atoms": 40, "itp": str(itp), "gro": str(gro), "types": {"ca": 30, "ha": 10},
                                  "bonds": 42, "angles": 70, "dihedrals": 100, "charges": "gasteiger", "total_charge": 0.0,
                                  "dipole_D": 0.4, "torsions_to_fit": [{"bond": [3, 2], "types": ["ca", "ca"]}]}))
        d = app.open_command("ff-build")
        xyz = TMP / "tap.xyz"
        xyz.write_text("x")
        W(d)["structure"].set(str(xyz))
        GX.after_run(d, [itp, gro, js])
        assert len(d.res_rows) == 5 and d.ff_torsions == [(4, 3, 2, 1)]
        b = GX.bulk_from_ff(app)
        assert W(b)["--itp"].get() == str(itp) and W(b)["--geom"].get() == str(gro)
        t = GX.torsion_from_ff(app, str(xyz), d.ff_torsions[0])
        assert W(t)["--atoms"].get() == "4,3,2,1" and W(t)["structure"].get() == str(xyz)
    finally:
        app.destroy()
    print("test_gui_v1961 ok")


if __name__ == "__main__":
    main()
