# -*- coding: utf-8 -*-
"""v1.90.1 interface: cg-backmap --ff-top / --expand (topol.top next to the film frames filled in), the itp filter of
gsp --charges, theta / refractive --fit-atoms / --max-rmsd among the main options, the error advice for a failed
superposition, warning lines of every command in red and the reorg-decomp warning about different minima.
Only the new parts are tested."""
import os
import sys
import tempfile
from pathlib import Path

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(HERE))
os.environ.setdefault("MPLBACKEND", "Agg")
TMP = Path(tempfile.mkdtemp())


def main():
    from mobility_tool import gui_domains as GD, errorhelp as EH
    assert {"--ff-top", "--expand"} <= GD.NEW_OPTS["cg-backmap"]
    for c in ("theta", "refractive"):
        assert {"--fit-atoms", "--max-rmsd"} <= GD.NEW_OPTS[c] and "--fit-atoms" in GD.KEY_OPTS[c]
    h = EH.diagnose("ValueError: f.gro: mapping RMSD up to 3.10 Å — atom order differs from the reference, or the "
                    "molecule is flexible: fit on its rigid core (--fit-atoms) or raise --max-rmsd")
    assert h[0]["actions"][0] == ("flag", "--fit-atoms"), h
    from mobility_tool import gui, gui_extras as GX
    gui.CONFIG = TMP / "config.json"
    gui.CONFIG.write_text('{"overview_seen": true}', encoding="utf-8")
    app = gui.App()
    app.sync = True
    try:
        (TMP / "film").mkdir()
        (TMP / "film" / "topol.top").write_text("x")
        (TMP / "film" / "run").mkdir()
        fr = TMP / "film" / "run" / "final_frames.gro"
        fr.write_text("x")
        d = app.open_command("cg-backmap")
        w = {(f or a.dest): (v.var if hasattr(v, "var") else v) for a, k, v, f in d.widgets}
        w["film"].set(str(fr))
        assert w["--ff-top"].get() == str(TMP / "film" / "topol.top")
        ents = [v for a, k, v, f in d.widgets if f == "--ff-top"]
        assert any("*.top" in p for _, p in ents[0].filetypes)
        g = app.open_command("gsp")
        ch = next(v for a, k, v, f in g.widgets if f == "--charges")
        assert any("*.itp" in p for _, p in ch.filetypes)
        r = app.open_command("reorg-decomp")
        r.text.delete("1.0", "end")
        r.text.insert("end", "λ1 ...\n  [警告] 两个极小点结构相差 1.20 Å (RMSD)：离子优化到了另一个构象\nend\n")
        GX.after_run(r, [])
        assert "mob_warn" in r.text.tag_names("1.0")
        lines = r.text.get("1.0", "end").splitlines()
        i = next(n for n, ln in enumerate(lines, start=1) if "[警告]" in ln)
        assert "mob_warnline" in r.text.tag_names(f"{i}.2")
    finally:
        app.destroy()
    print("test_gui_v1901 ok")


if __name__ == "__main__":
    main()
