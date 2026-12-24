# -*- coding: utf-8 -*-
"""v2.26.2 interface: track selector of 文件 → 打开示例案例… (演示版 / 正式版 / 全部). The step list, "run all built-in
steps" and the comparison follow the chosen track; the formal comparison shows the four TOF fields and the state of
the independent morphologies; a formal step opens with its fields filled in. Only the new parts are tested."""
import os
import sys
import tempfile
from pathlib import Path

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(HERE))
os.environ.setdefault("MPLBACKEND", "Agg")
TMP = Path(tempfile.mkdtemp())


def main():
    from mobility_tool import gui
    from mobility_tool import cases as C
    gui.CONFIG = TMP / "config.json"
    gui.CONFIG.write_text('{"overview_seen": true}', encoding="utf-8")
    cwd = os.getcwd()
    app = gui.App()
    app.sync = True
    try:
        w = app.open_cases()
        c = w.case()
        assert w.track.get() == "demo"
        rows = lambda: len(w.steps_box.grid_slaves(column=1))      # noqa: E731
        assert rows() == len(C.steps(c, track="demo"))
        assert len(w.track_box.winfo_children()) == 3             # 演示版 / 正式版 / 全部
        w.track.set("formal")
        w.show(w.current)
        assert rows() == len(C.steps(c, track="formal"))
        assert "独立形貌" in w.track_note.cget("text") and "生产级输入" in w.track_note.cget("text")
        labels = " ".join(x.cget("text") for x in w.steps_box.grid_slaves(column=1))
        assert "结果待补" not in labels and "TOF" in labels and "独立形貌" in labels
        assert "4/4" in w.track_note.cget("text")
        w.track.set("all")
        w.show(w.current)
        assert rows() == len(C.steps(c))
        w.track.set("formal")
        w.show(w.current)
        w.folder.set(str(TMP / "mcp_case"))
        w.copy()
        st = next(s for s in C.steps(c, track="formal") if s["key"] == "f_outer")
        w.open_step(st)
        dlg = app._cmd_dialogs["film-outer"]
        val = {f: str((v.var if hasattr(v, "var") else v).get()) for a, k, v, f in dlg.widgets}
        assert val["--sites"].endswith("sd_eq_sites.csv") and os.path.isabs(val["--sites"]), val["--sites"]
        assert val["--geometry"] == "md", val
        w.compare()
        txt = w.out.get("1.0", "end")
        assert "[正式版]" in txt and "还没有结果" in txt and "TOF，1.66e5 V/cm" in txt, txt
        import shutil
        shutil.copy(TMP / "mcp_case" / "formal" / "mcp_formal_tof.json", TMP / "mcp_case" / "mcp_formal_tof.json")
        w.out.delete("1.0", "end")
        w.compare()
        txt = w.out.get("1.0", "end")
        assert "4.90e-04" in txt and "计算/实验 = 0.16" in txt and "还没有结果" not in txt, txt
        w.track.set("all")
        w.compare()
        txt = w.out.get("1.0", "end")
        assert "[演示版]" in txt, txt
    finally:
        app.destroy()
        os.chdir(cwd)
    print("test_gui_case_formal ok")


if __name__ == "__main__":
    main()
