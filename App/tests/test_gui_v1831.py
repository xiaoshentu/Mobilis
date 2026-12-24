# -*- coding: utf-8 -*-
"""v1.83.1 interface: actionable errors. errorhelp.diagnose turns messages into cause / next step / actions; a command
window with a missing required value focuses that field instead of a message box; a failed run shows "怎么办" with
buttons (focus an option, open a page); report_error adds the advice. Also: hints beside fields, result views of film-kmc-mc --carrier both and
torsion-fit (minima / barrier table, itp lines with a copy button). Only the new parts are tested."""
import json
import os
import sys
import tempfile
from pathlib import Path

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(HERE))
os.environ.setdefault("MPLBACKEND", "Agg")
TMP = Path(tempfile.mkdtemp())


def check_rules():
    from mobility_tool.errorhelp import diagnose
    acts = lambda t, p=(): [a for h in diagnose(t, p) for a in h["actions"]]  # noqa: E731
    assert acts("缺少必填参数: --sites") == [("flag", "--sites")]
    assert acts("Missing required argument: --lam") == [("flag", "--lam")]
    assert acts("error: argument --field: invalid float value: 'a'") == [("flag", "--field")]
    assert acts("--profile needs --film") == [("flag", "--film")]
    assert acts("请先在“结构/晶体”页打开 CIF", ["结构/晶体"]) == [("page", "结构/晶体")]
    assert acts("请先在“不存在的页”页打开", ["结构/晶体"]) == []
    assert acts("No module named 'skimage'") == [("pip", "scikit-image")]
    assert acts("没有找到 xtb，请在 工具 → 程序路径设置 中指定") == [("programs",)]
    assert diagnose("Error termination via Lnk1e")[0]["why"] == "量子化学计算没有正常结束"
    assert diagnose("all good") == []
    print("rules ok")


def check_gui():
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
        # missing required value: field focused, no message box, advice shown
        d = app.open_command("film-network")
        d.run()
        app.update()
        assert not errors, errors
        assert d.focused_flag in ("--sites", "--pairs", "--lam") and d._help_box is not None
        # failed run output: buttons for option and page
        box = GX.show_command_help(d, "error: argument --sizes: invalid int value\n请先在“结构/晶体”页打开 CIF")
        kinds = [a for a, b in box.buttons]
        assert ("flag", "--sizes") in kinds and ("page", "结构/晶体") in kinds, kinds
        b = dict((a, b) for a, b in box.buttons)[("flag", "--sizes")]
        b.invoke()
        assert d.focused_flag == "--sizes"
        assert GX.show_command_help(d, "fine") is None and d._help_box is None
        # report_error: advice appended to the message
        gui.report_error(app, ValueError("没有找到 xtb，请在 工具 → 程序路径设置 中指定"))
        assert errors and "程序路径设置" in errors[-1] and ("怎么办" in errors[-1] or "What to do" in errors[-1])
        w = GX.ErrorWindow(app, "出错了", "请先在“结构/晶体”页打开 CIF",
                           __import__("mobility_tool.errorhelp", fromlist=["x"]).diagnose("请先在“结构/晶体”页打开 CIF",
                                                                                         GX.page_names(app)))
        assert w.box.buttons
        w.destroy()
        # hints beside fields
        k = app.open_command("film-kmc")
        labels = [str(c.cget("text")) for c in GX._walk(k) if c.winfo_class() == "TLabel"]
        assert any("film-lambda" in x for x in labels), labels[:20]
        # film-kmc-mc both
        m = app.open_command("film-kmc-mc")
        q = TMP / "x_mc_bipolar.json"
        q.write_text(json.dumps({"carrier": "both", "r_cut_A": 20, "capture_radius_A": 25,
                                 "exciton_sites": {"GST/HOS": 0.6, "HOS/HOS": 0.4},
                                 "rows": [{"fraction": 0.01, "density_cm3": 1e19, "mu_hole_cm2_Vs": 1e-4,
                                           "mu_hole_err": 1e-5, "mu_electron_cm2_Vs": 2e-4, "mu_electron_err": 1e-5,
                                           "recombinations": 50, "gamma_cm3_s": 1e-12, "gamma_langevin_cm3_s": 1e-11,
                                           "gamma_ratio": 0.1, "exciton_sites": {}}]}))
        GX.after_run(m, [q])
        top = m.text.get("1.0", "8.0")
        assert len(m.res_rows) == 1 and m.exciton_sites["GST/HOS"] == 0.6 and "--tile" in top and "0.1" in top, top
        # torsion-fit
        t = app.open_command("torsion-fit")
        q = TMP / "tors.json"
        q.write_text(json.dumps({"conformers": {"minima": [{"phi": 30, "E_kJ": 0, "population": 0.7},
                                                           {"phi": 150, "E_kJ": 2.1, "population": 0.3}],
                                                "barrier_kJ": 8.0, "phi_max": 90},
                                 "itp": ["[ dihedrals ]", "  5  6  11  12  3  1.0 2.0 0 0 0 0"]}))
        GX.after_run(t, [q])
        assert len(t.res_rows) == 3 and "dihedrals" in t.itp_text and "mob_warn" in t.text.tag_names("1.0")
    finally:
        app.destroy()
    print("gui ok")


if __name__ == "__main__":
    check_rules()
    check_gui()
    print("test_gui_v1831 ok")
