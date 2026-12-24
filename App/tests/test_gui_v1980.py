# -*- coding: utf-8 -*-
"""v1.98.0 interface: 文件 → 打开示例案例… (gui_cases.CaseWindow). The window lists the mCP case, copies it into a
folder that becomes the working directory, opens a step in its command window with the fields filled in from the
case (paths made absolute), and shows the comparison with the measured values. Only the new parts are tested."""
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
    assert "case" in GD.LABELS and GD.group_of_command("case") == "基准与文献对比"
    from mobility_tool._i18n_table import ZH_EN
    for k in ("打开示例案例…", "示例案例", "复制案例到此文件夹", GD.LABELS["case"]):
        assert k in ZH_EN, k
    from mobility_tool import gui
    gui.CONFIG = TMP / "config.json"
    gui.CONFIG.write_text('{"overview_seen": true}', encoding="utf-8")
    cwd = os.getcwd()
    app = gui.App()
    app.sync = True
    try:
        w = app.open_cases()
        assert w.keys and w.keys[0] == "mcp"
        w.folder.set(str(TMP / "mcp_case"))
        w.copy()
        assert (TMP / "mcp_case" / "case.json").is_file()
        assert (TMP / "mcp_case" / "md" / "mCP_bulk_frames.gro").is_file()
        assert app.config_data["workdir"] == str(TMP / "mcp_case")
        step = next(s for s in w.case()["steps"] if s["key"] == "kmc")
        w.open_step(step)
        dlg = app._cmd_dialogs["film-kmc"]
        val = {f: str((v.var if hasattr(v, "var") else v).get()) for a, k, v, f in dlg.widgets}
        assert val["--sites"].endswith("mcp_sd_sites.csv") or val["--sites"] == "mcp_sd_sites.csv", val["--sites"]
        assert val["--rate"] == "marcus" and val["--temperatures"].split()[0] == "250"
        sd = next(s for s in w.case()["steps"] if s["key"] == "sd")
        w.open_step(sd)
        d2 = app._cmd_dialogs["site-disorder"]
        val = {f: str((v.var if hasattr(v, "var") else v).get()) for a, k, v, f in d2.widgets}
        assert val["--species"].startswith("mCP=") and os.path.isabs(val["--species"][4:]), val["--species"]
        assert os.path.isabs(val["--gro"])
        w.compare()
        txt = w.out.get("1.0", "end")
        assert "附带的参考结果" in txt and "μh" in txt, txt
    finally:
        app.destroy()
        os.chdir(cwd)
    print("test_gui_v1980 ok")


if __name__ == "__main__":
    main()
