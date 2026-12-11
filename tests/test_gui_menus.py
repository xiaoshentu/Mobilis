# -*- coding: utf-8 -*-
"""v1.87.2 interface reorganisation: seven domains named by the result the user wants (structure and models, charge
transport, emission, films, devices, jobs, summary and comparison with experiment); every command in exactly one group;
pages shown under readable names in the menus, the module overview, the window titles and the search; English names
for every new domain, group and page title. Only the new parts are tested."""
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
sys.path.insert(0, ROOT)
os.environ["PYTHONIOENCODING"] = "utf-8"  # _WINENV
os.environ.setdefault("MOBILIS_LANG", "en")
os.environ.setdefault("MPLBACKEND", "Agg")

BAR = ["文件", "编辑", "视图", "结构与建模", "电荷输运", "发光与激发态", "薄膜与形貌", "器件与光学", "计算作业", "汇总与对比",
       "窗口", "帮助"]


def check_tables():
    from mobility_tool import gui_domains as GD
    from mobility_tool._i18n_table import ZH_EN
    from mobility_tool.gui import CommandTab
    assert [d.key for d in GD.DOMAINS] == ["structure", "transport", "optics", "film", "device", "jobs", "compare"]
    allc = [c for d in GD.DOMAINS for c in d.commands]
    assert len(allc) == len(set(allc)), sorted({c for c in allc if allc.count(c) > 1})   # one group per command
    subs = CommandTab._subparsers()
    assert not sorted(set(subs) - set(allc) - {"gui"})
    assert not [c for c in allc if c not in subs]
    film = {g: cs for g, _, cs in GD.DOMAINS[3].groups}
    assert set(film["粗粒化成膜"]) >= {"cg-map", "cg-bonded", "cg-ibi", "cg-speedup", "cg-backmap"}
    assert "film-kmc-mc" in film["薄膜迁移率"] and "tg-fit" in film["玻璃化温度"]
    assert GD.group_of_command("mobility") == "晶体迁移率" and GD.domain_of_command("refractive").key == "device"
    pages = [p for d in GD.DOMAINS for p in d.pages]
    assert len(pages) == len(set(pages))
    names = [d.title for d in GD.DOMAINS] + [d.short for d in GD.DOMAINS] + [d.desc for d in GD.DOMAINS] \
        + [g for d in GD.DOMAINS for g, _, _ in d.groups] + list(GD.PAGE_TITLES.values())
    missing = [n for n in names if n not in ZH_EN]
    assert not missing, missing                                   # exact English, not pieced together
    clash = [c for c, v in GD.LABELS.items() if v in set(GD.PAGE_TITLES.values())]
    assert not clash, clash                                       # a command is never named like a page
    assert len(set(GD.LABELS.values())) == len(GD.LABELS)
    assert GD.page_title("分解/黄昆因子") == "重组能分解与黄昆因子" and GD.page_title("xyz") == "xyz"
    # labels follow one pattern: "<what>：<step>" for generate / read pairs
    for c in ("reorg-gen", "reorg-analyze", "excited-gen", "tg-fit", "tg-calib", "bde-gen", "bde-read"):
        assert "：" in GD.LABELS[c], c
    print("tables ok")


def check_gui():
    import tkinter as tk
    from mobility_tool import gui, gui_extras as GX
    from mobility_tool.gui_domains import page_title
    app = gui.App()
    try:
        app.update()
        bar = app.nametowidget(app["menu"])
        tops = [bar.entrycget(i, "label") for i in range(bar.index("end") + 1) if bar.type(i) == "cascade"]
        assert tops == [gui.T(x) for x in BAR], tops
        labels = []

        def walk(m):
            for i in range((m.index("end") or -1) + 1):
                if m.type(i) in ("cascade", "command"):
                    labels.append(m.entrycget(i, "label"))
                if m.type(i) == "cascade":
                    walk(app.nametowidget(m.entrycget(i, "menu")))
        walk(bar)
        for want in ("粗粒化成膜", "晶体迁移率", "瞬态局域化与能带理论…", "重组能分解与黄昆因子…", "读取已完成的计算",
                     "基准与文献对比", "任务管理器 (运行 / 停止 / 状态)…", "晶胞应变扫描 (EHT → μ)"):
            assert any(gui.T(want) in x for x in labels), want
        assert not any(x.startswith(gui.T("分解/黄昆因子")) for x in labels)    # old page key no longer shown
        ov = app.open_overview()
        app.update()
        texts = []

        def collect(w):
            for c in w.winfo_children():
                try:
                    texts.append(str(c.cget("text")))
                except tk.TclError:
                    pass
                collect(c)
        collect(ov)
        for want in ("薄膜与形貌", "汇总与实验对比", "▣ " + gui.T(page_title("输运理论与光物理扩展"))):
            assert any(gui.T(want) in t for t in texts), want
        app.show_page("分解/黄昆因子")
        app.update()
        w = app._wins["分解/黄昆因子"]
        assert gui.T("重组能分解与黄昆因子") in w.title(), w.title()
        rows = GX.search_entries(app)
        r = next(r for r in rows if r[1] == "分解/黄昆因子")
        assert r[2] == "重组能分解与黄昆因子"
        assert [x for x in GX.match(rows, "黄昆") if x[1] == "分解/黄昆因子"]
        assert sum(1 for x in rows if x[1] == "结构/晶体") == 1
        print("gui ok")
    finally:
        app.destroy()


if __name__ == "__main__":
    check_tables()
    check_gui()
    print("test_gui_menus ok")
