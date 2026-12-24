# -*- coding: utf-8 -*-
"""v2.26.4 interface: error range and warnings on top of film-network, film-kmc, film-uq and film-ensemble results."""
import json
import os
import sys
import tempfile
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path[:0] = [str(ROOT), str(ROOT / "examples/reliability")]
os.environ.setdefault("MPLBACKEND", "Agg")
HAN = __import__("re").compile(r"[\u4e00-\u9fff]")


def tables(w):
    out = []
    for c in w.winfo_children():
        if c.winfo_class() == "Treeview":
            out += [c.heading(k, "text") for k in c["columns"]] + [str(v) for i in c.get_children() for v in c.item(i, "values")]
        out += tables(c)
    return out


def main():
    from run_demo import demo
    from mobility_tool import errorrange as ER, gui, gui_domains as GD, gui_extras as GX, i18n
    from mobility_tool._i18n_table import ZH_EN
    news = [(c, d) for v, c, d in GD.NEWS if v == "2.28.0" and c.startswith("film-")]
    assert {c for c, _ in news} == {"film-network", "film-kmc", "film-uq", "film-ensemble"} and all(d in ZH_EN for _, d in news)
    tmp = Path(tempfile.mkdtemp())
    demo(tmp)
    q = tmp / "seed_01/film_network.json"
    r = json.loads(q.read_text(encoding="utf-8"))
    hard = json.loads(json.dumps(r))
    c = hard["carriers"]["hole"]
    c["species"]["SYN"]["sigma"] = 0.135
    c["error_range"] = ER.network(c)
    h = tmp / "hard_film_network.json"
    h.write_text(json.dumps(hard), encoding="utf-8")
    kmc = {"rate": "marcus", "carriers": {"hole": [{"mu_report": {"mu": 1e-3, "low": 1e-3, "high": 1e-3, "n_eff_sites": 40,
           "sigma_kT": 5.2, "converged": True}, "error_range": c["error_range"]}]}}
    k = tmp / "k.json"
    k.write_text(json.dumps(kmc), encoding="utf-8")
    gui.CONFIG = tmp / "config.json"
    old = i18n.LANG
    try:
        for lang in ("zh", "en"):
            gui.CONFIG.write_text(json.dumps({"overview_seen": True, "lang": lang}), encoding="utf-8")
            app = gui.App()
            app.sync = True
            i18n.set_lang(lang)
            try:
                order = "只能看数量级" if lang == "zh" else "order of magnitude only"
                scope = "不是与实验的误差" if lang == "zh" else "not the error against experiment"
                for cmd, f, warn in (("film-network", q, False), ("film-network", h, True), ("film-kmc", k, True),
                                     ("film-uq", tmp / "first_uq.json", False),
                                     ("film-ensemble", tmp / "synthetic_ensemble.json", False)):
                    d = app.open_command(cmd)
                    if cmd in ("film-network", "film-kmc"):
                        assert "--no-error-range" in {x for _, _, _, x in d.widgets}
                    GX.after_run(d, [f])
                    top = d.text.get("1.0", "end")
                    assert scope in top and (order in top) == warn, (lang, cmd, top)
                    assert not (lang == "en" and HAN.search(top)), top
                    box = "\n".join(c.cget("text") for c in d._range_box.winfo_children())
                    assert scope in box and (order in box) == warn and d.res.pack_slaves()[0] is d._range_box, box
                    tb = " ".join(tables(d.win if hasattr(d, "win") else d))
                    assert " – " in tb and ("数值误差范围" if lang == "zh" else "numerical range") in tb, (cmd, tb)
                    if cmd == "film-kmc":
                        assert "可以直接与实验比较" not in top
            finally:
                app.destroy()
    finally:
        i18n.set_lang(old)
    print("test_gui_error_range ok")


if __name__ == "__main__":
    main()
