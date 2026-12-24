#!/usr/bin/env python3
"""v2.29.0: conclusion on top of "Runs and results", measured values, questions on the home page, dark theme."""
import math
import os
import sys
import tempfile
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))


def film_run(tmp, name, res="mCP"):
    """Finished film project written by hand: 250 molecules, 20 frames, σ 92 meV, λ_out 0.21 eV."""
    from mobility_tool import workbench as W
    gro, pairs, sp = tmp / "f.gro", tmp / "p.csv", tmp / name
    gro.write_text("x")
    pairs.write_text("x")
    sp.mkdir(exist_ok=True)
    (sp / "a.txt").write_text("x")
    root = tmp / ("film_" + name)
    d = W.save(root, "film", dict(gro=gro, species=sp, pairs=pairs), dict(res=res), source="test")
    run = root / "Runs" / "r1"
    docs = {"sites": ("film.json", {"stats": [{"res": "all", "state": "cation", "sigma_total_eV": .092, "sigma_static_eV": .09,
                                               "frames": 20, "n": 5000}], "geometry": {}}),
            "lambda": ("lambda.json", {"outer": {"hole": {"median_eV": .21, "n_pairs": 800, "frames": 20}}})}
    stages = {}
    for k, (f, x) in docs.items():
        (run / k).mkdir(parents=True)
        W.write(run / k / f, x)
        stages[k] = dict(status="done", path=f"Runs/r1/{k}", products={f: "x"})
    r = dict(id="r1", version="t", revision=d["revision"], status="done", snapshot_sha256="x", stages=stages, preflight={})
    W.write(run / "run.json", r)
    return root, r


def cards(tmp):
    from mobility_tool import i18n, resultcard as R, workbench as W
    i18n.LANG = "zh"
    root, r = film_run(tmp, "mCP")
    a = R.card(root, r)
    assert "σ = 92 meV" in a["value"] and "95%" in a["range"] and "250" in a["range"], a
    assert "140 meV" in a["experiment"] and "低 34%" in a["experiment"] and "TSL" in a["experiment_source"], a
    assert "210 meV" in a["others"][0] and a["state"] == "screen", a
    root, r = film_run(tmp, "MolA", "MOL")
    assert R.card(root, r)["experiment"] is None                          # nothing measured: nothing shown
    W.write(root / R.MEASURED, dict(R.parse_measured("0.09e3-95 TOF", "film"), carrier="hole"))
    assert "落在实验范围内" in R.card(root, r)["experiment"]
    W.write(root / R.MEASURED, dict(R.parse_measured("95 TOF", "film"), carrier="electron"))
    assert R.card(root, r)["experiment"] is None                          # measured for the other carrier
    r["status"] = "failed"
    assert R.card(root, r)["state"] == "incomplete"
    for bad in ("TOF 95", "-3", "5-2 x", "0"):
        try:
            R.parse_measured(bad, "film")
        except ValueError:
            continue
        raise AssertionError(bad)
    assert R.parse_measured("  ", "film") is None and R.parse_measured("1.2e-3，OFET", "crystal")["source"] == "OFET"
    e = dict(low=1., high=1.)
    assert [R.compare(x, e) for x in (3., 1.2, 1., .8, .25)] == ["是实验值的 3 倍", "比实验高 20%", "与实验一致", "比实验低 20%", "是实验值的 1/4"]
    print("PASS film card: value, range, measured value found, absent, typed in; unfinished run")
    x = tmp / "crystal"
    d = W.save(x, "crystal", dict(cif=ROOT / "examples/pentacene.cif"), dict(lh=".10", le=".15", steps="60", walkers="40"),
               ["diagnose", "kmc"], source="teaching")
    s = W.run(x)
    assert s["status"] == "done", s
    k = W.read(W.inside(x, s["stages"]["kmc"]["path"]) / "kmc.json")
    for lang in ("zh", "en"):
        i18n.LANG = lang
        a = R.card(x, s)
        assert R.number(k["mu_avg"]) in a["value"] and R.number(k["mu_avg"] + 1.96 * k["mu_avg_err"]) in a["range"], a
        assert "1.4 – 35" in a["experiment"] and any(R.number(k["mu_principal"][0]) in o for o in a["others"]), a
        text = " ".join([a["value"], a["range"], a["experiment"], a["head"], *a["others"], *a["issues"]])
        assert lang == "zh" or not any("\u4e00" <= ch <= "\u9fff" for ch in text), text
    print("PASS crystal card of a real run in both languages")
    return x


def window(tmp, x):
    os.environ["HOME"] = os.environ["USERPROFILE"] = str(tmp / "home")
    (tmp / "home").mkdir()
    from mobility_tool import gui, i18n, theme, workbench as W
    import tkinter as tk
    for name in ("专业浅色", "深色"):
        c = gui.load_config()
        c.update(theme=name, lang="zh")
        gui.save_config(c)
        app = gui.App()
        app.update()
        dark = name == "深色"
        app.home()
        app.update()
        assert (app._start.area["bg"] == "white") != dark
        d = app.open_goal("film")
        assert d.current == "film" and app._desk is d
        d.rootvar.set(str(x))
        w = W.load(x)
        d.rev = w["revision"]
        d.build("crystal", w)
        d.refresh()
        labels = [c["text"] for c in d.card.winfo_children()]
        assert "μ = " in labels[0] and "95%" in labels[1] and "1.4 – 35" in labels[2], labels
        assert d.table.get_children() and d.canvas["bg"] == ("#1E2228" if dark else "#eaf2f6")
        ask = gui.__dict__.get("simpledialog")
        from mobility_tool import gui_workbench as G
        ask, G.simpledialog.askstring = G.simpledialog.askstring, lambda *a, **k: "2 own"
        d.enter_measured()
        assert "own" in " ".join(c["text"] for c in d.card.winfo_children())
        G.simpledialog.askstring = lambda *a, **k: ""
        d.enter_measured()
        G.simpledialog.askstring = ask
        assert not (x / "measured.json").exists()
        app.open_goal("orbital")                                     # a saved project stays, a new one starts
        assert d.current == "orbital" and d.rev is None and not d.rootvar.get() and not d.runs
        assert (x / "work.json").is_file()
        im = app.studio()
        im.demo("orbitals")
        import numpy as np
        shown, saved = np.asarray(im.render(300, 200, False, theme.tint("#f6f9fb") if dark else None)), np.asarray(im.render(300, 200))
        assert (shown[0, 0].max() < 60) == dark and saved[0, 0].min() > 240       # exported pictures stay light
        app.destroy()
    print("PASS results page, measured value, home questions, light and dark theme")


if __name__ == "__main__":
    with tempfile.TemporaryDirectory() as t:
        t = Path(t)
        x = cards(t)
        if "--no-gui" not in sys.argv:
            window(t, x)
