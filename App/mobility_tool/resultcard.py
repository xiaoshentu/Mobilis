"""Conclusion of a workspace run: main value, numerical range and measured value, before the list of files."""
import math
import re
from pathlib import Path

from . import benchref, crystalbench, i18n, vault, workbench as W
from .errorrange import sigma_interval

MEASURED = "measured.json"            # value typed in by the user, kept beside work.json


def tr(zh, en):
    return en if i18n.LANG == "en" else zh


def number(x):
    return f"{x:.2e}" if x and not 1e-2 <= abs(x) < 1e4 else f"{x:.3g}"


def snapshot(root, run):
    """Parameters the run was made with; the current project when the history file is missing (old records)."""
    root = Path(root)
    rev = str(run.get("revision", ""))
    f = root / "History" / (rev + ".json")
    if rev and Path(rev).name == rev and f.is_file():
        return W.read(f)
    d = W.load(root)
    if d["revision"] != rev:
        raise ValueError(tr("这次运行的参数记录缺失，无法给出结论。", "The parameters of this run are missing, no conclusion."))
    return d


def documents(root, run):
    docs = {}
    for item in run["stages"].values():
        if item.get("status") in ("done", "reused"):
            for name in item.get("products", {}):
                if name.endswith(".json"):
                    docs[name] = W.read(W.inside(Path(root), item["path"]) / name)
    return docs


def material(d):
    """Names under which measured values are looked up: the input files and the residue name."""
    if d["goal"] == "crystal":
        return [Path(d["inputs"]["cif"]["file"]).stem] if "cif" in d["inputs"] else []
    names = [d["params"].get("res", "")]
    if "species" in d["inputs"]:
        names.append(Path(d["inputs"]["species"]["file"]).name)
    return [n for n in names if n]


def unit(goal):
    return {"crystal": "cm²/(V·s)", "film": "meV"}.get(goal)


def parse_measured(text, goal):
    """'1.2 OFET, 295 K' or '0.8-1.5 source' → value or range with its source; an empty text removes the entry."""
    if not text.strip():
        return None
    num = r"(\d+(?:\.\d*)?(?:[eE][+-]?\d+)?|\.\d+)"
    m = re.match(num + r"(?:\s*[-–]\s*" + num + r")?(?=\s|$|,|，)[\s,，]*(.*)$", text.strip(), re.S)
    values = [float(x) for x in m.groups()[:2] if x] if m else []
    if not values or not all(math.isfinite(v) and v > 0 for v in values) or values != sorted(values):
        raise ValueError(tr("请先写数值或范围，再写来源，例如 1.2 OFET 295 K", "Write a value or range, then the source, e.g. 1.2 OFET 295 K"))
    return {"goal": goal, "low": values[0], "high": values[-1], "unit": unit(goal), "source": m[3].strip()[:300]}


def measured(root, d):
    """Measured value of the material: the user's own entry first, then the built-in reference tables."""
    f = Path(root) / MEASURED
    car = d["params"].get("carrier")
    if f.is_file():
        x = W.read(f)
        if x.get("goal") == d["goal"] and x.get("carrier", car) == car:
            return dict(x, own=True)
    names = {crystalbench.norm(n) for n in material(d)}
    if d["goal"] == "crystal":
        for r in crystalbench.reference():
            if r["carrier"] == car and crystalbench.norm(r["name"]) in names:
                lo, hi = (r["lo"], r["hi"]) if r.get("lo") and r.get("hi") else (r["mu_exp"], r["mu_exp"])
                return {"low": lo, "high": hi, "unit": unit("crystal"), "best": r["kind"] == "max",
                        "source": f"{r['method']}; {r['source']}"}
    if d["goal"] == "film" and car == "hole":
        for r in benchref.detail("exp4"):
            if r["quantity"] == "sigma_h" and r["value"] and benchref.norm(r["name"]) in names:
                return {"low": 1000 * (r["lo"] or r["value"]), "high": 1000 * (r["hi"] or r["value"]), "unit": "meV",
                        "source": r["source"]}
    return None


def compare(x, e):
    """Sentence on calculated against measured, None without a measured value."""
    lo, hi = e["low"], e["high"]
    if lo <= x <= hi and hi > lo:
        return tr("落在实验范围内", "within the measured range")
    q = x / (hi if x > hi else lo)
    if 0.95 < q < 1.05:
        return tr("与实验一致", "agrees with experiment")
    if q >= 1.95:
        return tr("是实验值的 {f} 倍", "{f} times the measured value").format(f=f"{q:.2g}")
    if q > 1:
        return tr("比实验高 {p:.0f}%", "{p:.0f}% above experiment").format(p=100 * (q - 1))
    if q <= .52:
        return tr("是实验值的 1/{f}", "1/{f} of the measured value").format(f=f"{1 / q:.2g}")
    return tr("比实验低 {p:.0f}%", "{p:.0f}% below experiment").format(p=100 * (1 - q))


def card(root, run):
    """dict(state, head, value, range, experiment, others, issues, source) of one run; texts in the interface language."""
    root = Path(root)
    d = snapshot(root, run)
    docs = documents(root, run)
    a = vault.evaluate(d, run, docs)
    m, p, goal = a["metrics"], d["params"], d["goal"]
    hole = p.get("carrier") == "hole"
    c = dict(goal=goal, value=None, range=None, experiment=None, others=[], state=a["grade"],
             issues=[i18n.one(s) for s in a["issues"]], source=d.get("source", "").strip())
    compared = None
    if "μ_avg" in m:
        mu, err = m["μ_avg"][0], m.get("μ_avg_err", [None])[0]
        name = tr("空穴迁移率", "Hole mobility") if hole else tr("电子迁移率", "Electron mobility")
        c["value"] = f"{name}   μ = {number(mu)} cm²/(V·s)" + tr("（各方向平均）", " (average of all directions)")
        if err is not None:
            c["range"] = tr("模拟的 95% 误差范围  {a} – {b}，不含耦合 J 和重组能 λ 的误差",
                            "95% simulation error  {a} – {b}, without the errors of J and λ").format(
                                a=number(max(0., mu - 1.96 * err)), b=number(mu + 1.96 * err))
        top = docs["kmc.json"].get("mu_principal")
        compared = float(top[0]) if top else mu
        if top:
            c["others"].append(tr("最快方向 μ = {x}", "Fastest direction μ = {x}").format(x=number(compared)))
    if "σ_total" in m:
        s = 1000 * m["σ_total"][0]
        name = tr("空穴能量无序", "Hole energetic disorder") if hole else tr("电子能量无序", "Electron energetic disorder")
        c["value"] = f"{name}   σ = {s:.0f} meV"
        st = next(x for x in docs["film.json"]["stats"] if x["res"] == "all" and x["state"] == ("cation" if hole else "anion"))
        n = st["n"] // max(st["frames"], 1)
        ci = sigma_interval(s, n)
        if ci:
            c["range"] = tr("95% 误差范围  {a:.0f} – {b:.0f} meV（{n} 个分子的统计）", "95% error range  {a:.0f} – {b:.0f} meV ({n} molecules)").format(
                a=ci[0], b=ci[1], n=n)
        compared = s
    if "λ_out_median" in m:
        c["others"].append(tr("外重组能 λ_out = {x:.0f} meV（{n:.0f} 对近邻的中位数）", "Outer λ = {x:.0f} meV (median of {n:.0f} pairs)").format(
            x=1000 * m["λ_out_median"][0], n=m["pairs"][0]))
    if "HOMO" in m:
        c["value"] = f"HOMO = {m['HOMO'][0]:.2f} eV     LUMO = {m['LUMO'][0]:.2f} eV"
        c["others"].append(tr("轨道能差 {x:.2f} eV，不等于光学带隙", "Orbital gap {x:.2f} eV, not the optical gap").format(x=m["Δε"][0]))
    if "J_max" in m:
        r = m["2|J|/λ"][0]
        text = tr("最大耦合 J = {j:.0f} meV，2|J|/λ = {r:.2f}", "Largest coupling J = {j:.0f} meV, 2|J|/λ = {r:.2f}").format(j=m["J_max"][0], r=r)
        if c["value"] is None:
            c["value"] = text
        else:
            c["others"].append(text)
    if compared is not None:
        e = measured(root, d)
        if e:
            val = number(e["low"]) + ("" if e["high"] == e["low"] else " – " + number(e["high"]))
            which = tr("最快方向", "fastest direction: ") if goal == "crystal" and c["others"] and "mu_principal" in docs["kmc.json"] else tr("计算值", "calculated value ")
            c["experiment"] = tr("实验  {v} {u}{best}，{w}{t}", "Measured  {v} {u}{best}; {w}{t}").format(
                v=val, u=e["unit"], best=tr("（最好器件）", " (best device)") if e.get("best") else "", w=which, t=compare(compared, e))
            c["experiment_source"] = e.get("source", "")
    c["head"] = {"incomplete": tr("运行未完成，数值不能作为结果", "Run not finished, not a final result"),
                 "review": tr("有数值，但请先看下面的提醒", "Result available, read the remarks first"),
                 "screen": tr("可用于初步筛选", "Suitable for first screening"),
                 "visual": tr("只有图形，没有数值结论", "Figures only, no numerical conclusion")}[a["grade"]]
    return c
