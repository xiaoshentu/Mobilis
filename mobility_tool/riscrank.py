"""Does a set of computed levels and spin–orbit couplings rank the measured k_RISC of a series correctly?

For each molecule: vertical (or adiabatic) energies S1, T1 … Tn (eV) and ⟨S1|H_SO|Tn⟩ (cm⁻¹, root-sum-square over
the triplet sublevels). Triplets are in thermal pre-equilibrium (internal conversion between them is fast), and each
triplet converts to S1 with a Marcus rate:
    k_n = (2π/ħ) (V_n²/3) (4πλk_BT)^−½ exp[−(ΔG_n + λ)² / (4λk_BT)],  ΔG_n = E(S1) − E(Tn),  V_n = SOC_rss
    (V²/3: the three sublevels of the triplet are equally populated; the rss sums the three couplings)
    p_n = e^(−(E(Tn) − E(T1))/k_BT) / Σ_m e^(−(E(Tm) − E(T1))/k_BT)
    k_RISC = Σ_n p_n k_n;  share of channel n = p_n k_n / k_RISC
λ (reorganization of the S1 ↔ Tn conversion) is not known from vertical energies: the rates are given for several λ,
and the ranking is judged for each. The absolute values are only indicative (vertical gaps, no vibronic structure);
the question answered is the order: Spearman ρ between computed and measured k_RISC, and the same for simple
descriptors (−ΔE_ST, −|E(S1) − E(T2)|, SOC(S1–T2)).
"""
import json

import numpy as np

from .mobility import HBAR_EVS, KB_EV

CM_TO_EV = 1.239841984e-4


def read_levels(path, n_triplets=3):
    """{'S1': E, 'T1': E, …} from a Gaussian / ORCA output or a table ('S1 3.26' lines)."""
    from .hlenergy import read_states
    st = read_states(path)
    if not st["S"] or len(st["T"]) < 1:
        raise ValueError(f"{path}: needs S1 and at least T1 (singlets and triplets: TD(50-50) or DoTriplet)")
    lv = {"S1": float(st["S"][0])}
    for i, e in enumerate(st["T"][:n_triplets]):
        lv[f"T{i + 1}"] = float(e)
    return lv


def read_socs(path, n_triplets=3):
    """{'T1': cm⁻¹, …} ⟨S1|H_SO|Tn⟩ from an ORCA (DOSOC), PySOC or table file ('S1, T2, 1.12')."""
    from .socnac import read_soc, soc_value
    tab = read_soc(path)
    out = {}
    for n in range(1, n_triplets + 1):
        v = soc_value(tab, "S1", f"T{n}")
        if v is not None:
            out[f"T{n}"] = v
    if not out:
        raise ValueError(f"{path}: no ⟨S1|H_SO|Tn⟩")
    return out


def channel_rates(levels, socs, lam, T=300.0):
    """{'T1': {k, p, dG}, …, 'k_RISC': …, 'share': {Tn: …}}; triplets without an SOC are left out of the rate (but
    count in the Boltzmann population)."""
    kt = KB_EV * T
    ts = sorted((k for k in levels if k.startswith("T")), key=lambda k: int(k[1:]))
    e = np.array([levels[t] for t in ts])
    w = np.exp(-(e - e.min()) / kt)
    p = w / w.sum()
    out, tot = {}, 0.0
    for t, pn in zip(ts, p):
        dG = levels["S1"] - levels[t]
        k = 0.0
        if t in socs:
            V2 = (socs[t] * CM_TO_EV) ** 2 / 3.0
            k = 2 * np.pi / HBAR_EVS * V2 / np.sqrt(4 * np.pi * lam * kt) * np.exp(-(dG + lam) ** 2 / (4 * lam * kt))
        out[t] = {"k": float(k), "p": float(pn), "dG_eV": float(dG)}
        tot += pn * k
    out["k_RISC"] = float(tot)
    out["share"] = {t: (out[t]["p"] * out[t]["k"] / tot if tot > 0 else 0.0) for t in ts}
    return out


def _ranks(x):
    x = np.asarray(x, float)
    order = np.argsort(x, kind="mergesort")
    r = np.empty(len(x))
    r[order] = np.arange(1, len(x) + 1)
    for v in np.unique(x):                           # average ranks for ties
        m = x == v
        r[m] = r[m].mean()
    return r


def spearman(a, b):
    a, b = _ranks(a), _ranks(b)
    if np.std(a) == 0 or np.std(b) == 0:
        return float("nan")
    return float(np.corrcoef(a, b)[0, 1])


def spearman_p(a, b, n_mc=20000, seed=7):
    """One-sided permutation p-value P(ρ_perm ≥ ρ_obs): exact for n ≤ 8, Monte Carlo above. With 4 molecules the
    smallest possible value is 1/24 ≈ 0.04 (ρ = 1)."""
    from itertools import permutations
    r0 = spearman(a, b)
    if np.isnan(r0):
        return float("nan")
    b = list(b)
    n = len(b)
    if n <= 8:
        tot = hit = 0
        for p in permutations(range(n)):
            tot += 1
            hit += spearman(a, [b[i] for i in p]) >= r0 - 1e-12
        return hit / tot
    rng = np.random.default_rng(seed)
    hit = sum(spearman(a, rng.permutation(b)) >= r0 - 1e-12 for _ in range(n_mc))
    return (hit + 1) / (n_mc + 1)


def state_match(levels, other_levels):
    """Do two sets of levels (e.g. the computed ones and those of the file the SOC is taken from) describe the same
    triplets by number? Compares the number of triplets below S1 and the T1–T3 spacings. Returns a warning or None."""
    if not other_levels:
        return None
    nb = lambda lv: sum(1 for k, v in lv.items() if k.startswith("T") and v < lv["S1"])  # noqa: E731
    n1, n2 = nb(levels), nb(other_levels)
    msg = []
    if n1 != n2:
        msg.append(f"低于 S1 的三重态：能级文件 {n1} 个，SOC 文件 {n2} 个")
    for t in ("T2", "T3"):
        if t in levels and t in other_levels:
            d1, d2 = levels[t] - levels["T1"], other_levels[t] - other_levels["T1"]
            if abs(d1 - d2) > 0.15:
                msg.append(f"{t} − T1 = {1000 * d1:.0f} / {1000 * d2:.0f} meV (能级文件 / SOC 文件)")
    if msg:
        return "SOC 按编号对应 (T1、T2、T3)，两边的三重态可能不是同一个态：" + "；".join(msg)
    return None


def analyse(mols, k_exp=None, lams=(0.05, 0.1, 0.2), T=300.0, dest_exp=None):
    """mols: [{name, levels, socs, source}]; k_exp: {name: s⁻¹}; dest_exp: {name: measured ΔE_ST / eV} (extra
    descriptor). Rates per λ, ranking against experiment with permutation p-values, simple descriptors."""
    k_exp = k_exp or {}
    dest_exp = dest_exp or {}
    names = [m["name"] for m in mols]
    res = {"T": T, "lams": list(lams), "molecules": [], "ranking": {}}
    for m in mols:
        lv, sc = m["levels"], m["socs"]
        d = {"name": m["name"], "levels": lv, "socs": sc, "source": m.get("source", {}),
             "dEST_eV": lv["S1"] - lv["T1"], "rates": {}, "warnings": list(m.get("warnings", []))}
        if "T2" in lv:
            d["S1_T2_eV"] = lv["T2"] - lv["S1"]
        for lam in lams:
            d["rates"][f"{lam:g}"] = channel_rates(lv, sc, lam, T)
        if m["name"] in k_exp:
            d["k_exp"] = float(k_exp[m["name"]])
        res["molecules"].append(d)
    have = [d for d in res["molecules"] if "k_exp" in d]
    if len(have) >= 3:
        ke = [d["k_exp"] for d in have]
        exp_order = [d["name"] for d in sorted(have, key=lambda d: d["k_exp"])]
        res["exp_order"] = exp_order
        for lam in lams:
            kc = [d["rates"][f"{lam:g}"]["k_RISC"] for d in have]
            lr = np.log10(np.maximum(kc, 1e-300)) - np.log10(ke)
            res["ranking"][f"lambda={lam:g}"] = {
                "rho": spearman(kc, ke), "p": spearman_p(kc, ke), "order": [d["name"] for d in sorted(have, key=lambda d: d["rates"][f"{lam:g}"]["k_RISC"])],
                "log10_ratio_mean": float(lr.mean()), "log10_ratio_sd": float(lr.std(ddof=1)) if len(lr) > 1 else 0.0,
                "span_calc": float(max(kc) / max(min(kc), 1e-300)), "span_exp": float(max(ke) / min(ke))}
        desc = {"-dEST": [-d["dEST_eV"] for d in have]}
        if all("S1_T2_eV" in d for d in have):
            desc["-|S1-T2|"] = [-abs(d["S1_T2_eV"]) for d in have]
        if all("T2" in d["socs"] for d in have):
            desc["SOC(S1-T2)"] = [d["socs"]["T2"] for d in have]
        if all(d["name"] in dest_exp for d in have):
            desc["-dEST(exp)"] = [-float(dest_exp[d["name"]]) for d in have]
        for k, v in desc.items():
            res["ranking"][k] = {"rho": spearman(v, ke), "p": spearman_p(v, ke),
                                 "order": [d["name"] for _, d in sorted(zip(v, have), key=lambda x: x[0])]}
    res["names"] = names
    return res


def markdown(res, title="k_RISC 排序"):
    L = [f"# {title}", "", f"T = {res['T']:g} K；每个三重态通道用 Marcus 速率，三重态之间预平衡；λ 未知 (垂直能级给不出)，"
         "取几个值扫描。速率绝对值只表示数量级。", ""]
    lams = [f"{x:g}" for x in res["lams"]]
    mid = lams[len(lams) // 2]
    L.append("| 分子 | S1 | T1 | T2 | T3 | ΔE_ST | T2−S1 | SOC T1/T2/T3 (cm⁻¹) | "
             + " | ".join(f"k_RISC λ={x}" for x in lams) + f" | k_exp | 通道份额 (λ={mid}) |")
    L.append("|" + "---|" * (10 + len(lams)))
    for d in res["molecules"]:
        lv, sc = d["levels"], d["socs"]
        g = lambda k: f"{lv[k]:.3f}" if k in lv else "—"  # noqa: E731
        sh = d["rates"][mid]["share"]
        L.append(f"| {d['name']} | {g('S1')} | {g('T1')} | {g('T2')} | {g('T3')} | {1000 * d['dEST_eV']:.0f} meV | "
                 + (f"{1000 * d['S1_T2_eV']:+.0f} meV" if "S1_T2_eV" in d else "—") + " | "
                 + "/".join(f"{sc[t]:.2f}" if t in sc else "—" for t in ("T1", "T2", "T3")) + " | "
                 + " | ".join(f"{d['rates'][x]['k_RISC']:.2e}" for x in lams) + " | "
                 + (f"{d['k_exp']:.2e}" if "k_exp" in d else "—") + " | "
                 + ", ".join(f"{t} {100 * v:.0f}%" for t, v in sh.items() if v >= 0.005) + " |")
    if res.get("exp_order"):
        L += ["", "实验顺序 (慢 → 快)：" + " < ".join(res["exp_order"]), "",
              "| 排序依据 | Spearman ρ | p (单侧置换检验) | 顺序 (慢 → 快) | 计算跨度 / 实验跨度 |", "|---|---|---|---|---|"]
        name = {"-dEST": "−ΔE_ST", "-|S1-T2|": "−|E(T2) − E(S1)|", "SOC(S1-T2)": "SOC(S1–T2)",
                "-dEST(exp)": "−ΔE_ST (实验)"}
        for k, r in res["ranking"].items():
            sp = f"{r['span_calc']:.0f}× / {r['span_exp']:.0f}×" if "span_calc" in r else ""
            lab = f"k_RISC (λ = {k.split('=')[1]} eV)" if k.startswith("lambda=") else name.get(k, k)
            L.append(f"| {lab} | {r['rho']:+.2f} | {r.get('p', float('nan')):.3f} | {' < '.join(r['order'])} | {sp} |")
        n = len(res["exp_order"])
        if n <= 8:
            from math import factorial
            L += ["", f"{n} 个分子：即使 ρ = 1，p 也只能小到 1/{factorial(n)} = {1 / factorial(n):.3f}", ""]
    warn = [(d["name"], w) for d in res["molecules"] for w in d.get("warnings", [])]
    if warn:
        L += ["**注意**："] + [f"- {n_}：{w}" for n_, w in warn]
    return "\n".join(L) + "\n"


def write_json(path, res):
    with open(path, "w", encoding="utf-8") as fh:
        json.dump(res, fh, ensure_ascii=False, indent=1)
    return path
