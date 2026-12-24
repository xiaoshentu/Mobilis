# -*- coding: utf-8 -*-
"""k_RISC ranking with several energy sets (functionals): does the order depend on the systematic error of the method?

Every set is ranked with the channel model of riscrank. Three tests:

    constant shift   E(S1) + δ for all molecules (all S1 − Tn gaps move together), δ scanned; Spearman ρ of the
                     computed k_RISC against experiment for every δ. The order by ΔE_ST alone cannot change under a constant
                     shift; only the rates can (Marcus factor, thermal population, channels T2, T3).
    random error     an independent error σ on S1 of every molecule (Monte Carlo): what remains of ρ when the errors are
                     not the same for all molecules. The standard deviation of the difference of two functionals
                     (dh-energies --methods) is a natural σ.
    sets             the order of every set side by side.

Spin–orbit couplings are usually computed with another functional, whose T1, T2, T3 need not be the T1, T2, T3 of the
double hybrid. They are assigned by the overlap of the configurations (relative to HOMO / LUMO) at the same geometry.
"""
import numpy as np

from . import riscrank as RR
from ._mrtadf_text import msg


def sets_from_methods(js, socs=None, n_triplets=3, exclude=(), series=""):
    """js: JSON of dh-energies --methods. Returns ({method: [molecule records of riscrank]}, k_exp, notes). Energies: the
    triplets followed by character when available, else by number."""
    from .dhmethods import read_set
    socs = socs or {}
    sets, kexp, notes = {}, {}, []
    for n, M in js["molecules"].items():
        if series and M.get("series") != series:
            continue
        socf = socs.get(n) or M.get("soc")
        if not socf:
            notes.append(msg("r_nosoc", mol=n))
            continue
        if M.get("k_exp"):
            kexp[n] = float(M["k_exp"])
        table = RR.read_socs(socf, 20)
        try:
            ss = read_set(socf)
        except ValueError:
            ss = None
        for m, x in M["methods"].items():
            tr = (x["character"].get("tracked") or [])[:n_triplets]
            if tr:
                lv = {"S1": x["E_S1"], **{f"T{k}": t["E"] for k, t in enumerate(tr, 1)}}
            else:
                lv = {k[2:]: x[k] for k in ("E_S1", "E_T1", "E_T2", "E_T3") if x.get(k) is not None}
            sc, warn, ov = _assign(M, m, tr, ss, table, n_triplets, read_set)
            sets.setdefault(m, []).append({"name": n, "levels": lv, "socs": sc, "warnings": warn, "excluded": n in exclude,
                                           "source": {"soc": socf, "soc_overlap": ov,
                                                      "labels": {f"T{k}": t["label"] for k, t in enumerate(tr, 1)}}})
    return sets, kexp, list(dict.fromkeys(notes))


def _assign(M, m, tr, ss, table, n, read_set):
    """⟨S1|H|T⟩ of the tracked triplets from the states of the SOC calculation with the largest overlap."""
    from scipy.optimize import linear_sum_assignment
    from .dhmethods import conf_overlap
    plain = {f"T{k}": table[f"T{k}"] for k in range(1, n + 1) if f"T{k}" in table}
    files = (M.get("files") or {}).get(m, {})
    if not tr or ss is None or not any(t["conf"] for t in ss["T"]):
        return plain, [msg("r_bynumber")], {}
    best = None
    for g in ("S1", "T1"):
        if g not in files or g not in tr[0]["at"]:
            continue
        try:
            dh = {t["n"]: t for t in read_set(files[g])["T"]}
        except (OSError, ValueError):
            continue
        O = np.array([[conf_overlap(dh[int(t["at"][g][1:])]["conf"], s["conf"]) for s in ss["T"]] for t in tr])
        r, c = linear_sum_assignment(-O)
        q = float(O[r, c].mean())
        if best is None or q > best[0]:
            best = (q, O, r, c)
    if best is None:
        return plain, [msg("r_bynumber")], {}
    _, O, r, c = best
    sc, ov, warn = {}, {}, []
    for i, j in zip(r, c):
        k, t = f"T{i + 1}", f"T{ss['T'][j]['n']}"
        if t in table:
            sc[k] = table[t]
        ov[k] = {"soc_state": t, "overlap": float(O[i, j])}
        if O[i, j] < 0.6:
            warn.append(msg("r_weak", t=k, s=t, o=f"{O[i, j]:.2f}"))
    return sc, warn, ov


def _k(mols, lam, T, d=0.0, err=None):
    out = []
    for i, m in enumerate(mols):
        lv = dict(m["levels"])
        lv["S1"] += d + (err[i] if err is not None else 0.0)
        out.append(RR.channel_rates(lv, m["socs"], lam, T)["k_RISC"])
    return np.array(out)


def scan(sets, k_exp, shifts, lams=(0.05, 0.1, 0.2), T=300.0, noise=0.0, n_mc=2000, seed=11):
    """Shift and random-error tests. Only molecules that are in every set, have k_exp and are not excluded count."""
    common = [n for n in k_exp if all(any(m["name"] == n and not m.get("excluded") for m in s) for s in sets.values())]
    if len(common) < 3:
        raise ValueError(msg("r_three", n=len(common)))
    ke = [k_exp[n] for n in common]
    out = {"molecules": common, "shifts_eV": [float(x) for x in shifts], "lams": list(lams), "sets": {},
           "p_min": 1.0 / float(np.prod(range(1, len(common) + 1)))}
    rng = np.random.default_rng(seed)
    for name, mols in sets.items():
        ms = [next(m for m in mols if m["name"] == n) for n in common]
        rec = {"rho": {}, "order": {}, "gap_eV": {m["name"]: m["levels"]["S1"] - m["levels"]["T1"] for m in ms}}
        g = [-(m["levels"]["S1"] - m["levels"]["T1"]) for m in ms]
        rec["rho_gap"] = RR.spearman(g, ke)
        for lam in lams:
            K = [_k(ms, lam, T, d) for d in shifts]
            rec["rho"][f"{lam:g}"] = [RR.spearman(k, ke) for k in K]
            rec["order"][f"{lam:g}"] = [" < ".join(common[i] for i in np.argsort(k)) for k in K]
        if noise > 0:
            E = rng.normal(0, noise, (n_mc, len(ms)))
            rec["noise"] = {}
            for lam in lams:
                r = np.array([RR.spearman(_k(ms, lam, T, 0.0, e), ke) for e in E])
                r0 = rec["rho"][f"{lam:g}"][int(np.argmin(np.abs(np.asarray(shifts))))]
                rec["noise"][f"{lam:g}"] = {"sigma_eV": noise, "median": float(np.median(r)),
                                            "p05": float(np.quantile(r, 0.05)), "p95": float(np.quantile(r, 0.95)),
                                            "same_or_better": float((r >= r0 - 1e-9).mean())}
        out["sets"][name] = rec
    return out


def fig_shift(sc, path):
    import matplotlib
    from matplotlib.figure import Figure
    from .dhmethods import COLORS, GRID, rc, save
    with matplotlib.rc_context(rc()):
        n = len(sc["lams"])
        fig = Figure(figsize=(2.3 * n + 0.4, 2.5))
        axs = np.atleast_1d(fig.subplots(1, n, sharey=True, squeeze=False)).ravel()
        x = 1000 * np.array(sc["shifts_eV"])
        for ax, lam in zip(axs, sc["lams"]):
            for k, (name, r) in enumerate(sc["sets"].items()):
                ax.plot(x, r["rho"][f"{lam:g}"], color=COLORS[k % len(COLORS)], lw=2, ls=("-", "--", ":", "-.")[k % 4],
                        marker="os^D"[k % 4], ms=4, label=name)
            ax.axhline(0, color=GRID, lw=0.9, zorder=0)
            ax.set_ylim(-1.08, 1.08)
            ax.set_xlabel("Shift of E(S$_1$) / meV")
            ax.set_title(f"λ = {lam:g} eV", fontsize=8.5)
        axs[0].set_ylabel(f"Spearman ρ (n = {len(sc['molecules'])})")
        fig.tight_layout()
        fig.legend(*axs[0].get_legend_handles_labels(), loc="upper center", bbox_to_anchor=(0.5, 0.0), ncol=3,
                   frameon=False, fontsize=7.5)
        return save(fig, path)


def fig_rank(sets, k_exp, sc, path, reasons=None):
    """Measured k_RISC against ΔE_ST of every set; excluded molecules as open grey markers with the reason."""
    import matplotlib
    from matplotlib.figure import Figure
    from .dhmethods import COLORS, INK, MARK, SOFT, rc, save
    reasons = reasons or {}
    with matplotlib.rc_context(rc()):
        fig = Figure(figsize=(3.7, 3.3))
        ax = fig.subplots()
        pts = {}
        for k, (name, mols) in enumerate(sets.items()):
            for ex in (False, True):
                sel = [m for m in mols if m["name"] in k_exp and bool(m.get("excluded")) == ex]
                x = [1000 * (m["levels"]["S1"] - m["levels"]["T1"]) for m in sel]
                if not x:
                    continue
                lab = None if ex else f"{name} (ρ = {sc['sets'][name]['rho_gap']:+.2f})" if sc else name
                ax.plot(x, [k_exp[m["name"]] for m in sel], MARK[k % 6], ms=6.5, ls="none", label=lab,
                        mfc="white" if ex else COLORS[k % 6], mec=SOFT if ex else "white", mew=1.1 if ex else 0.8, zorder=3)
                for m, xi in zip(sel, x):
                    pts.setdefault(m["name"], []).append(xi)
        for n, x in pts.items():
            ax.plot([min(x), max(x)], [k_exp[n]] * 2, color=SOFT, lw=0.7, zorder=1)
            ax.annotate(n + (f" ({reasons[n]})" if reasons.get(n) else ""), (np.mean([min(x), max(x)]), k_exp[n]),
                        xytext=(0, 6), textcoords="offset points", fontsize=7, ha="center", color=INK)
        ax.set_yscale("log")
        lo, hi = ax.get_ylim()
        ax.set_ylim(lo / 1.4, hi * 1.8)
        ax.margins(x=0.18)
        ax.set_xlabel("Calculated ΔE$_{ST}$ / meV")
        ax.set_ylabel("Measured k$_{RISC}$ / s$^{-1}$")
        ax.legend(frameon=False, fontsize=7.5, loc="upper center", bbox_to_anchor=(0.5, -0.17), title_fontsize=7)
        return save(fig, path)


def fig_channels(sets, lam, T, path, shift=0.0):
    """Share of the T1, T2, T3 channels in k_RISC, one bar per molecule, one panel per set."""
    import matplotlib
    from matplotlib.figure import Figure
    from .dhmethods import COLORS, rc, save
    names = list(dict.fromkeys(m["name"] for s in sets.values() for m in s))
    with matplotlib.rc_context(rc()):
        fig = Figure(figsize=(max(3.5, 0.42 * len(names) + 1.2), 1.9 * len(sets) + 0.7))
        axs = np.atleast_1d(fig.subplots(len(sets), 1, sharex=True, squeeze=False)).ravel()
        for ax, (name, mols) in zip(axs, sets.items()):
            bot = np.zeros(len(names))
            for j, t in enumerate(("T1", "T2", "T3")):
                v = np.zeros(len(names))
                for m in mols:
                    lv = dict(m["levels"], S1=m["levels"]["S1"] + shift)
                    v[names.index(m["name"])] = 100 * RR.channel_rates(lv, m["socs"], lam, T)["share"].get(t, 0.0)
                ax.bar(range(len(names)), v, 0.62, bottom=bot, color=COLORS[j], edgecolor="white", lw=0.8,
                       label=f"T$_{t[1]}$")
                bot += v
            ax.set_ylim(0, 100)
            ax.set_ylabel("Share / %")
            ax.set_title(name, fontsize=8.5, loc="left")
            for i, b in enumerate(bot):
                if b == 0:
                    ax.text(i, 3, "n/a", ha="center", fontsize=6.5)
        axs[-1].set_xticks(range(len(names)), names, rotation=40, ha="right")
        axs[0].legend(frameon=False, fontsize=7.5, loc="upper left", bbox_to_anchor=(1.0, 1.0))
        fig.tight_layout()
        return save(fig, path)


def markdown(sc):
    L = ["## " + msg("rs_title"), "", msg("rs_mols", mols=", ".join(sc["molecules"]), p=f"{sc['p_min']:.3f}"), "",
         msg("rs_head"), "|---|---|---|---|---|---|"]
    for name, r in sc["sets"].items():
        for lam, v in r["rho"].items():
            i0 = int(np.argmin(np.abs(np.array(sc["shifts_eV"]))))
            q = (r.get("noise") or {}).get(lam)
            L.append(f"| {name} | {lam} | {r['rho_gap']:+.2f} | {v[i0]:+.2f} | {min(v):+.2f} … {max(v):+.2f} | "
                     + (f"{q['median']:+.2f} ({q['p05']:+.2f} … {q['p95']:+.2f})" if q else "—") + " |")
    L += ["", msg("rs_note")]
    return "\n".join(L) + "\n"
