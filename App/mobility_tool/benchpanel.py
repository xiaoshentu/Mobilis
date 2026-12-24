"""Benchmark / diagnostics summary of a study (v1.69): the error evidence that Mobilis already computes, collected
from the result files of a folder and shown together in one 2×2 figure and one error table.

    (a) couplings   EHT × k against DFT (compare-ti --csv: Gaussian dimer projection and / or ADF fragments): parity
                    plot with Pearson r, through-origin factor k and mean relative error after scaling; without DFT data
                    the couplings of the diagnosis and the error of the built-in four-crystal benchmark.
    (b) σ_V         posterior of the active-learning coupling surfaces (ceds al state file, last round): σ_V with its
                    95 % interval per pair; without one, the harmonic σ_J of the diagnosis with the ±15 % width of
                    harmonic phonons against MD.
    (c) KMC         kmc-validate CSV: KMC against the exact random-walk tensor (parity, log axes, statistical errors).
    (d) regime      diagnose JSON: probabilities of hopping / transient localization / band-like (with --uq), or
                    2|J|/λ against the thresholds.

The published back-tests (pentacene, rubrene) are listed with the error table so that the evidence of the method
itself sits next to the evidence for the current system.
"""
import csv
import json
import os
from pathlib import Path

import numpy as np

from . import diagnose as D

TICOMPARE_COLS = ["label", "multiplicity", "EHT_hole_meV", "EHT_electron_meV", "Gaussian_hole_meV",
                  "Gaussian_electron_meV", "ADF_hole_meV", "ADF_electron_meV"]
KMCV_COLS = ["test", "exact_cm2Vs", "kmc_cm2Vs", "stat_err", "deviation_percent", "z"]
TABLE_COLS = ["category", "metric", "carrier", "value", "unit", "source"]
# Back-tests of the methods (README v1.16–v1.21, alsurface.CI_INFLATE): (metric, value, source)
REFERENCE = [
    ("GP σ_V: 95% interval coverage of DFT (×2.0 inflation)", "98% (Δ-GP) / 96% (GP), 52 checks", "pentacene, v1.20.3"),
    ("GP σ_V: error at the stopping point", "≤ 1.3%", "pentacene, v1.20.3"),
    ("GP σ_V: error with 24–40 DFT points per pair", "≤ 4% (snapshot RMSE ≤ 1.1 meV)", "pentacene, v1.16"),
    ("TLT μ from GP surfaces (128 DFT dimers)", "< 0.3% for both carriers", "pentacene, v1.21"),
    ("DFT points to convergence (π-stack / T-shaped pair)", "≈ 22 / 32 (local scan: 286)", "rubrene, v1.16"),
    ("EHT × k against B3LYP J_max, hole: ln error", f"{D.EHT_ERR['hole'][0]:+.3f} ± {D.EHT_ERR['hole'][1]:.3f}",
     "19 crystals (k_h 2.27, k_e 2.67), v2.14.1"),
    ("EHT × k against B3LYP J_max, electron: ln error",
     f"{D.EHT_ERR['electron'][0]:+.3f} ± {D.EHT_ERR['electron'][1]:.3f}",
     "19 crystals (k_h 2.27, k_e 2.67), v2.14.1"),
    ("harmonic σ_J against MD", "7–22%", "four crystals, Section 5.4"),
]
SKIP_DIRS = {"__pycache__", ".git", "logs", "build", "dist"}
MAX_BYTES = 20_000_000


# ---------------------------------------------------------------------------------------------- input
def write_ticompare_csv(rows, path):
    """Rows of ticompare.compare_dir → CSV with fixed columns (|J| in meV, empty when a method is missing)."""
    def g(r, m, c):
        v = (r.get(m) or {}).get(c)
        return "" if v is None else f"{float(v):.4f}"
    with open(path, "w", newline="", encoding="utf-8") as fh:
        w = csv.writer(fh)
        w.writerow(TICOMPARE_COLS)
        for r in rows:
            w.writerow([r.get("label", ""), r.get("multiplicity", 1)]
                       + [g(r, m, c) for m in ("EHT", "Gaussian", "ADF") for c in ("hole", "electron")])
    return path


def read_ticompare_csv(path):
    out = []
    for row in csv.DictReader(open(path, encoding="utf-8-sig")):
        r = {"label": row["label"], "multiplicity": int(float(row.get("multiplicity") or 1))}
        for m in ("EHT", "Gaussian", "ADF"):
            d = {c: float(row[f"{m}_{c}_meV"]) for c in ("hole", "electron") if str(row.get(f"{m}_{c}_meV", "")).strip()}
            r[m] = d or None
        out.append(r)
    return out


def read_kmcv_csv(path):
    rows = []
    for row in csv.DictReader(open(path, encoding="utf-8-sig")):
        rows.append((row["test"], float(row["exact_cm2Vs"]), float(row["kmc_cm2Vs"]), float(row["stat_err"]),
                     float(row["deviation_percent"]), float(row["z"])))
    return rows


def _kind_json(d):
    if not isinstance(d, dict):
        return None
    if "carriers" in d and "pairs" in d and "lambda" in d:
        return "diagnose"
    if "history" in d and "centers" in d and "pairs" in d:
        return "al"
    return None


def _kind_csv(path):
    try:
        with open(path, encoding="utf-8-sig") as fh:
            head = fh.readline().strip().split(",")
    except (OSError, UnicodeDecodeError):
        return None
    if head[:2] == KMCV_COLS[:2]:
        return "kmc_validate"
    if head[:3] == TICOMPARE_COLS[:3]:
        return "ticompare"
    return None


def collect(folder, max_depth=3, extra=()):
    """Result files under `folder` (and the files in `extra`) by kind, newest first:
    {"diagnose": [(path, dict)], "al": [(path, state)], "ticompare": [(path, rows)], "kmc_validate": [(path, rows)]}."""
    found = {"diagnose": [], "al": [], "ticompare": [], "kmc_validate": []}
    paths = list(extra)
    if folder:
        root = Path(folder)
        if not root.is_dir():
            raise FileNotFoundError(f"文件夹不存在：{folder}")
        base = len(root.parts)
        for dp, dn, fn in os.walk(root):
            dn[:] = [d for d in dn if d not in SKIP_DIRS and len(Path(dp, d).parts) - base <= max_depth]
            paths += [Path(dp, f) for f in fn if f.lower().endswith((".json", ".csv"))]
    seen = set()
    for p in paths:
        p = Path(p)
        if p in seen or not p.is_file() or p.stat().st_size > MAX_BYTES:
            continue
        seen.add(p)
        try:
            if p.suffix.lower() == ".json":
                d = json.loads(p.read_text(encoding="utf-8"))
                k = _kind_json(d)
                if k:
                    found[k].append((str(p), d))
            else:
                k = _kind_csv(p)
                if k == "kmc_validate":
                    found[k].append((str(p), read_kmcv_csv(p)))
                elif k == "ticompare":
                    found[k].append((str(p), read_ticompare_csv(p)))
        except (ValueError, KeyError, OSError, UnicodeDecodeError):
            continue
    for k in found:
        found[k].sort(key=lambda x: -os.path.getmtime(x[0]))
    return found


def latest(data, kind):
    v = data.get(kind) or []
    return v[0] if v else (None, None)


# ---------------------------------------------------------------------------------------------- metrics
def coupling_stats(rows):
    from .ticompare import statistics
    out = {}
    for ref in ("Gaussian", "ADF"):
        s = statistics(rows, ref=ref)
        if s:
            out[ref] = s
    return out


def al_posterior(state):
    """Last round of an active-learning state: [(gid, carrier, n, mean, std, std_lo, std_hi, std_rel)]."""
    hist = state.get("history") or []
    if not hist:
        return []
    out = []
    for row in hist[-1]:
        for c in ("hole", "electron"):
            u = row.get(c)
            if isinstance(u, dict) and "std" in u:
                out.append((row.get("gid"), c, row.get("n"), float(u["mean"]), float(u["std"]), float(u["std_lo"]),
                            float(u["std_hi"]), float(u.get("std_rel", 0.0))))
    return out


def error_table(data):
    """Rows (category, metric, carrier, value, unit, source) of the current study, then the reference back-tests."""
    rows = []
    p, tc = latest(data, "ticompare")
    if tc:
        for ref, st in coupling_stats(tc).items():
            for car, q in st.items():
                src = os.path.basename(p)
                rows += [("couplings", f"EHT vs {ref}: Pearson r", car, f"{q['pearson_r']:.3f}", "", src),
                         ("couplings", f"EHT vs {ref}: scale factor k", car, f"{q['scale_k']:.3f}", "", src),
                         ("couplings", f"EHT vs {ref}: mean relative error after scaling", car,
                          f"{100 * q['mean_rel_err_after_scaling']:.1f}", "%", src),
                         ("couplings", f"EHT vs {ref}: number of dimers", car, str(q["n"]), "", src)]
    p, st = latest(data, "al")
    if st:
        for gid, car, n, mean, std, lo, hi, rel in al_posterior(st):
            rows.append(("sigma_V", f"pair G{gid}: σ_V (95%: {lo:.2f}–{hi:.2f}), {n} DFT points", car, f"{std:.2f}",
                         "meV", os.path.basename(p)))
            rows.append(("sigma_V", f"pair G{gid}: relative 95% half-width of σ_V", car, f"{100 * rel:.1f}", "%",
                         os.path.basename(p)))
    p, kv = latest(data, "kmc_validate")
    if kv:
        for r in kv:
            rows.append(("kmc", f"{r[0]}: KMC − exact (z = {r[5]:+.1f})", "", f"{r[4]:+.2f}", "%", os.path.basename(p)))
        rows.append(("kmc", "largest |z| of all tests", "", f"{max(abs(r[5]) for r in kv):.2f}", "",
                     os.path.basename(p)))
    p, dg = latest(data, "diagnose")
    if dg:
        for car, c in dg["carriers"].items():
            src = os.path.basename(p)
            rows.append(("regime", "2|J|/λ", car, f"{c['two_J_over_lambda']:.2f}", "", src))
            if c.get("sigma_rel") is not None:
                rows.append(("regime", "σ_J/|J| (harmonic phonons)", car, f"{c['sigma_rel']:.2f}", "", src))
            rows.append(("regime", "regime", car, c["regime"], "", src))
            u = c.get("uq")
            if u:
                for k, v in u["probabilities"].items():
                    rows.append(("regime", f"P({k})", car, f"{v:.2f}", "", src))
                lo, hi = u["two_J_over_lambda_90"]
                rows.append(("regime", "2|J|/λ 90% interval", car, f"{lo:.2f}–{hi:.2f}", "", src))
    for m, v, s in REFERENCE:
        rows.append(("reference", m, "", v, "", s))
    return rows


def write_table(rows, path):
    with open(path, "w", newline="", encoding="utf-8-sig") as fh:
        w = csv.writer(fh)
        w.writerow(TABLE_COLS)
        w.writerows(rows)
    return path


def summary_text(data):
    """One line per kind: what was found (shown above the figure)."""
    out = []
    for k, name in (("diagnose", "diagnose"), ("ticompare", "compare-ti"), ("al", "ceds al"),
                    ("kmc_validate", "kmc-validate")):
        p, _ = latest(data, k)
        n = len(data.get(k) or [])
        out.append(f"{name}: {os.path.basename(p) if p else '—'}" + (f" (+{n - 1})" if n > 1 else ""))
    return "   ".join(out)


# ---------------------------------------------------------------------------------------------- figure
C_HOLE, C_ELEC, C_REF = "#C0392B", "#2F6DB5", "#7F8C9F"
C_CAR = {"hole": C_HOLE, "electron": C_ELEC}


def _empty(ax, text):
    ax.text(0.5, 0.5, text, ha="center", va="center", transform=ax.transAxes, fontsize=8, color=C_REF, wrap=True)
    ax.set_xticks([])
    ax.set_yticks([])


def panel_couplings(ax, data):
    p, tc = latest(data, "ticompare")
    if tc:
        st = coupling_stats(tc)
        allv = []
        lines = []
        for ref, mk in (("Gaussian", "o"), ("ADF", "s")):
            if ref not in st:
                continue
            for car in ("hole", "electron"):
                q = st[ref].get(car)
                if not q:
                    continue
                pts = [(abs(r[ref][car]), q["scale_k"] * abs(r["EHT"][car])) for r in tc
                       if r.get(ref) and r.get("EHT") and car in r[ref] and car in r["EHT"]]
                a, b = np.array(pts).T
                allv += list(a) + list(b)
                ax.scatter(a, b, s=18, marker=mk, color=C_CAR[car], alpha=0.85, label=f"{car}, {ref}")
                lines.append(f"{car[0]}/{ref[0]}: r={q['pearson_r']:.2f} k={q['scale_k']:.2f} "
                             f"MRE={100 * q['mean_rel_err_after_scaling']:.0f}%")
        if allv:
            hi = max(allv) * 1.08
            ax.plot([0, hi], [0, hi], "--", color=C_REF, lw=0.8)
            ax.set_xlim(0, hi)
            ax.set_ylim(0, hi)
            ax.set_xlabel("|J| DFT (meV)")
            ax.set_ylabel("k·|J| EHT (meV)")
            ax.legend(fontsize=6, frameon=False, loc="lower right")
            ax.text(0.03, 0.97, "\n".join(lines), transform=ax.transAxes, va="top", fontsize=6)
            return
    p, dg = latest(data, "diagnose")
    if dg:
        J = {c: np.array([r[f"J_{c}"] for r in dg["pairs"]]) for c in ("hole", "electron")}
        r = np.array([r["r"] for r in dg["pairs"]])
        for c in ("hole", "electron"):
            m, s = (dg.get("uq_model", {}).get("eht_ln_error") or D.EHT_ERR)[c]
            ax.errorbar(r, J[c], yerr=[J[c] * (1 - np.exp(-1.645 * s)), J[c] * (np.exp(1.645 * s) - 1)], fmt="o",
                        ms=3, color=C_CAR[c], ecolor=C_CAR[c], elinewidth=0.6, capsize=2, label=c)
        ax.set_xlabel("centroid distance (Å)")
        ax.set_ylabel("k·|J| EHT (meV)")
        ax.legend(fontsize=6, frameon=False)
        ax.text(0.97, 0.97, "no DFT couplings yet (compare-ti --csv)\nbars: 90% of the 19-crystal\nEHT benchmark",
                transform=ax.transAxes, va="top", ha="right", fontsize=6, color=C_REF)
        return
    _empty(ax, "no couplings\n(diagnose / compare-ti --csv)")


def panel_sigma(ax, data):
    p, st = latest(data, "al")
    post = al_posterior(st) if st else []
    if post:
        labs = sorted({g for g, *_ in post}, key=lambda x: int(x))
        x = {g: i for i, g in enumerate(labs)}
        for k, car in enumerate(("hole", "electron")):
            pts = [q for q in post if q[1] == car]
            if not pts:
                continue
            xs = np.array([x[q[0]] + (k - 0.5) * 0.25 for q in pts])
            y = np.array([q[4] for q in pts])
            lo = np.array([q[5] for q in pts])
            hi = np.array([q[6] for q in pts])
            ax.errorbar(xs, y, yerr=[np.clip(y - lo, 0, None), np.clip(hi - y, 0, None)], fmt="o", ms=4,
                        color=C_CAR[car], capsize=3, label=car)
        ax.set_xticks(range(len(labs)))
        ax.set_xticklabels([f"G{g}" for g in labs])
        ax.set_ylabel("σ_V (meV), 95% posterior")
        ax.legend(fontsize=6, frameon=False)
        ax.text(0.03, 0.97, f"{os.path.basename(p)}, round {len(st.get('history', []))}", transform=ax.transAxes,
                va="top", fontsize=6, color=C_REF)
        return
    p, dg = latest(data, "diagnose")
    if dg and any(r.get("sigma_hole") is not None for r in dg["pairs"]):
        lead = sorted(dg["pairs"], key=lambda r: -max(r["J_hole"], r["J_electron"]))[:6]
        for k, car in enumerate(("hole", "electron")):
            y = np.array([r[f"sigma_{car}"] or 0.0 for r in lead])
            xs = np.arange(len(lead)) + (k - 0.5) * 0.25
            ax.errorbar(xs, y, yerr=[y * (1 - np.exp(-1.96 * D.SIGMA_REL)), y * (np.exp(1.96 * D.SIGMA_REL) - 1)],
                        fmt="o", ms=4, color=C_CAR[car], capsize=3, label=car)
        ax.set_xticks(range(len(lead)))
        ax.set_xticklabels([f"G{r['gid']}" for r in lead])
        ax.set_ylabel("σ_J (meV), harmonic phonons")
        ax.legend(fontsize=6, frameon=False)
        ax.text(0.97, 0.97, "no GP posterior yet (ceds al)\nbars: ±15% (harmonic vs MD)", transform=ax.transAxes,
                va="top", ha="right", fontsize=6, color=C_REF)
        return
    _empty(ax, "no σ_V data\n(ceds al / diagnose)")


def panel_kmc(ax, data):
    p, kv = latest(data, "kmc_validate")
    if not kv:
        _empty(ax, "no KMC self-check\n(kmc-validate --out kmcv.csv)")
        return
    ex = np.array([r[1] for r in kv])
    km = np.array([r[2] for r in kv])
    er = np.array([r[3] for r in kv])
    ax.errorbar(ex, km, yerr=er, fmt="o", ms=4, color="#2B4A77", ecolor=C_REF, capsize=2)
    lo, hi = min(ex.min(), km.min()) * 0.5, max(ex.max(), km.max()) * 2
    ax.plot([lo, hi], [lo, hi], "--", color=C_HOLE, lw=0.8)
    ax.set_xscale("log")
    ax.set_yscale("log")
    ax.set_xlabel("exact μ (cm² V⁻¹ s⁻¹)")
    ax.set_ylabel("KMC μ (cm² V⁻¹ s⁻¹)")
    dev = np.abs([r[4] for r in kv])
    z = np.abs([r[5] for r in kv])
    ax.text(0.03, 0.97, f"{len(kv)} tests: max |dev| = {dev.max():.1f}%, max |z| = {z.max():.1f}",
            transform=ax.transAxes, va="top", fontsize=6)


def panel_regime(ax, data):
    p, dg = latest(data, "diagnose")
    if not dg:
        _empty(ax, "no diagnosis\n(diagnose --uq --json)")
        return
    cars = list(dg["carriers"])
    if all("uq" in dg["carriers"][c] for c in cars):
        cols = {"hopping": "#2E9D6A", "transient localization": "#B0417A", "band-like": "#9A6B12"}
        for i, c in enumerate(cars):
            left = 0.0
            for k, col in cols.items():
                v = dg["carriers"][c]["uq"]["probabilities"].get(k, 0.0)
                ax.barh(i, v, left=left, height=0.6, color=col, label=k if i == 0 else None)
                if v > 0.12:
                    ax.text(left + v / 2, i, f"{v:.2f}", ha="center", va="center", fontsize=6, color="white")
                left += v
            u = dg["carriers"][c]["uq"]
            ax.text(1.02, i, f"2|J|/λ {u['two_J_over_lambda_median']:.2f}\n"
                             f"({u['two_J_over_lambda_90'][0]:.2f}–{u['two_J_over_lambda_90'][1]:.2f})",
                    va="center", fontsize=6)
        ax.set_xlim(0, 1.35)
        ax.set_ylim(-0.6, len(cars) - 0.4 + 0.5)
        ax.set_xticks([0, 0.25, 0.5, 0.75, 1.0])
        ax.set_yticks(range(len(cars)))
        ax.set_yticklabels(cars)
        ax.set_xlabel("probability of the regime")
        ax.legend(fontsize=6, frameon=False, loc="upper left", ncol=3, handlelength=1.2, columnspacing=0.8)
        return
    for i, c in enumerate(cars):
        ax.plot(dg["carriers"][c]["two_J_over_lambda"], i, "o", color=C_CAR.get(c, C_REF))
    for x in D.BAND:
        ax.axvline(x, ls="--", color=C_REF, lw=0.8)
    ax.axvspan(0, D.BAND[0], color="#2E9D6A", alpha=0.08)
    ax.axvspan(D.BAND[1], max(3.0, D.BAND[1] * 1.5), color="#B0417A", alpha=0.08)
    ax.set_yticks(range(len(cars)))
    ax.set_yticklabels(cars)
    ax.set_xlabel("2|J|/λ  (hopping < 0.6, undecided, ≥ 1.5 TLT / band)")


def figure(data, path=None, fig=None, title=None, dpi=300):
    """2×2 summary figure; draws on `fig` (the GUI canvas) or a new Figure, saves to path (png / pdf / svg)."""
    from matplotlib.figure import Figure
    import matplotlib
    own = fig is None
    with matplotlib.rc_context({"font.size": 7, "axes.linewidth": 0.8, "axes.unicode_minus": False}):
        if own:
            fig = Figure(figsize=(7.2, 5.8), dpi=dpi)
        fig.clear()
        axs = fig.subplots(2, 2)
        for ax, fn, lab, t in ((axs[0, 0], panel_couplings, "a", "Transfer integrals: EHT vs DFT"),
                               (axs[0, 1], panel_sigma, "b", "Coupling fluctuation σ_V"),
                               (axs[1, 0], panel_kmc, "c", "KMC vs exact random walk"),
                               (axs[1, 1], panel_regime, "d", "Transport regime")):
            fn(ax, data)
            ax.set_title(t, fontsize=8)
            ax.text(-0.14, 1.08, lab, transform=ax.transAxes, fontsize=11, fontweight="bold", va="top")
        if title:
            fig.suptitle(title, fontsize=9)
        try:
            fig.tight_layout()
        except Exception:  # noqa: BLE001
            pass
        if path:
            fig.savefig(path, dpi=dpi)
    return fig


def export(folder, out_prefix, extra=()):
    """Command line / script use: collect, write <prefix>.png and <prefix>_errors.csv; returns (data, rows)."""
    data = collect(folder, extra=extra)
    figure(data, str(out_prefix) + ".png", title=Path(folder).name if folder else None)
    rows = error_table(data)
    write_table(rows, str(out_prefix) + "_errors.csv")
    return data, rows
