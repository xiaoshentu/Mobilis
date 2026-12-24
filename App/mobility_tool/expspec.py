# -*- coding: utf-8 -*-
"""Measured optical data of a film or solution against the predictions (v2.4).

Readers for the text exports of spectrometers, fluorimeters, TCSPC set-ups and ellipsometers (any delimiter,
decimal comma, header lines, several columns; x in nm, eV or cm⁻¹ recognised from the header or the values), band
metrics (peak, FWHM, onset, lowest absorption band), calculated-vs-measured comparison (peak and width differences,
shape overlap, RMS error, Stokes shift, 0-0 crossing), fits of decay curves with one or two exponentials (tail fit or
reconvolution with the instrument response) and the rate constants that follow with a measured PLQY, and the
comparison of n, k dispersions."""
import json
import math
import os
import re

import numpy as np

HC = 1239.841984            # eV·nm
_NUM = re.compile(r"^[+-]?(\d+([.,]\d*)?|[.,]\d+)([eEdD][+-]?\d+)?$")
_SEL = re.compile(r"^(.*)@([^@\\/]+)$")
TIME_UNITS = {"fs": 1e-6, "ps": 1e-3, "ns": 1.0, "us": 1e3, "µs": 1e3, "μs": 1e3, "ms": 1e6, "s": 1e9}


# ---------------------------------------------------------------------------------------------- generic table reader
def split_selector(arg):
    """'file.csv@3' or 'file.csv@Sample' → (path, selector); a bare path → (path, None). Windows drive letters and
    '@' inside folder names are left alone."""
    m = _SEL.match(str(arg))
    if m and not os.path.exists(arg):
        return m.group(1), m.group(2)
    return str(arg), None


def _read_text(path):
    raw = open(path, "rb").read()
    for enc in ("utf-8-sig", "gbk", "latin-1"):
        try:
            return raw.decode(enc)
        except UnicodeDecodeError:
            continue
    return raw.decode("latin-1", errors="ignore")


def _cells(line, delim):
    if delim == "ws":
        return line.split()
    return [c.strip().strip('"').strip("'") for c in line.split(delim)]


def _to_float(c, comma_decimal):
    c = c.strip().strip('"').strip("'")
    if comma_decimal:
        c = c.replace(",", ".")
    c = c.replace("D", "E").replace("d", "e")
    return float(c)


def read_table(path):
    """Numeric table of a text export: returns {columns: [names], data: (n, m) array, header: [lines], delimiter}.
    The longest block of rows with the same number of numeric cells is taken; the last text line before it with
    the same number of cells gives the column names."""
    text = _read_text(path)
    lines = [ln.rstrip("\r\n") for ln in text.splitlines()]
    best = None
    for delim in ("\t", ";", ",", "ws"):
        comma_dec = delim in (";", "\t", "ws")
        blocks, cur = [], []
        for i, ln in enumerate(lines):
            if not ln.strip():
                if cur:
                    blocks.append(cur)
                    cur = []
                continue
            cells = [c for c in _cells(ln, delim) if c != ""]
            ok = len(cells) >= 1 and all(_NUM.match(c.replace(" ", "")) for c in cells)
            if ok and comma_dec:
                ok = not any(c.count(",") > 1 for c in cells)
            if ok and not comma_dec and any("," in c for c in cells):
                ok = False
            if ok:
                if cur and len(cells) != len(cur[-1][1]):
                    blocks.append(cur)
                    cur = []
                cur.append((i, cells))
            elif cur:
                blocks.append(cur)
                cur = []
        if cur:
            blocks.append(cur)
        for b in blocks:
            ncol = len(b[0][1])
            if ncol < 1:
                continue
            score = len(b) * (1 + 0.01 * min(ncol, 20))
            if best is None or score > best[0]:
                best = (score, delim, comma_dec, b)
    if best is None or len(best[3]) < 3:
        raise ValueError(f"{path}: no table of numbers found (at least 3 rows of numeric columns are needed)")
    _, delim, comma_dec, block = best
    data = np.array([[_to_float(c, comma_dec) for c in cells] for _, cells in block], float)
    first = block[0][0]
    header = [ln for ln in lines[:first] if ln.strip()]
    ncol = data.shape[1]
    names = None
    for ln in reversed(header):
        cells = [c for c in _cells(ln, delim) if c != ""] if delim != "ws" else re.split(r"\t|\s{2,}|,|;", ln.strip())
        cells = [c.strip() for c in cells if c.strip()]
        if len(cells) == ncol:
            names = cells
            break
        if delim == "ws":
            cells = ln.split()
            if len(cells) == ncol:
                names = cells
                break
    if names is None:
        names = [f"col{k + 1}" for k in range(ncol)]
    return {"columns": names, "data": data, "header": header, "delimiter": {"ws": "space"}.get(delim, delim),
            "decimal_comma": bool(comma_dec and any("," in c for _, cells in block for c in cells)), "path": path}


def pick_column(tab, sel, exclude=(0,)):
    """Column index from a selector (1-based number or part of a name); default: first column not in exclude."""
    names = tab["columns"]
    if sel is None:
        for k in range(len(names)):
            if k not in exclude:
                return k
        raise ValueError(f"{tab['path']}: only one column; a second (intensity) column is needed")
    s = str(sel).strip()
    if s.isdigit():
        k = int(s) - 1
        if not 0 <= k < len(names):
            raise ValueError(f"{tab['path']}: column {s} does not exist ({len(names)} columns)")
        return k
    low = [n.lower() for n in names]
    for k, n in enumerate(low):
        if n == s.lower():
            return k
    for k, n in enumerate(low):
        if s.lower() in n:
            return k
    raise ValueError(f"{tab['path']}: no column named {s} (columns: {', '.join(names)})")


def x_unit(name, x):
    """Unit of the abscissa from its header ('nm', 'eV', 'cm-1', 'wavelength', 'energy') or from its values."""
    n = (name or "").lower().replace(" ", "")
    if re.search(r"cm-1|cm\^-1|cm⁻¹|1/cm|wavenumber", n):
        return "cm-1"
    if re.search(r"\bev\b|\(ev\)|\[ev\]|/ev|energy|^ev", n) or n.endswith("ev"):
        return "eV"
    if re.search(r"nm|wavelength|lambda|λ|wl", n):
        return "nm"
    med = float(np.median(np.abs(x)))
    if med > 4000:
        return "cm-1"
    return "nm" if med > 100 else "eV"


def to_energy(x, unit):
    x = np.asarray(x, float)
    if unit == "nm":
        return HC / x
    if unit == "cm-1":
        return x / 8065.54429
    return x


# ---------------------------------------------------------------------------------------------- spectra
def _is_transmittance(name, header):
    s = (name or "").lower() + " " + " ".join(header[-3:]).lower()
    return bool(re.search(r"%t\b|t%|transmittance|transmission|透过率|透射", s))


def load_spectrum(arg, kind="emission", baseline="auto"):
    """Measured spectrum → {E (eV, increasing), I (normalized to the maximum), unit, column, notes}.
    Emission spectra per nm are converted to per eV (I·λ²); absorbance is a point property and is not converted;
    transmittance columns are turned into absorbance. baseline: auto (emission: the lowest 3 % of the points;
    absorption: none), edge (mean of the 5 % outermost points on the side away from the band), none."""
    path, sel = split_selector(arg)
    tab = read_table(path)
    yk = pick_column(tab, sel)
    x, y = tab["data"][:, 0], tab["data"][:, yk]
    unit = x_unit(tab["columns"][0], x)
    notes = []
    if kind == "absorption" and _is_transmittance(tab["columns"][yk], tab["header"]):
        T = np.clip(y / (100.0 if np.nanmax(y) > 1.5 else 1.0), 1e-6, None)
        y = -np.log10(T)
        notes.append("transmittance converted to absorbance A = −log10 T")
    E = to_energy(x, unit)
    good = np.isfinite(E) & np.isfinite(y) & (E > 0)
    E, y, x = E[good], y[good], x[good]
    if kind != "absorption" and unit == "nm":
        y = y * x ** 2 / HC
    o = np.argsort(E)
    E, y = E[o], y[o]
    _, idx = np.unique(E, return_index=True)
    E, y = E[idx], y[idx]
    mode = baseline if baseline != "auto" else ("none" if kind == "absorption" else "low")
    if mode == "low":
        b = float(np.percentile(y, 3))
        y = y - b
    elif mode == "edge":
        n = max(2, len(y) // 20)
        k = int(np.argmax(y))
        b = float(np.mean(y[:n] if k > len(y) / 2 else y[-n:]))
        y = y - b
    if np.nanmax(y) <= 0:
        raise ValueError(f"{path}: no positive intensity in column {tab['columns'][yk]}")
    y = y / np.nanmax(y)
    if len(tab["columns"]) > 2 and sel is None:
        notes.append(f"{len(tab['columns'])} columns: column 2 ({tab['columns'][yk]}) used; choose another with "
                     f"FILE@N or FILE@name")
    return {"E": E, "I": y, "unit": unit, "column": tab["columns"][yk], "columns": tab["columns"], "path": path,
            "notes": notes}


def uniform(E, I, step=0.002):
    E = np.asarray(E, float)
    g = np.arange(E.min(), E.max() + step / 2, step)
    return g, np.interp(g, E, I)


def _smooth(y, w=5):
    if len(y) < 3 * w:
        return y
    k = np.ones(w) / w
    return np.convolve(np.pad(y, (w // 2, w // 2), mode="edge"), k, mode="valid")[:len(y)]


def band_metrics(E, I, kind="emission", band="lowest"):
    """Peak, FWHM (with mirrored half width when the band runs into a neighbour), 10 % onset of one band.
    Absorption with band='lowest': the lowest-energy band with at least 10 % of the maximum (the S0→S1 band of a film
    is often weaker than the UV bands); emission: the main maximum."""
    g, y = uniform(E, I)
    ys = _smooth(y, max(3, int(round(0.012 / 0.002)) | 1))
    ymax = float(ys.max())
    if kind == "absorption" and band == "lowest":
        from scipy.signal import find_peaks
        pk, _ = find_peaks(ys, prominence=0.05 * ymax, height=0.10 * ymax)
        k = int(pk[0]) if len(pk) else int(np.argmax(ys))
    else:
        k = int(np.argmax(ys))
    h = float(ys[k])
    half = h / 2

    def walk(step):
        i = k
        while 0 < i < len(ys) - 1:
            j = i + step
            if ys[j] <= half:
                f = (half - ys[i]) / (ys[j] - ys[i])
                return abs(g[i] + f * (g[j] - g[i]) - g[k]), False
            if ys[j] > ys[i] * 1.0005 and ys[i] < 0.95 * h and abs(g[j] - g[k]) > 0.02:
                return None, True                          # valley: a neighbouring band starts
            i = j
        return None, True
    lo, lo_blocked = walk(-1)
    hi, hi_blocked = walk(+1)
    mirrored = None
    if lo is None and hi is None:
        fwhm = float("nan")
    elif lo is None:
        fwhm, mirrored = 2 * hi, "low"
    elif hi is None:
        fwhm, mirrored = 2 * lo, "high"
    else:
        fwhm = lo + hi
    lo = lo if lo is not None else hi
    hi = hi if hi is not None else lo
    onset = None
    lev = 0.1 * h
    if kind == "absorption":
        i = k
        while i > 0 and ys[i] > lev:
            i -= 1
        if ys[i] <= lev and i < k:
            onset = float(g[i] + (lev - ys[i]) / (ys[i + 1] - ys[i]) * (g[i + 1] - g[i]))
    else:
        i = k
        while i < len(ys) - 1 and ys[i] > lev:
            i += 1
        if ys[i] <= lev and i > k:
            onset = float(g[i - 1] + (lev - ys[i - 1]) / (ys[i] - ys[i - 1]) * (g[i] - g[i - 1]))
    pe = float(g[k])
    out = {"peak_eV": pe, "peak_nm": HC / pe, "fwhm_meV": 1000 * fwhm, "mirrored": mirrored,
           "peak_height": h / ymax}
    if lo is not None and math.isfinite(fwhm):
        out["fwhm_nm"] = abs(HC / max(pe - lo, 1e-3) - HC / (pe + hi))
    else:
        out["fwhm_nm"] = float("nan")
    if onset is not None:
        out["onset_eV"], out["onset_nm"] = onset, HC / onset
    return out


def compare_band(calc, exp, kind="emission", band="lowest"):
    """Calculated vs measured band (dicts with E, I): metrics of both, differences, shape overlap
    (∫ I_c I_x / √(∫I_c² ∫I_x²) in the band window) and RMS error of the normalized curves, both as calculated and
    after moving the calculated band onto the measured peak."""
    mc = band_metrics(calc["E"], calc["I"], kind, band)
    mx = band_metrics(exp["E"], exp["I"], kind, band)
    gx, yx = uniform(exp["E"], exp["I"])
    yx = yx / max(mx["peak_height"] * float(_smooth(yx).max()), 1e-12)        # band peak = 1
    if kind == "absorption":
        wf = mx["fwhm_meV"] / 1000 if math.isfinite(mx["fwhm_meV"]) else 0.3
        hi = mx["peak_eV"] + 0.75 * wf
        win = (gx >= gx.min()) & (gx <= hi)
    else:
        win = yx > 0.02
    gx, yx = gx[win], yx[win]
    hc = float(np.interp(mc["peak_eV"], calc["E"], calc["I"]))
    out = {"calc": mc, "exp": mx, "d_peak_meV": 1000 * (mc["peak_eV"] - mx["peak_eV"]),
           "d_peak_nm": mc["peak_nm"] - mx["peak_nm"], "d_fwhm_meV": mc["fwhm_meV"] - mx["fwhm_meV"],
           "d_fwhm_nm": mc["fwhm_nm"] - mx["fwhm_nm"], "window_eV": [float(gx.min()), float(gx.max())]}
    if "onset_eV" in mc and "onset_eV" in mx:
        out["d_onset_meV"] = 1000 * (mc["onset_eV"] - mx["onset_eV"])
    for tag, d in (("", 0.0), ("_shifted", mx["peak_eV"] - mc["peak_eV"])):
        yc = np.interp(gx, np.asarray(calc["E"]) + d, np.asarray(calc["I"]) / max(hc, 1e-12), left=0.0, right=0.0)
        den = math.sqrt(float((yc ** 2).sum() * (yx ** 2).sum()))
        out["overlap" + tag] = float((yc * yx).sum() / den) if den > 0 else 0.0
        out["rmse" + tag] = float(np.sqrt(np.mean((yc - yx) ** 2)))
    return out


def stokes(abs_m, em_m):
    return 1000 * (abs_m["peak_eV"] - em_m["peak_eV"])


def crossing_e00(absd, emd, abs_m, em_m):
    """0-0 energy estimate: crossing of the normalized absorption (lowest band) and emission between the peaks."""
    lo, hi = em_m["peak_eV"], abs_m["peak_eV"]
    if hi <= lo:
        return None
    g = np.linspace(lo, hi, 400)
    a = np.interp(g, absd["E"], absd["I"]) / max(float(np.interp(hi, absd["E"], absd["I"])), 1e-12)
    e = np.interp(g, emd["E"], emd["I"]) / max(float(np.interp(lo, emd["E"], emd["I"])), 1e-12)
    d = a - e
    s = np.where(np.sign(d[:-1]) != np.sign(d[1:]))[0]
    if not len(s):
        return None
    i = int(s[0])
    return float(g[i] - d[i] * (g[i + 1] - g[i]) / (d[i + 1] - d[i]))


# ---------------------------------------------------------------------------------------------- calculated spectra
CALC_KEYS = {"absorption": ("absorption", "abs", "uv", "ple"), "emission": ("fluorescence", "emission", "pl", "fl"),
             "phosphorescence": ("phosphorescence", "phos")}


def load_calc_spectra(path):
    """Calculated spectra: the CSV of the spectrum command (E_eV, absorption, fluorescence, phosphorescence) or any
    table x + named columns. Returns {absorption|emission|phosphorescence: {E, I}}."""
    p, sel = split_selector(path)
    tab = read_table(p)
    x = tab["data"][:, 0]
    E = to_energy(x, x_unit(tab["columns"][0], x))
    out = {}
    names = [c.lower() for c in tab["columns"]]
    for k in range(1, len(names)):
        for kind, keys in CALC_KEYS.items():
            if any(names[k].startswith(q) for q in keys) and kind not in out:
                out[kind] = k
    if not out and len(names) >= 2:
        out["emission" if sel is None else sel] = 1
    res = {}
    for kind, k in out.items():
        y = tab["data"][:, k]
        o = np.argsort(E)
        e, v = E[o], y[o]
        if np.nanmax(v) > 0:
            res[kind] = {"E": e, "I": v / np.nanmax(v), "path": p, "column": tab["columns"][k]}
    return res


def read_td_sticks(path):
    """Vertical excitations (eV, oscillator strength) of a Gaussian or ORCA TD output, or a table E/nm, f."""
    txt = _read_text(path)
    E, F = [], []
    for m in re.finditer(r"Excited State\s+\d+:.*?(-?\d+\.\d+)\s+eV\s+[-\d.]+\s+nm\s+f=\s*([-\d.]+)", txt):
        E.append(float(m.group(1)))
        F.append(float(m.group(2)))
    if E:
        n = len(E)                                   # keep the last job step if the output holds several
        cut = [i for i in range(1, n) if E[i] < E[i - 1] - 1.0]
        st = cut[-1] if cut else 0
        return np.array(E[st:]), np.array(F[st:])
    blk = re.split(r"ABSORPTION SPECTRUM VIA TRANSITION ELECTRIC DIPOLE MOMENTS", txt)
    if len(blk) > 1:
        for ln in blk[-1].splitlines()[4:]:
            nums = []
            for q in ln.replace("->", " ").split():
                try:
                    nums.append(float(q))
                except ValueError:
                    pass
            i = next((k for k, v in enumerate(nums) if v > 3000), None)
            if i is None or i + 2 >= len(nums):
                if E:
                    break
                continue
            E.append(nums[i] / 8065.54429)
            F.append(nums[i + 2])
        if E:
            return np.array(E), np.array(F)
    tab = read_table(path)
    x = tab["data"][:, 0]
    return to_energy(x, x_unit(tab["columns"][0], x)), tab["data"][:, 1]


def sticks_to_spectrum(E0, f, fwhm_ev=0.30, shift_ev=0.0, emin=1.0, emax=6.5):
    g = np.arange(emin, emax, 0.002)
    s = fwhm_ev / 2.354820045
    y = np.zeros_like(g)
    for e, w in zip(np.asarray(E0) + shift_ev, f):
        y += w * np.exp(-0.5 * ((g - e) / s) ** 2)
    return {"E": g, "I": y / max(y.max(), 1e-300)}


# ---------------------------------------------------------------------------------------------- decays
def load_decay(arg, time_unit=None):
    """Decay curve → t (ns), counts. The time unit comes from the header (ps, ns, µs, ms, s) or time_unit."""
    path, sel = split_selector(arg)
    tab = read_table(path)
    yk = pick_column(tab, sel)
    t, y = tab["data"][:, 0].astype(float), tab["data"][:, yk].astype(float)
    unit = time_unit
    if unit is None:
        s = (tab["columns"][0] + " " + " ".join(tab["header"][-2:])).lower()
        m = re.search(r"(?<![a-z])(fs|ps|ns|us|µs|μs|ms|s)(?![a-z])", s.replace("sec", "s"))
        unit = m.group(1) if m else "ns"
    if unit not in TIME_UNITS:
        raise ValueError(f"unknown time unit {unit} (fs, ps, ns, us, ms, s)")
    o = np.argsort(t)
    return {"t": t[o] * TIME_UNITS[unit], "y": y[o], "unit": unit, "path": path, "column": tab["columns"][yk]}


def _multiexp(t, p, n):
    y = np.zeros_like(t)
    for i in range(n):
        y += p[2 * i] * np.exp(-t / math.exp(p[2 * i + 1]))
    return y + p[2 * n]


def _conv_model(t, p, n, irf, dt):
    shift = p[2 * n + 1]
    ti = t - t[0]
    dec = np.zeros_like(ti)
    for i in range(n):
        dec += p[2 * i] * np.exp(-ti / math.exp(p[2 * i + 1]))
    irs = np.interp(ti - shift, ti, irf, left=0.0, right=0.0)
    m = len(ti)
    L = 1 << int(math.ceil(math.log2(2 * m)))
    c = np.fft.irfft(np.fft.rfft(irs, L) * np.fft.rfft(dec, L), L)[:m]
    return c + p[2 * n]


def fit_decay(t, y, nexp=2, irf=None, t_start=None, t_end=None):
    """Least-squares fit of a decay with 1..nexp exponentials (+ background). Without irf: tail fit from the maximum
    (or t_start); with irf (same time axis): reconvolution with a free time shift. Poisson weights when the data
    look like counts. Returns a list of fits (one per number of exponentials) with τ (ns), amplitudes, intensity
    fractions, average lifetimes, reduced χ², BIC, and the preferred fit."""
    from scipy.optimize import least_squares
    t, y = np.asarray(t, float), np.asarray(y, float)
    counts = bool(np.nanmax(y) > 50 and np.allclose(y[:200], np.round(y[:200]), atol=1e-6))
    k0 = int(np.argmax(y))
    if irf is None:
        ts = t[k0] if t_start is None else t_start
        m = (t >= ts) & (t <= (t_end if t_end is not None else t.max()))
        tt, yy = t[m] - ts, y[m]
        pre = y[:k0]
        bg0 = float(np.median(pre[: max(3, len(pre) // 2)])) if len(pre) >= 6 else float(np.min(yy))
    else:
        irf = np.asarray(irf, float)
        irf = np.clip(irf - np.median(irf[: max(3, int(np.argmax(irf)) // 2)]), 0, None)
        irf = irf / max(irf.sum(), 1e-300)
        m = (t >= (t_start if t_start is not None else t.min())) & (t <= (t_end if t_end is not None else t.max()))
        tt, yy, irf = t[m], y[m], irf[m]
        bg0 = float(np.median(y[: max(3, k0 // 3)])) if k0 > 6 else 0.0
    if len(tt) < 6:
        raise ValueError("fewer than 6 points in the fitted range of the decay")
    w = 1.0 / np.sqrt(np.clip(yy, 1.0, None)) if counts else np.full(len(yy), 1.0 / max(np.std(yy[-max(5, len(yy) // 10):]), 1e-12 * yy.max(), 1e-300))
    span = max(tt.max() - tt.min(), 1e-9)
    dt = float(np.median(np.diff(tt)))
    # first guess of one lifetime from the decay to 1/e
    ym = yy - bg0
    j = np.argmax(ym < ym.max() / math.e) if np.any(ym < ym.max() / math.e) else len(ym) - 1
    tau0 = max(float(tt[j] - tt[int(np.argmax(ym))]), 2 * dt)
    fits = []
    for n in range(1, nexp + 1):
        best = None
        starts = [[tau0]] if n == 1 else [[tau0 / 4, tau0 * 2], [tau0 / 10, tau0], [tau0, tau0 * 8], [tau0 / 2, tau0 * 30]]
        for taus in starts:
            amp = max(float(ym.max()), 1e-12) if irf is None else max(float(ym.sum()) / max(sum(taus), 1e-12) * dt, 1e-12)
            p0 = []
            for tv in taus:
                p0 += [amp / n, math.log(max(tv, dt / 5))]
            p0.append(bg0)
            lo = [0.0, math.log(dt / 20)] * n + [-abs(float(yy.max()))]
            hi = [np.inf, math.log(span * 50)] * n + [abs(float(yy.max()))]
            if irf is not None:
                p0.append(0.0)
                lo.append(-10 * dt)
                hi.append(10 * dt)
            if irf is None:
                fun = (lambda p, n=n: (_multiexp(tt, p, n) - yy) * w)
            else:
                fun = (lambda p, n=n: (_conv_model(tt, p, n, irf, dt) - yy) * w)
            try:
                r = least_squares(fun, p0, bounds=(lo, hi), x_scale="jac", max_nfev=4000)
            except Exception:  # noqa: BLE001
                continue
            if best is None or r.cost < best.cost:
                best = r
        if best is None:
            continue
        p = best.x
        A = np.array([p[2 * i] for i in range(n)])
        tau = np.array([math.exp(p[2 * i + 1]) for i in range(n)])
        o = np.argsort(tau)
        A, tau = A[o], tau[o]
        npar = len(p)
        chi2 = float(2 * best.cost)
        dof = max(len(yy) - npar, 1)
        S = A * tau
        f = S / S.sum() if S.sum() > 0 else np.full(n, np.nan)
        model = (_multiexp(tt, p, n) if irf is None else _conv_model(tt, p, n, irf, dt))
        err = None
        try:
            J = best.jac
            cov = np.linalg.pinv(J.T @ J) * (chi2 / dof)
            err = [float(math.exp(p[2 * i + 1]) * math.sqrt(max(cov[2 * i + 1, 2 * i + 1], 0))) for i in range(n)]
            err = [err[i] for i in o]
        except Exception:  # noqa: BLE001
            pass
        fits.append({"n": n, "tau_ns": tau.tolist(), "tau_err_ns": err, "A": A.tolist(), "fraction": f.tolist(),
                     "background": float(p[2 * n]), "shift_ns": float(p[2 * n + 1]) if irf is not None else None,
                     "tau_int_ns": float((A * tau ** 2).sum() / S.sum()) if S.sum() > 0 else float("nan"),
                     "tau_amp_ns": float(S.sum() / A.sum()) if A.sum() > 0 else float("nan"),
                     "chi2_red": chi2 / dof, "bic": chi2 + npar * math.log(len(yy)),
                     "t": (tt if irf is not None else tt + (t[k0] if t_start is None else t_start)).tolist(),
                     "model": model.tolist(), "weighted": counts})
    if not fits:
        raise ValueError("the decay fit did not converge")
    pref = fits[0]
    for fz in fits[1:]:
        ok = (fz["bic"] < pref["bic"] - 10 and min(fz["A"]) > 0 and min(fz["fraction"]) > 0.01
              and fz["tau_ns"][-1] / fz["tau_ns"][0] > 1.5)
        if ok:
            pref = fz
    return {"fits": fits, "preferred": pref["n"], "mode": "reconvolution" if irf is not None else "tail",
            "poisson": counts}


def kinetics(fit, plqy, phi_prompt=None):
    """Rate constants from the preferred fit and a measured PLQY. One exponential: k_r = Φ/τ, k_nr = (1−Φ)/τ.
    Two (prompt + delayed fluorescence): Φ_p, Φ_d from the intensity fractions (or phi_prompt), k_r = Φ_p/τ_p,
    k_ISC ≈ (1−Φ_p)/τ_p (upper bound: internal conversion of S1 neglected), k_RISC = k_p k_d Φ_d / (k_ISC Φ_p)
    with k_p = 1/τ_p, k_d = 1/τ_d."""
    if plqy is None:
        return None
    if fit["n"] == 1:
        tau = fit["tau_ns"][0] * 1e-9
        return {"model": "single", "k_r_S1": plqy / tau, "k_nr_S1": (1 - plqy) / tau, "tau_s": tau, "PLQY": plqy}
    tp, td = fit["tau_ns"][0] * 1e-9, fit["tau_ns"][-1] * 1e-9
    fp = fit["fraction"][0]
    phip = phi_prompt if phi_prompt is not None else plqy * fp
    phid = max(plqy - phip, 0.0)
    kisc = (1 - phip) / tp
    out = {"model": "prompt+delayed", "tau_prompt_s": tp, "tau_delayed_s": td, "PLQY": plqy, "Phi_prompt": phip,
           "Phi_delayed": phid, "k_r_S1": phip / tp, "k_ISC": kisc,
           "k_RISC": phid / (phip * kisc * tp * td) if phip > 0 and kisc > 0 else float("nan")}
    return out


def find_rates(obj, T=300.0):
    """Calculated rates from a tadf / emitter-report / tvcf JSON: the result closest to T, multistate values first."""
    best = []

    def walk(o):
        if isinstance(o, dict):
            if "k_r_S1" in o:
                best.append(o)
            for v in o.values():
                walk(v)
        elif isinstance(o, list):
            for v in o:
                walk(v)
    walk(obj)
    if not best:
        return None
    r = min(best, key=lambda d: abs(float(d.get("T_K", T)) - T))
    ms = r.get("multistate") or {}
    out = {"T_K": r.get("T_K"), "k_r_S1": r.get("k_r_S1"), "k_ISC": r.get("k_ISC"),
           "k_RISC": ms.get("k_RISC_app") or r.get("k_RISC"), "tau_prompt_s": ms.get("tau_prompt_s", r.get("tau_prompt_s")),
           "tau_delayed_s": ms.get("tau_delayed_s", r.get("tau_delayed_s")),
           "PLQY": ms.get("PLQY_total", r.get("PLQY_total"))}
    return {k: v for k, v in out.items() if v is not None}


# ---------------------------------------------------------------------------------------------- n, k
def _nk_columns(names, ncol):
    """Indices of n_o, k_o, n_e, k_e (ordinary = in-plane) in a table with λ in the first column."""
    low = [re.sub(r"[\s_()\[\]]", "", c.lower()) for c in names]
    idx = {}
    for k, c in enumerate(low[1:], start=1):
        if re.match(r"^(n|n_?o|no|nx|ny|nord|nordinary|nxy|nin|n\|\||n//|refractiveindex|refractive)", c) and \
                not re.match(r"^(ne|nz|next|nout|n⊥)", c):
            idx.setdefault("n_o", k)
        elif re.match(r"^(ne|nz|next|nout|n⊥)", c):
            idx.setdefault("n_e", k)
        elif re.match(r"^(ke|kz|kext|kout|k⊥)", c):
            idx.setdefault("k_e", k)
        elif re.match(r"^(k|ko|kx|ky|kord|kxy|kin|extinction)", c):
            idx.setdefault("k_o", k)
    if "n_o" not in idx:
        idx = {"n_o": 1}
        if ncol >= 3:
            idx["k_o"] = 2
        if ncol >= 5:
            idx["n_e"], idx["k_e"] = 3, 4
    return idx


def load_nk(arg):
    """n, k table (ellipsometry export or nk file): {lam_nm (increasing), n_o, k_o[, n_e, k_e]}."""
    path, _ = split_selector(arg)
    if path.lower().endswith(".json"):
        return load_calc_nk(path)
    tab = read_table(path)
    x = tab["data"][:, 0]
    lam = HC / to_energy(x, x_unit(tab["columns"][0], x))
    idx = _nk_columns(tab["columns"], tab["data"].shape[1])
    o = np.argsort(lam)
    out = {"lam_nm": lam[o], "path": path, "columns": tab["columns"]}
    for key, k in idx.items():
        out[key] = tab["data"][o, k]
    return out


def load_calc_nk(path):
    """Calculated n, k: refractive JSON (dispersion rows) or a λ n k table (--write-nk)."""
    if path.lower().endswith(".json"):
        d = json.load(open(path, encoding="utf-8"))
        rows = d.get("dispersion")
        if not rows:
            if "n_o" in d:
                lam = np.array([380.0, 1000.0])
                out = {"lam_nm": lam, "n_o": np.full(2, d["n_o"]), "path": path, "static": True}
                if "n_e" in d:
                    out["n_e"] = np.full(2, d["n_e"])
                return out
            raise ValueError(f"{path}: no dispersion and no n_o (refractive JSON with --e0 or --td expected)")
        lam = np.array([r["lambda_nm"] for r in rows], float)
        out = {"lam_nm": lam, "path": path}
        for k in ("n_o", "k_o", "n_e", "k_e"):
            if k in rows[0]:
                out[k] = np.array([r[k] for r in rows], float)
        if "n_o" not in out and "n_iso" in rows[0]:
            out["n_o"] = np.array([r["n_iso"] for r in rows], float)
        o = np.argsort(lam)
        return {k: (v[o] if isinstance(v, np.ndarray) else v) for k, v in out.items()}
    return load_nk(path)


def compare_nk(calc, exp, probe=(550.0, 633.0)):
    """n, k of calculation and measurement on their common wavelength range: mean and RMS Δn (all, and the
    transparent part k_exp < 0.01), Δn at the probe wavelengths, wavelength and height of the k maximum,
    birefringence."""
    lo = max(calc["lam_nm"].min(), exp["lam_nm"].min())
    hi = min(calc["lam_nm"].max(), exp["lam_nm"].max())
    if hi <= lo:
        raise ValueError("calculated and measured n, k have no common wavelength range")
    g = np.linspace(lo, hi, 400)
    out = {"range_nm": [float(lo), float(hi)]}
    for comp in ("o", "e"):
        nk, kk = "n_" + comp, "k_" + comp
        if nk not in calc or nk not in exp:
            continue
        nc = np.interp(g, calc["lam_nm"], calc[nk])
        nx = np.interp(g, exp["lam_nm"], exp[nk])
        d = nc - nx
        r = {"mean_dn": float(d.mean()), "rms_dn": float(np.sqrt((d ** 2).mean())), "probe": {}}
        if kk in exp:
            kx = np.interp(g, exp["lam_nm"], exp[kk])
            tr = kx < 0.01
            if tr.sum() >= 5:
                r["mean_dn_transparent"] = float(d[tr].mean())
                r["rms_dn_transparent"] = float(np.sqrt((d[tr] ** 2).mean()))
            if kk in calc and kx.max() > 0.02:
                kc = np.interp(g, calc["lam_nm"], calc[kk])
                r["k_max_exp"], r["lam_kmax_exp"] = float(kx.max()), float(g[int(np.argmax(kx))])
                r["k_max_calc"], r["lam_kmax_calc"] = float(kc.max()), float(g[int(np.argmax(kc))])
                r["d_lam_kmax_nm"] = r["lam_kmax_calc"] - r["lam_kmax_exp"]
        for L in probe:
            if lo <= L <= hi:
                r["probe"][f"{L:.0f}"] = {"calc": float(np.interp(L, g, nc)), "exp": float(np.interp(L, g, nx))}
        out[comp] = r
    if all(k in calc and k in exp for k in ("n_o", "n_e")):
        L = 633.0 if lo <= 633.0 <= hi else float(g[len(g) // 2])
        out["birefringence"] = {"lam_nm": L,
                                "calc": float(np.interp(L, calc["lam_nm"], calc["n_e"]) - np.interp(L, calc["lam_nm"], calc["n_o"])),
                                "exp": float(np.interp(L, exp["lam_nm"], exp["n_e"]) - np.interp(L, exp["lam_nm"], exp["n_o"]))}
    return out


# ---------------------------------------------------------------------------------------------- figures
COLORS = {"absorption": "#3b6fb6", "ple": "#6a4c93", "emission": "#d1495b", "phosphorescence": "#2a9d8f"}


def plot_spectra(path, pairs, unit="nm", shift=False):
    """pairs: [(label_kind, calc or None, exp or None, comparison or None)]."""
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    fig, ax = plt.subplots(figsize=(6.4, 4.0))
    for kind, c, x, cmp_ in pairs:
        col = COLORS.get(kind, "k")
        if x is not None:
            xx = HC / x["E"] if unit == "nm" else x["E"]
            ax.plot(xx, x["I"], color=col, lw=1.0, ls="--", label=f"{kind} (exp.)")
        if c is not None:
            d = (cmp_["exp"]["peak_eV"] - cmp_["calc"]["peak_eV"]) if (shift and cmp_) else 0.0
            E = np.asarray(c["E"]) + d
            y = np.asarray(c["I"])
            if cmp_ is not None:
                y = y / max(float(np.interp(cmp_["calc"]["peak_eV"], c["E"], c["I"])), 1e-12) * \
                    max(float(np.interp(cmp_["exp"]["peak_eV"], x["E"], x["I"])), 1e-12)
            xx = HC / E if unit == "nm" else E
            ax.plot(xx, y, color=col, lw=1.6, label=f"{kind} (calc." + (f", {1000 * d:+.0f} meV" if d else "") + ")")
    ax.set_xlabel("wavelength / nm" if unit == "nm" else "energy / eV")
    ax.set_ylabel("normalized intensity")
    allx = [HC / p[2]["E"] if unit == "nm" else p[2]["E"] for p in pairs if p[2] is not None]
    if allx:
        lo = min(float(np.min(a)) for a in allx)
        hi = max(float(np.max(a)) for a in allx)
        ax.set_xlim(lo, hi)
    ax.set_ylim(0, 1.15)
    ax.legend(fontsize=7, frameon=False)
    fig.tight_layout()
    fig.savefig(path, dpi=200)
    plt.close(fig)


def plot_decay(path, dec, res):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    fig, (ax, ar) = plt.subplots(2, 1, figsize=(6.4, 4.6), sharex=True, gridspec_kw={"height_ratios": [3, 1]})
    u = dec.get("unit", "ns")
    sc = 1.0 / TIME_UNITS.get(u, 1.0)
    t, y = np.asarray(dec["t"]), np.asarray(dec["y"])
    ax.semilogy(t * sc, np.clip(y, max(y.max() * 1e-5, 1e-12), None), ".", ms=2, color="#888888", label="measured")
    cols = {1: "#3b6fb6", 2: "#d1495b"}
    for f in res["fits"]:
        lab = f"{f['n']}-exp: " + ", ".join(f"{v:.3g}" for v in f["tau_ns"]) + " ns" + \
              f" (χ²ᵣ {f['chi2_red']:.2f})"
        ax.semilogy(np.asarray(f["t"]) * sc, np.clip(f["model"], max(y.max() * 1e-5, 1e-12), None), color=cols.get(f["n"], "k"),
                    lw=1.4 if f["n"] == res["preferred"] else 0.8, label=lab)
        yi = np.interp(f["t"], t, y)
        sd = np.sqrt(np.clip(yi, 1, None)) if res["poisson"] else np.std(yi - np.array(f["model"])) or 1.0
        ar.plot(np.asarray(f["t"]) * sc, (yi - np.array(f["model"])) / sd, color=cols.get(f["n"], "k"), lw=0.6)
    ax.set_ylabel("counts")
    ax.legend(fontsize=7, frameon=False)
    ar.axhline(0, color="k", lw=0.5)
    ar.set_ylabel("residual / σ")
    ar.set_xlabel(f"time / {u}")
    fig.tight_layout()
    fig.savefig(path, dpi=200)
    plt.close(fig)


def plot_nk(path, calc, exp):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    fig, ax = plt.subplots(figsize=(6.4, 4.0))
    ak = ax.twinx()
    for comp, ls in (("o", "-"), ("e", ":")):
        if "n_" + comp in exp:
            ax.plot(exp["lam_nm"], exp["n_" + comp], ls, color="#555555", lw=1.0, label=f"n_{comp} (exp.)")
        if "n_" + comp in calc:
            ax.plot(calc["lam_nm"], calc["n_" + comp], ls, color="#3b6fb6", lw=1.6, label=f"n_{comp} (calc.)")
        if "k_" + comp in exp:
            ak.plot(exp["lam_nm"], exp["k_" + comp], ls, color="#c49a6c", lw=1.0, label=f"k_{comp} (exp.)")
        if "k_" + comp in calc:
            ak.plot(calc["lam_nm"], calc["k_" + comp], ls, color="#d1495b", lw=1.6, label=f"k_{comp} (calc.)")
    ax.set_xlabel("wavelength / nm")
    ax.set_ylabel("n")
    ak.set_ylabel("k")
    h1, l1 = ax.get_legend_handles_labels()
    h2, l2 = ak.get_legend_handles_labels()
    ax.legend(h1 + h2, l1 + l2, fontsize=7, frameon=False, loc="upper right")
    lo = max(calc["lam_nm"].min(), exp["lam_nm"].min())
    hi = min(calc["lam_nm"].max(), exp["lam_nm"].max())
    if hi > lo:
        ax.set_xlim(lo, hi)
    fig.tight_layout()
    fig.savefig(path, dpi=200)
    plt.close(fig)
