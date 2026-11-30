"""Mode-resolved diagnostics of a TVCF rate: which normal modes carry the reorganization, which are large-amplitude
low-frequency motions (where the harmonic, rectilinear picture is weakest), and how much the rate changes when a
mode's displacement (and its non-adiabatic coupling) is removed."""
import numpy as np

from .tvcf import CM_EV, Correlator, Pair


def _without(pair, k_final):
    D = pair.D.copy()
    D[k_final] = 0.0
    p = Pair(pair.w_i, pair.w_f, pair.J, D, pair.label_i, pair.label_f)
    return p


def diagnose(pair, T, dE, nac_q=None, top=8, low_cm=400.0, damping_fs=500.0):
    """Per-mode table and leave-one-out rates (k_IC with nac_q, otherwise the FC rate per eV² at dE)."""
    S = pair.huang_rhys_f()
    lam = S * pair.w_f
    mix = np.abs(pair.J)
    partner = np.argmax(mix, axis=1)                       # initial mode that best matches each final mode
    purity = mix[np.arange(pair.n), partner] ** 2
    f_cm = pair.w_f / CM_EV
    rows = []
    for k in range(pair.n):
        risk = f_cm[k] < 150 and S[k] > 0.5
        rows.append({"mode": k + 1, "freq_cm": float(f_cm[k]), "S": float(S[k]), "lambda_meV": float(1000 * lam[k]),
                     "duschinsky_purity": float(purity[k]), "nac2": float(nac_q[partner[k]] ** 2) if nac_q is not None
                     else 0.0, "large_amplitude": bool(risk)})

    def rate(p, nac):
        c = Correlator(p, T, damping_fs, emax=abs(dE) + 0.6)
        if nac is None:
            C = c.run({"fc": "fc"})["fc"]
        else:
            C = c.run({"nac": ("nac", np.asarray(nac, float))})["nac"]
        return float(c.rate(C, dE)[0])
    k0 = rate(pair, nac_q)
    low = np.where(f_cm < low_cm)[0]
    cand = list(low[np.argsort(-lam[low])][:top])
    if nac_q is not None:
        w = nac_q[partner] ** 2
        cand += [int(k) for k in np.argsort(-w)[:top] if k not in cand]
    loo = []
    for k in cand:
        nac = None
        if nac_q is not None:
            nac = nac_q.copy()
            nac[partner[k]] = 0.0
        kk = rate(_without(pair, k), nac)
        loo.append({"mode": int(k) + 1, "freq_cm": float(f_cm[k]), "S": float(S[k]), "rate_without": kk,
                    "ratio": kk / k0 if k0 else float("nan")})
    loo.sort(key=lambda r: r["ratio"])
    return {"rate": k0, "modes": rows, "leave_one_out": loo, "lambda_total_meV": float(1000 * lam.sum()),
            "lambda_low_meV": float(1000 * lam[f_cm < low_cm].sum())}
