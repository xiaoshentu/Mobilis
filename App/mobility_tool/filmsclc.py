"""Space-charge-limited current (SCLC) from the computed film network, extracted as in experiments.

1. μ(F, n): mean-field master equation with site exclusion on the (z-periodic) network (Pasveer et al., PRL 94,
   206601 (2005)): Σ_j [p_j k_ji (1 − p_i) − p_i k_ij (1 − p_j)] = 0, Σ_i p_i = n V. Solved by a fixed-point
   iteration whose every step is an exact linear stationary problem for the odds p/(1 − p) with the rates
   k_ij (1 − p_i)(1 − p_j); at zero field the solution is the Fermi–Dirac distribution. μ = v / F with v = Σ p_i k_ij (1 − p_j) r_ij / (n V).
   Parts of the network that are not connected keep the carriers they hold at equilibrium.
2. Device: one carrier type, 1D drift–diffusion + Poisson, Scharfetter–Gummel discretization, Gummel iteration,
   μ(F, n) from the table, generalized Einstein relation D = μ k_BT g(n)/q with g = n / (k_BT ∂n/∂η) from the same
   site energies. Ohmic contacts: carrier density n_c at both electrodes (Fermi level `barrier` eV above the
   centre of the DOS for holes counted as energy of the carrier; 0 = aligned with the DOS centre).
3. Extraction as in experiments: Mott–Gurney J = 9/8 ε μ V²/L³ fitted where the log–log slope is close to 2, and
   Murgatroyd J = 9/8 ε μ₀ exp(0.891 γ √(V/L)) V²/L³.
"""
import numpy as np

from . import filmkmc as K
from .mobility import KB_EV

E0 = 8.8541878128e-14          # F/cm
QE = 1.602176634e-19           # C


def site_density(net):
    """Sites per cm³ of the periodic cell (z period × in-plane area from the hop vectors)."""
    from .filmdevice import z_period
    Lz = z_period(net)
    if Lz is None:
        raise ValueError("SCLC needs the network periodic in z (--z-period in site-disorder and film-couplings)")
    if "cell_area_A2" not in net:
        raise ValueError("cell area unknown (build the network with build_network from the CSV files)")
    return len(net["eps"]) / (net["cell_area_A2"] * Lz * 1e-24)


def fermi(eps, eta, T):
    x = (eps - eta) / (KB_EV * T)
    return 0.5 * (1 - np.tanh(0.5 * x))                    # 1 / (1 + e^x), stable


def eta_for_density(eps, frac, T):
    """Quasi-Fermi level giving the mean occupation frac (carriers per site)."""
    lo, hi = eps.min() - 3, eps.max() + 3
    for _ in range(200):
        mid = 0.5 * (lo + hi)
        if fermi(eps, mid, T).mean() > frac:
            hi = mid
        else:
            lo = mid
    return 0.5 * (lo + hi)


def einstein_g(eps, frac, T, h=1e-3):
    """Enhancement of the Einstein relation g = n / (kT ∂n/∂η) at the occupation frac."""
    eta = eta_for_density(eps, frac, T)
    dn = (fermi(eps, eta + h, T).mean() - fermi(eps, eta - h, T).mean()) / (2 * h)
    return frac / (KB_EV * T * dn) if dn > 0 else 1.0


def _occupy(lw, total):
    """p = x w / (1 + x w) with x such that Σ p = total; lw = ln w."""
    lo, hi = -float(lw.max()) - 60.0, -float(lw.min()) + 60.0
    for _ in range(200):
        x = 0.5 * (lo + hi)
        if (0.5 * (1 + np.tanh(0.5 * (x + lw)))).sum() > total:
            hi = x
        else:
            lo = x
        if hi - lo < 1e-13 * max(1.0, abs(x)):
            break
    return 0.5 * (1 + np.tanh(0.5 * (0.5 * (lo + hi) + lw)))


def mean_field_mobility(net, edges, frac, field, T, tol=1e-6, maxit=400, mix=1.0):
    """Mobility (cm²/Vs) along the field at the carrier fraction frac (carriers per site). edges = edge_rates at this
    field. With the odds w_i = p_i / (1 − p_i) the balance of site i reads Σ_j [w_j k_ji − w_i k_ij] (1 − p_i)(1 − p_j)
    = 0: a single-particle problem with the symmetric factor (1 − p_i)(1 − p_j), solved again until p is
    self-consistent. At zero field w is the Boltzmann factor, so p is the Fermi distribution. tol: change of p relative
    to the mean occupation (never looser than 1e-4 in p). Returns (μ, info)."""
    i, j, r, k = edges
    F = np.asarray(field, float)
    Fv = np.linalg.norm(F)
    eps = net["eps"]
    p = fermi(eps, eta_for_density(eps, frac, T), T)        # zero-field equilibrium: start and component totals
    tot, last, diff, it, ncomp = None, np.inf, np.inf, 0, 0
    lim = min(max(tol, 1e-9 / max(frac, 1e-30)), 1e-4 / max(frac, 1e-30))
    for it in range(1, maxit + 1):
        w, ncomp, lab = K.stationary_occupation(net, i, j, k * (1 - p[i]) * (1 - p[j]), T)
        if tot is None:
            tot = np.bincount(lab, weights=p, minlength=ncomp)
        new = p.copy()
        for c in range(ncomp):
            mem = np.where(lab == c)[0]
            if len(mem) > 1:
                new[mem] = _occupy(np.log(np.maximum(w[mem], 1e-300)), tot[c])
        diff = np.abs(new - p).max() / max(frac, 1e-12)
        if diff > 0.9 * last:                               # not contracting: smaller steps
            mix = max(0.5 * mix, 0.05)
        last = diff
        p = (1 - mix) * p + mix * new
        if diff < lim:
            break
    v = (p[i] * k * (1 - p[j])) @ (r * 1e-8) / p.sum()      # cm/s per carrier
    q = 1.0 if net["carrier"] == "hole" else -1.0
    mu = float(q * v @ (F / Fv) / Fv)
    return mu, {"iterations": it, "converged": bool(diff < lim), "components": int(ncomp)}


def equilibrium_mobility(net, edges, frac, T):
    """Zero-field mobility tensor (cm²/Vs) at the carrier fraction frac, exact in mean field for rates with detailed
    balance: with the Fermi occupation f the exclusion turns the problem into a single-particle one with the weights f_i
    and the rates k_ij (1 − f_j), which obey detailed balance again. edges = edge_rates without field."""
    i, j, r, k = edges
    kt = KB_EV * T
    x = (net["eps"] - eta_for_density(net["eps"], frac, T)) / kt
    lnf = -np.logaddexp(0.0, x)                             # ln f without underflow
    eff = dict(net, eps=-kt * lnf)
    return K.exact_mobility(eff, i, j, r, k * (0.5 * (1 + np.tanh(0.5 * x)))[j], T)["mu_tensor_cm2_Vs"]


def mobility_table(net, lam, lam_out, T, fracs, fields, model="mlj", hw=0.2, axis=2, on_progress=None):
    """μ(F, n) on a grid (rows: fractions, columns: fields), field along axis (2 = z, device direction)."""
    tab = np.zeros((len(fracs), len(fields)))
    sgn = 1.0 if net["carrier"] == "hole" else -1.0
    for b, F in enumerate(fields):
        Fv = np.zeros(3)
        Fv[axis] = sgn * F                                   # carriers drift towards +axis
        e = K.edge_rates(net, lam, lam_out, T, model, hw, tuple(Fv))
        for a_, fr in enumerate(fracs):
            mu, status = mean_field_mobility(net, e, fr, Fv, T)
            if not status["converged"] or not np.isfinite(mu):
                raise RuntimeError(f"SCLC: unconverged mobility, F={F}, n/N={fr}")
            tab[a_, b] = abs(mu)
            if on_progress:
                on_progress(f"μ(F = {F:.1e} V/cm, n/N = {fr:.1e}) = {tab[a_, b]:.2e}")
    return tab


class MobilityModel:
    """Interpolation of ln μ in (ln n, √F) and the Einstein enhancement g(n)."""

    def __init__(self, fracs, fields, table, eps, T, n_site, traps=None):
        self.lf, self.sF = np.log(np.asarray(fracs)), np.sqrt(np.asarray(fields))
        self.lmu = np.log(np.maximum(table, 1e-300))
        self.eps, self.T, self.N = eps, T, n_site
        fr_g = np.logspace(np.log10(min(fracs)) - 1, np.log10(0.5), 40)
        self.g_x = np.log(fr_g)
        self.g_y = np.array([einstein_g(eps, f, T) for f in fr_g])
        self.traps = traps
        if traps:                       # trapped charge at the quasi-Fermi level of the mobile carriers (equilibrium)
            x, w = np.polynomial.hermite.hermgauss(40)
            Et = traps["E_eV"] + np.sqrt(2.0) * traps.get("width_eV", 0.0) * x
            fr_t = np.logspace(-30, np.log10(0.5), 200)
            self.t_x = np.log(fr_t * n_site)
            self.t_y = np.array([np.log(max(traps["N_cm3"] * float(np.sum(w * fermi(Et, eta_for_density(eps, f, T), T)))
                                            / np.sqrt(np.pi), 1e-300)) for f in fr_t])

    def nt(self, n_cm3):
        """Trapped carriers / cm⁻³ in equilibrium with the mobile density n (0 without traps)."""
        if not self.traps:
            return np.zeros_like(np.asarray(n_cm3, float))
        ln = np.log(np.maximum(np.asarray(n_cm3, float), 1e-300))
        return np.exp(np.interp(ln, self.t_x, self.t_y, left=-np.inf))

    def mu(self, n_cm3, F):
        """Bilinear interpolation of ln μ in (ln n/N, √|F|), clamped to the table."""
        lf = np.clip(np.log(np.maximum(np.asarray(n_cm3, float) / self.N, 1e-30)), self.lf[0], self.lf[-1])
        sF = np.clip(np.sqrt(np.abs(np.asarray(F, float))), self.sF[0], self.sF[-1])
        if len(self.lf) == 1 and len(self.sF) == 1:
            return np.full(lf.shape, np.exp(self.lmu[0, 0]))
        ia = np.clip(np.searchsorted(self.lf, lf) - 1, 0, max(len(self.lf) - 2, 0))
        ib = np.clip(np.searchsorted(self.sF, sF) - 1, 0, max(len(self.sF) - 2, 0))
        if len(self.lf) > 1:
            ta = (lf - self.lf[ia]) / (self.lf[ia + 1] - self.lf[ia])
            ia1 = ia + 1
        else:
            ta, ia1 = np.zeros_like(lf), ia
        if len(self.sF) > 1:
            tb = (sF - self.sF[ib]) / (self.sF[ib + 1] - self.sF[ib])
            ib1 = ib + 1
        else:
            tb, ib1 = np.zeros_like(sF), ib
        L = self.lmu
        v = ((1 - ta) * (1 - tb) * L[ia, ib] + ta * (1 - tb) * L[ia1, ib] + (1 - ta) * tb * L[ia, ib1]
             + ta * tb * L[ia1, ib1])
        return np.exp(v)

    def g(self, n_cm3):
        lf = np.clip(np.log(np.maximum(n_cm3 / self.N, 1e-30)), self.g_x[0], self.g_x[-1])
        return np.interp(lf, self.g_x, self.g_y)


def _bern(x):
    x = np.asarray(x, float)
    out = np.empty_like(x)
    small = np.abs(x) < 1e-6
    out[small] = 1 - x[small] / 2
    xs = x[~small]
    with np.errstate(over="ignore"):
        out[~small] = xs / np.expm1(xs)                # → 0 for large x
    return out


def jv_curve(model, L_nm, voltages, n_contact, eps_r=3.0, T=300.0, nodes=201, maxit=80, profiles=None):
    """Steady single-carrier device (charge +q; electrons are the mirror image): Poisson and continuity solved
    together by Newton's method in (ψ, ln n), Scharfetter–Gummel fluxes with μ(F, n) and D = μ k_BT g(n)/q,
    ohmic contacts n = n_contact at both electrodes, voltage continuation from 0. Returns J (A/cm²) per voltage.
    profiles: a dict that receives, per voltage, the profiles at the cell centres (x / nm, n / cm⁻³, F / V cm⁻¹,
    μ(F, n) / cm² V⁻¹ s⁻¹)."""
    voltages = list(voltages)
    if not voltages or not np.isfinite(voltages).all() or min(voltages) < 0:
        raise ValueError("SCLC: finite voltages >= 0 V")
    L = L_nm * 1e-7
    x = L * (0.5 - 0.5 * np.cos(np.linspace(0, np.pi, nodes)))       # finer near the contacts
    h = np.diff(x)
    hm = 0.5 * (h[:-1] + h[1:])
    Vt = KB_EV * T
    eps = eps_r * E0
    m = nodes - 2
    nt_fun = getattr(model, "nt", None) if getattr(model, "traps", None) else None
    tscale = [1.0]                       # continuation in the trap density at V = 0 (deep, dense traps)

    def nt(nn):
        return tscale[0] * nt_fun(nn)
    if nt_fun is None:
        nt = None

    def fluxes(psi, n, scale=False):
        F = -np.diff(psi) / h
        nm = np.sqrt(n[:-1] * n[1:])
        mu = model.mu(nm, F)
        g = model.g(nm)
        D = mu * Vt * g
        dl = np.diff(psi) / (Vt * g)
        a_, b_ = QE * D / h * _bern(dl) * n[:-1], QE * D / h * _bern(-dl) * n[1:]
        return (a_ - b_, a_ + b_) if scale else a_ - b_

    def residual(u, V):
        psi = np.r_[V, u[:m], 0.0]
        n = np.r_[n_contact, np.exp(u[m:]), n_contact]
        q = n[1:-1] + (nt(n[1:-1]) if nt else 0.0)              # mobile + trapped charge
        Rp = (np.diff(psi)[1:] / h[1:] - np.diff(psi)[:-1] / h[:-1]) / hm + QE * q / eps
        J, Sc = fluxes(psi, n, True)
        # relative to the size of the drift and diffusion terms (they cancel near the contacts), with a floor so that
        # nearly empty nodes do not turn rounding into O(1) residuals
        Rc = (J[:-1] - J[1:]) / (Sc[:-1] + Sc[1:] + Sfloor)
        return np.r_[Rp * L ** 2 / Vt / (1 + QE * q / eps * L ** 2 / Vt), Rc]

    def jac(u, V, R0):
        Jm = np.zeros((2 * m, 2 * m))
        for block in (0, 1):
            for c in range(3):
                cols = np.arange(c, m, 3) + block * m
                du = np.zeros(2 * m)
                step = 1e-7 * (1 + np.abs(u[cols]))
                du[cols] = step
                dR = (residual(u + du, V) - R0)
                for col, st in zip(cols, step):
                    k = col - block * m
                    rows = [r_ for r_ in (k - 1, k, k + 1) if 0 <= r_ < m]
                    for r_ in rows:
                        Jm[r_, col] = dR[r_] / st
                        Jm[m + r_, col] = dR[m + r_] / st
        return Jm

    mu_ref = float(np.median(model.mu(np.full(5, n_contact * 1e-4), np.full(5, 1e4))))
    Sfloor = QE * mu_ref * Vt * n_contact * 1e-8 / L        # current scale of a weakly filled node
    # equilibrium guess: carriers diffused in from both contacts
    lam = np.sqrt(eps * Vt / (QE * n_contact))
    d = np.minimum(x, L - x)
    n0 = n_contact / (1 + d / (np.sqrt(2) * lam)) ** 2 + 1.0
    u = np.r_[np.zeros(m), np.log(n0[1:-1])]

    def newton(u, V):
        """Damped Newton with a backtracking line search; returns (u, converged)."""
        R0 = residual(u, V)
        r0 = np.linalg.norm(R0)
        for it in range(maxit):
            Jm = jac(u, V, R0)
            try:
                du = -np.linalg.solve(Jm, R0)
            except np.linalg.LinAlgError:
                du = -np.linalg.lstsq(Jm, R0, rcond=None)[0]
            if not np.all(np.isfinite(du)):
                return u, False
            # clip each component (a global scaling lets nearly singular nodes, e.g. a depleted middle, freeze all)
            du[:m] = np.clip(du[:m], -2 * Vt, 2 * Vt)
            du[m:] = np.clip(du[m:], -1.0, 1.0)
            a_ = 1.0
            for _ in range(12):                                         # backtracking
                un = u + a_ * du
                Rn = residual(un, V)
                rn = np.linalg.norm(Rn)
                if np.isfinite(rn) and (rn < r0 or a_ < 1e-3):
                    break
                a_ *= 0.5
            u, R0, r0 = un, Rn, rn
            if np.abs(R0).max() < 1e-9 or (a_ == 1.0 and np.abs(du[:m]).max() < 1e-9 and np.abs(du[m:]).max() < 1e-8):
                return u, True
        return u, False

    if nt is None:
        u, _ = newton(u, 0.0)
    else:
        tscale[0] = 0.0
        u, _ = newton(u, 0.0)
        s_ = 1e-6
        while tscale[0] < 1.0:
            step = min(1.0, s_)
            tscale[0] = step
            un, ok = newton(u, 0.0)
            if ok:
                u = un
                s_ = step * 10.0 if step < 1.0 else 1.0
                if step >= 1.0:
                    break
            else:
                tscale[0] = step / 10.0
                s_ = step / 3.0
                if step < 1e-12:
                    raise RuntimeError("drift–diffusion with traps did not converge at V = 0")
        tscale[0] = 1.0
    out = []
    Vprev = 0.0
    for V in sorted(set(float(v) for v in voltages)):
        dV = min(0.5, max(V - Vprev, 1e-6))
        while Vprev < V - 1e-12:                                        # continuation with adaptive steps
            Vn = min(V, Vprev + dV)
            ut = u.copy()
            ut[:m] = u[:m] + (Vn - Vprev) * (1 - x[1:-1] / L)          # shift the potential linearly
            un, ok = newton(ut, Vn)
            if ok:
                u, Vprev = un, Vn
                dV = min(dV * 1.5, 2.0)
            else:
                dV *= 0.5
                if dV < 1e-4:
                    raise RuntimeError(f"drift–diffusion did not converge at V = {Vn:.3g} V")
        psi = np.r_[V, u[:m], 0.0]
        n = np.r_[n_contact, np.exp(u[m:]), n_contact]
        out.append((V, float(np.median(fluxes(psi, n)))))
        if profiles is not None:
            Fc = -np.diff(psi) / h
            nc = np.sqrt(n[:-1] * n[1:])
            profiles[V] = {"x_nm": (0.5 * (x[:-1] + x[1:]) * 1e7).tolist(), "n_cm3": nc.tolist(),
                           "F_V_cm": np.abs(Fc).tolist(), "mu": model.mu(nc, Fc).tolist()}
    d_ = dict(out)
    return np.array([d_[float(v)] for v in voltages])


def sclc(net, lam, lam_out, T, L_nm, voltages, eps_r=3.0, barrier=0.2, fracs=None, fields=None, model="mlj",
         hw=0.2, on_progress=None, traps=None, rc=0.0):
    """μ(F, n) table on the z-periodic network → J–V of a single-carrier device of thickness L_nm → μ extracted as in
    experiments. barrier: contact Fermi level below the centre of the DOS (eV; ohmic for small values).
    traps: {"conc_cm3", "depth_eV", "width_eV"}: dilute extrinsic traps (centre ⟨ε⟩ − depth) holding charge in
    equilibrium with the mobile carriers (Poisson), not conducting. rc: series contact resistance / Ω cm²: the
    applied voltage is V + J·rc, and the extraction is repeated on the applied voltages (as in an experiment)."""
    N = site_density(net)
    fracs = np.asarray(fracs if fracs is not None else [1e-6, 1e-5, 1e-4, 1e-3, 1e-2, 5e-2], float)
    fields = np.asarray(fields if fields is not None else [1e4, 1e5, 3e5, 1e6], float)
    tab = mobility_table(net, lam, lam_out, T, fracs, fields, model, hw, on_progress=on_progress)
    tr = None
    if traps and traps.get("conc_cm3", 0) > 0:
        tr = {"N_cm3": float(traps["conc_cm3"]), "E_eV": float(np.mean(net["eps"])) - float(traps["depth_eV"]),
              "width_eV": float(traps.get("width_eV", 0.0))}
    mm = MobilityModel(fracs, fields, tab, net["eps"], T, N, tr)
    eta_c = float(np.mean(net["eps"])) - barrier
    n_c = N * float(fermi(net["eps"], eta_c, T).mean())
    prof = {}
    J = jv_curve(mm, L_nm, voltages, n_c, eps_r, T, profiles=prof)
    ex = extract(voltages, J, L_nm, eps_r)
    vmax = max(float(v) for v in voltages)
    out = {"site_density_cm3": N, "fracs": fracs.tolist(), "fields_V_cm": fields.tolist(), "mu_table": tab.tolist(),
           "einstein_g": [float(einstein_g(net["eps"], f, T)) for f in fracs],
           "profile": {"V": vmax, **prof[vmax]},
           "n_contact_cm3": n_c, "barrier_eV": barrier, "eps_r": eps_r, "thickness_nm": L_nm,
           "voltages": list(map(float, voltages)), "J_A_cm2": J.tolist(), **ex}
    if tr:
        L = L_nm * 1e-7
        out["traps"] = {"conc_cm3": tr["N_cm3"], "depth_eV": float(traps["depth_eV"]), "width_eV": tr["width_eV"],
                        # Lampert trap-filled limit of a single trap level, for orientation
                        "V_TFL_V": float(QE * tr["N_cm3"] * L ** 2 / (2 * eps_r * E0))}
    if rc:
        Vext = np.asarray(voltages, float) + J * rc
        out["rc_ohm_cm2"] = float(rc)
        out["voltages_applied"] = Vext.tolist()
        out["with_rc"] = extract(Vext, J, L_nm, eps_r)
    return out


def mu_density_rows(sc, carrier=""):
    """Rows of the μ(n) table of one sclc() result: n/N, n / cm⁻³, F, μ(F, n), Einstein enhancement g(n)
    (mean field with site exclusion, z direction of the network)."""
    N = sc["site_density_cm3"]
    g = sc.get("einstein_g") or [float("nan")] * len(sc["fracs"])
    rows = []
    for fr, row, gg in zip(sc["fracs"], sc["mu_table"], g):
        for F, mu in zip(sc["fields_V_cm"], row):
            rows.append({"carrier": carrier, "n_over_N": fr, "n_cm3": fr * N, "F_V_cm": F, "mu_cm2_Vs": mu,
                         "einstein_g": gg})
    return rows


def write_mu_density(results, path):
    """CSV of μ(n, F) for every (carrier, sclc result) and the device profiles at the highest voltage."""
    import csv
    rows, prof = [], []
    seen = set()
    for car, sc in results:
        key = (car, tuple(sc["fracs"]), tuple(sc["fields_V_cm"]))
        if key not in seen:                                    # the table does not depend on the thickness
            seen.add(key)
            rows += mu_density_rows(sc, car)
        p = sc.get("profile")
        if p:
            for x, n, F, mu in zip(p["x_nm"], p["n_cm3"], p["F_V_cm"], p["mu"]):
                prof.append({"carrier": car, "thickness_nm": sc["thickness_nm"], "V": p["V"], "x_nm": x, "n_cm3": n,
                             "F_V_cm": F, "mu_cm2_Vs": mu})
    with open(path, "w", newline="", encoding="utf-8-sig") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0].keys()))
        w.writeheader()
        w.writerows(rows)
    ppath = None
    if prof:
        ppath = path[:-4] + "_profile.csv" if path.endswith(".csv") else path + "_profile.csv"
        with open(ppath, "w", newline="", encoding="utf-8-sig") as fh:
            w = csv.DictWriter(fh, fieldnames=list(prof[0].keys()))
            w.writeheader()
            w.writerows(prof)
    return path, ppath


def extract(voltages, J, L_nm, eps_r=3.0):
    """Mott–Gurney μ from the region where the log–log slope is within 2 ± 0.3, and Murgatroyd μ₀, γ from the
    points with V ≥ V_max / 8 (diffusion of the injected carriers raises J at low V and lowers the apparent γ)."""
    V, J = np.asarray(voltages, float), np.asarray(J, float)
    L = L_nm * 1e-7
    eps = eps_r * E0
    ok = J > 0
    lv, lj = np.log(V[ok]), np.log(J[ok])
    sl = np.gradient(lj, lv)
    mg = (sl > 1.7) & (sl < 2.3)
    res = {"slopes": sl.tolist()}
    if mg.sum() >= 2:
        mu_i = J[ok][mg] * 8 * L ** 3 / (9 * eps * V[ok][mg] ** 2)
        res["mu_MG"] = float(np.exp(np.mean(np.log(mu_i))))
        res["mu_MG_range"] = [float(mu_i.min()), float(mu_i.max())]
    hv = V[ok] >= V[ok].max() / 8                       # high-voltage part: diffusion matters least
    if hv.sum() >= 3:
        y = np.log(J[ok][hv] * 8 * L ** 3 / (9 * eps * V[ok][hv] ** 2))
        xs = 0.891 * np.sqrt(V[ok][hv] / L)
        g, c = np.polyfit(xs, y, 1)
        res["mu0_Murgatroyd"] = float(np.exp(c))
        res["gamma_Murgatroyd"] = float(g)
    return res
