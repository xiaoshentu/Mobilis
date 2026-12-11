# -*- coding: utf-8 -*-
"""Diabatic states and couplings from one excited-state calculation: generalized Mulliken–Hush (GMH) and fragment
charge difference (FCD).

Adiabatic states n (energies E_n, ground state 0 optional) mix locally excited (LE) and charge-transfer (CT)
character. A diabatic basis is defined by diagonalizing, within the chosen states, an operator that measures where
the charge sits:

    GMH (Cave & Newton 1996):  the dipole component along the transfer axis e,   M_nm = μ_nm · e
    FCD (Voityuk & Rösch 2002): the charge difference between donor and acceptor, M_nm = Δq_nm = q_nm(D) − q_nm(A)

M = U m Uᵀ;  the diabatic Hamiltonian is H_d = Uᵀ diag(E) U, its off-diagonal elements are the couplings and its
diagonal the diabatic energies. With two states both reduce to the closed forms
    V = M_12 ΔE / sqrt((M_11 − M_22)² + 4 M_12²).

Everything is built from the Gaussian TD output and the fchk of the same calculation, without extra properties:
the excitation vectors c_ia printed for every state (normalized to Σ c² = ½ on the printed part, closed-shell
singlets or triplets) give the one-particle densities in the MO basis

    ground:              D_0 = 2 on the occupied orbitals
    state n (difference): ΔD_n,ij = −2 Σ_a c^n_ia c^n_ja,   ΔD_n,ab = 2 Σ_i c^n_ia c^n_ib
    transition 0→n:       T_0n,ia = √2 c^n_ia            (singlets; zero for triplets)
    transition n→m:       T_nm,ij = −2 Σ_a c^n_ia c^m_ja,  T_nm,ab = 2 Σ_i c^n_ia c^m_ib   (same multiplicity)

(the Tamm–Dancoff / CIS forms; de-excitation amplitudes are left out). Löwdin atomic populations p_A = Σ_μ∈A
(O D Oᵀ)_μμ with O = S^½ C give the fragment charges for FCD and, as point charges at the nuclei, the dipoles for GMH
(μ_nm = −Σ_A p_A(T_nm) R_A, μ_nn = Σ_A (Z_A − p_A(D_n)) R_A). A full dipole table (state and transition dipoles
between all states, 'i j μx μy μz') can replace the point-charge dipoles for GMH.
"""
import numpy as np

BOHR = 0.529177210903
DEBYE_PER_EA = 4.80320
HC = 1239.841984


# ---------------------------------------------------------------------------------------------- densities
def amplitudes(log, states, nocc, nmo):
    """{n: (c matrix nmo × nmo with c[i, a] set, multiplicity text, E_eV)} from the last TD block."""
    from .orbplot import parse_td_configs
    out = {}
    for n in states:
        configs, e, mult = parse_td_configs(log, n)
        if not configs:
            raise ValueError(f"state {n}: no configurations printed (use IOp(9/40=3) or a smaller threshold)")
        if any(c[3] == "B" for c in configs):
            raise ValueError("unrestricted TD outputs are not supported (closed-shell ground states only)")
        c = np.zeros((nmo, nmo))
        for i, a, v, _ in configs:
            if i > nocc or a <= nocc:
                continue
            c[i - 1, a - 1] += v
        norm2 = (c ** 2).sum()
        if norm2 <= 0:
            raise ValueError(f"state {n}: empty excitation vector")
        c *= np.sqrt(0.5 / norm2)
        out[n] = (c, mult.split("-")[0], e)
    return out


def density_mo(cn, cm, nocc):
    """CIS one-particle (transition) density between two excited states in the MO basis (difference density if
    cn is cm)."""
    occ = slice(0, nocc)
    vir = slice(nocc, cn.shape[1])
    D = np.zeros_like(cn)
    X, Y = cn[occ, vir], cm[occ, vir]
    D[occ, occ] = -2.0 * X @ Y.T
    D[vir, vir] = 2.0 * X.T @ Y
    return D


def transition_from_ground(cn, nocc):
    D = np.zeros_like(cn)
    D[:nocc, nocc:] = np.sqrt(2.0) * cn[:nocc, nocc:]
    return 0.5 * (D + D.T)                                       # symmetric part: what populations see


def populations(D_mo, O, atom_of_bf, natom):
    """Löwdin atomic populations of a density (or transition density) given in the MO basis."""
    DA = O @ D_mo @ O.T
    d = np.diag(DA)
    return np.bincount(atom_of_bf, weights=d, minlength=natom)


def state_matrices(fchk, log, states, include_ground=True):
    """Atomic population matrix P[k, l, A] over the basis [0?] + states and the energies (eV)."""
    from .ctnumber import lowdin_vectors
    from .wavefunction import Wavefunction
    wfn = Wavefunction(fchk)
    if wfn.open_shell:
        raise ValueError(f"{fchk}: open-shell wavefunction (closed-shell ground states only)")
    O = lowdin_vectors(wfn)
    nocc, nmo = wfn.nalpha, O.shape[1]
    amp = amplitudes(log, states, nocc, nmo)
    basis = ([0] if include_ground else []) + list(states)
    nat = len(wfn.Z)
    P = np.zeros((len(basis), len(basis), nat))
    D0 = np.zeros((nmo, nmo))
    D0[np.arange(nocc), np.arange(nocc)] = 2.0
    p0 = populations(D0, O, wfn.atom_of_bf, nat)
    E = []
    mults = []
    for k, n in enumerate(basis):
        if n == 0:
            E.append(0.0)
            mults.append("Singlet")
        else:
            E.append(amp[n][2])
            mults.append(amp[n][1])
        for l, m in enumerate(basis):
            if l < k:
                continue
            if n == 0 and m == 0:
                v = p0
            elif n == 0:
                v = populations(transition_from_ground(amp[m][0], nocc), O, wfn.atom_of_bf, nat) \
                    if amp[m][1].lower().startswith("sing") else np.zeros(nat)
            elif n == m:
                v = p0 + populations(density_mo(amp[n][0], amp[n][0], nocc), O, wfn.atom_of_bf, nat)
            elif amp[n][1] != amp[m][1]:
                v = np.zeros(nat)
            else:
                Dnm = density_mo(amp[n][0], amp[m][0], nocc)
                v = populations(0.5 * (Dnm + Dnm.T), O, wfn.atom_of_bf, nat)
            P[k, l] = P[l, k] = v
    R = wfn.coords * BOHR                                        # Å
    return {"basis": basis, "E": np.array(E), "mult": mults, "P": P, "Z": wfn.zeff, "R": R, "symbols": wfn.symbols}


def fcd_matrix(sm, frags, donor, acceptor):
    """Δq_kl = q_kl(D) − q_kl(A) (charges = Z − populations on the diagonal, −populations off the diagonal)."""
    iD, iA = frags[donor], frags[acceptor]
    P = sm["P"]
    n = len(sm["basis"])
    M = np.zeros((n, n))
    for k in range(n):
        for l in range(n):
            if k == l:
                q = sm["Z"] - P[k, k]
            else:
                q = -P[k, l]
            M[k, l] = q[iD].sum() - q[iA].sum()
    return M


def dipole_matrix(sm):
    """Point-charge dipoles (e Å) μ_kl, shape (n, n, 3)."""
    P, R, Z = sm["P"], sm["R"], sm["Z"]
    n = len(sm["basis"])
    mu = np.zeros((n, n, 3))
    for k in range(n):
        for l in range(n):
            q = (Z - P[k, k]) if k == l else -P[k, l]
            mu[k, l] = q @ R
    return mu


def dipole_matrix_from_table(path, basis):
    """Dipoles (converted to e Å) from a table 'i j μx μy μz' in atomic units (e bohr)."""
    from .tpa import read_dipoles
    tab, _ = read_dipoles(path)
    n = len(basis)
    mu = np.zeros((n, n, 3))
    miss = []
    for k, a in enumerate(basis):
        for l, b in enumerate(basis):
            if (a, b) in tab:
                mu[k, l] = tab[(a, b)] * BOHR
            else:
                miss.append((a, b))
    return mu, miss


# ---------------------------------------------------------------------------------------------- diabatization
def diabatize(E, M, tol=0.2):
    """H_d = Uᵀ diag(E) U with M = U diag(m) Uᵀ; diabatic states ordered by m. Returns (H_d, m, U).

    States whose operator values agree within tol (e.g. two local excitations, both with Δq ≈ 0) are not told apart
    by M; inside each such group the Hamiltonian is diagonalized instead, so that degenerate diabats stay uncoupled
    and keep their own energies rather than an arbitrary mixture."""
    M = 0.5 * (np.asarray(M, float) + np.asarray(M, float).T)
    E = np.asarray(E, float)
    m, U = np.linalg.eigh(M)
    groups, cur = [], [0]
    for k in range(1, len(m)):
        if m[k] - m[cur[-1]] < tol:
            cur.append(k)
        else:
            groups.append(cur)
            cur = [k]
    groups.append(cur)
    for g in groups:
        if len(g) > 1:
            Ug = U[:, g]
            hb = Ug.T @ np.diag(E) @ Ug
            w, V = np.linalg.eigh(0.5 * (hb + hb.T))
            U[:, g] = Ug @ V
    H = U.T @ np.diag(E) @ U
    return H, m, U


def two_state(E1, E2, M11, M22, M12):
    """Closed form |V| = |M12| ΔE / sqrt((M11 − M22)² + 4 M12²)."""
    d = np.sqrt((M11 - M22) ** 2 + 4 * M12 ** 2)
    return float(abs(M12) * abs(E2 - E1) / d) if d > 0 else 0.0


def axis_from(sm, frags, donor, acceptor, spec=None):
    """Unit vector of the transfer: given x,y,z, else from the donor centroid to the acceptor centroid."""
    if spec:
        v = np.array([float(x) for x in str(spec).replace(",", " ").split()], float)
    else:
        R = sm["R"]
        v = R[frags[acceptor]].mean(0) - R[frags[donor]].mean(0)
    n = np.linalg.norm(v)
    if n == 0:
        raise ValueError("transfer axis of zero length")
    return v / n


def analyse(fchk, log, states, frag_specs, donor=None, acceptor=None, method="both", include_ground=False,
            axis=None, dipoles=None):
    from .ctnumber import parse_fragments
    sm = state_matrices(fchk, log, states, include_ground)
    frags = parse_fragments(frag_specs, len(sm["Z"]))
    names = list(frags)
    donor = donor or names[0]
    acceptor = acceptor or names[1]
    if donor not in frags or acceptor not in frags or donor == acceptor:
        raise ValueError(f"donor and acceptor must be two of the fragments {', '.join(names)}")
    E = sm["E"]
    res = {"fchk": str(fchk), "log": str(log), "basis": sm["basis"], "mult": sm["mult"], "E_eV": E.tolist(),
           "donor": donor, "acceptor": acceptor, "fragments": {k: [i + 1 for i in v] for k, v in frags.items()},
           "methods": {}}
    dq = fcd_matrix(sm, frags, donor, acceptor)
    res["delta_q"] = dq.tolist()
    if method in ("fcd", "both"):
        H, m, U = diabatize(E, dq)
        res["methods"]["fcd"] = _pack(H, m, U, dq, sm["basis"])
    if method in ("gmh", "both"):
        e = axis_from(sm, frags, donor, acceptor, axis)
        miss = []
        if dipoles:
            mu, miss = dipole_matrix_from_table(dipoles, sm["basis"])
        else:
            mu = dipole_matrix(sm)
        Mg = mu @ e
        H, m, U = diabatize(E, Mg)
        out = _pack(H, m, U, dq, sm["basis"])
        out["axis"] = e.tolist()
        out["dipole_source"] = "table" if dipoles else "Löwdin point charges"
        out["mu_axis_eA"] = Mg.tolist()
        out["missing_dipoles"] = miss
        res["methods"]["gmh"] = out
    return res


def _pack(H, m, U, dq, basis):
    """Diabatic energies, couplings (meV), the operator eigenvalues and each diabatic state's charge transfer
    (Δq in the diabatic basis) and its adiabatic composition."""
    dq_d = U.T @ dq @ U
    n = len(basis)
    couplings = [{"i": i + 1, "j": j + 1, "V_meV": float(abs(H[i, j]) * 1000)} for i in range(n) for j in range(i + 1, n)]
    comp = [{str(basis[k]): float(U[k, i] ** 2) for k in range(n)} for i in range(n)]
    return {"H_eV": H.tolist(), "E_diabatic_eV": np.diag(H).tolist(), "operator_eigenvalues": m.tolist(),
            "delta_q_diabatic": np.diag(dq_d).tolist(), "couplings": couplings, "composition": comp}


def summary_lines(res):
    lines = []
    b = res["basis"]
    lines.append("adiabatic states: " + ", ".join(
        f"{'S0' if n == 0 else str(n)} {e:.3f} eV ({m[0]})" for n, e, m in zip(b, res["E_eV"], res["mult"])))
    lines.append(f"Δq = q({res['donor']}) − q({res['acceptor']}) per state: " +
                 ", ".join(f"{res['delta_q'][k][k]:+.2f}" for k in range(len(b))))
    for meth, d in res["methods"].items():
        lines.append(f"{meth.upper()} diabatic states" + (f" ({d['dipole_source']})" if meth == "gmh" else "") + ":")
        for i, (e, q, c) in enumerate(zip(d["E_diabatic_eV"], d["delta_q_diabatic"], d["composition"])):
            main = max(c, key=c.get)
            lines.append(f"  d{i + 1}: E = {e:.3f} eV, Δq = {q:+.2f} ({_char(q)}), largest weight: state {main} "
                         f"({c[main]:.2f})")
        for cp in d["couplings"]:
            lines.append(f"  |V(d{cp['i']}, d{cp['j']})| = {cp['V_meV']:.1f} meV")
    return lines


def _char(dq):
    a = abs(dq)
    return "CT" if a > 1.4 else ("partial CT" if a > 0.5 else "local")
