"""Energetic disorder of an amorphous or doped film from its MD frames: site energies of every molecule with a
polarizable (Thole) microelectrostatic model, the width σ, its split into a static and a dynamic part, and the spatial
correlation of the site energies.

Site energy of molecule i for carrier state s (cation = hole, anion = electron; S1 / T1 for excitons):
    E_i(s) = Σ_a Δq_a φ_env(a)  − μ0·ΔF − ½ Δμ·ΔF            (filmexc.site_energies; "static" mode: first term only)
Deviations δ_i = E_i − ⟨E⟩_species are the energetic disorder of the hopping sites.

    σ_total   standard deviation of all (frame, molecule) values
    σ_static  standard deviation of the frame-averaged energy of each molecule — the disorder a carrier sees on the
              time scale of hopping (what a KMC or the Gaussian disorder model needs)
    σ_dyn     root-mean-square fluctuation of a molecule around its own average (averages out over many frames)
    C(r)      ⟨δ_i δ_j⟩ / σ² over pairs at centroid distance r (minimum image in x and y; the film is a slab)
              Dipolar glasses give long-range correlation (C ∝ 1/r, correlated disorder model); induction by
              polarizable neighbours gives short-range correlation.
    σ_ΔE      width of the energy difference of neighbouring sites; for uncorrelated sites σ_ΔE = √2 σ, correlation
              lowers it to √(2(1 − C_nn)) σ — the quantity that enters the hopping rates.
Gaussian disorder model (Bässler): μ(T)/μ∞ = exp[−(2σ/3k_BT)²] at zero field; the correlated disorder model has a
weaker temperature dependence and a stronger field dependence (Novikov et al., PRL 81, 4472 (1998)).
"""
import csv
import json

import numpy as np

from . import filmexc as FE
from .polar import COUL

KB_EV = 8.617333262e-5


# ---------------------------------------------------------------------------------------------- site energies
def _static_energy(mols, species, I, box, R, states):
    """Electrostatic term only: Δq of molecule I in the potential of the permanent charges within R (x, y images)."""
    sh = FE.xy_shifts(box, R)
    cen = mols[I]["c"]
    env_X, env_q, ent = [], [], []
    # Preserve molecule-major / image-minor order, including the distance cut-off.
    centers = np.asarray([m["c"] for m in mols])
    for start in range(0,len(mols),512):
        delta = centers[start:start+512,None,:] + sh[None,:,:] - cen
        distances = np.linalg.norm(delta,axis=2)
        keep = distances <= R
        # Resolve numerical ties with the original scalar norm.
        for j,k in zip(*np.where(np.abs(distances-R) < 1e-10)):
            keep[j,k] = np.linalg.norm(delta[j,k]) <= R
        for local,k in zip(*np.where(keep)):
            j = start + int(local)
            s = sh[k]
            if j == I and np.linalg.norm(s) < 1e-9:
                continue
            m = mols[j]
            env_X.append(m["X"] + s)
            env_q.append(species[m["res"]]["q0"])
            ent.append((m, s, len(ent) + 1))
    sp = species[mols[I]["res"]]
    out = {}
    if not env_X:
        return {st: {"static": 0.0, "total": 0.0} for st in states if st in sp["dq"]}
    X = np.concatenate(env_X)
    q = np.concatenate(env_q)
    phi = (q[None, :] / np.linalg.norm(mols[I]["X"][:, None, :] - X[None], axis=-1)).sum(1)
    mps = FE._mp_sources(ent, species)
    if mps is not None:
        from .polar import multipole_field_potential
        phi = phi + multipole_field_potential(mols[I]["X"], np.zeros(len(mols[I]["X"]), int), *mps, field=False)[1]
    ion = FE.ion_multipole_energy(mols[I], sp, X, q, mps) if sp.get("mp_ion") else {}
    for st in states:
        if st in sp["dq"]:
            e = COUL * float(sp["dq"][st] @ phi) + ion.get(st, 0.0)
            out[st] = {"static": e, "total": e}
    return out


def _site_chunk(args):
    """Worker: site energies of the molecules I of one frame (top level so that it can be pickled)."""
    mols, species, box, idx, R, states, mode, r_pol, r_dd = args
    out = []
    for I in idx:
        sts = [s for s in states if s in species[mols[I]["res"]]["dq"]]
        if not sts:
            out.append(None)
            continue
        if mode == "full":
            e, _ = FE.site_energies(mols, species, I, box, R, states=tuple(sts), r_pol=r_pol, r_dd=r_dd or None)
        else:
            e = _static_energy(mols, species, I, box, R, sts)
        out.append({st: {k_: float(x) for k_, x in v.items()} for st, v in e.items()})
    return out


from contextlib import contextmanager
from .parallel_limits import worker_count

@contextmanager
def _pool(n_jobs, initializer=None, initargs=()):
    """Process pool with single-threaded BLAS in the workers (n_jobs processes share the cores)."""
    import os
    from concurrent.futures import ProcessPoolExecutor
    keys = ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS")
    old = {k: os.environ.get(k) for k in keys}
    for k in keys:
        os.environ[k] = "1"
    try:
        # Workers start at first submit. Keep the thread limits until the pool closes.
        with ProcessPoolExecutor(max_workers=worker_count(n_jobs), initializer=initializer,
                                 initargs=initargs) as pool:
            yield pool
    finally:
        for k, v in old.items():
            if v is None:
                os.environ.pop(k, None)
            else:
                os.environ[k] = v


def film_all_sites(frames, species, residues=None, R=20.0, states=("cation", "anion"), mode="full", max_sites=0,
                   seed=5, on_progress=None, geometry="md", r_pol=None, r_dd=10.0, z_period=None, trim=0.0,
                   n_jobs=1, info=None):
    """Site energies of every molecule (or max_sites sampled ones per frame) of the given residues in each frame.
    mode: "full" (charges + Thole induction) or "static" (charges only, ~100× faster).
    r_dd: dipole–dipole interactions truncated at r_dd Å (sparse solver; 0 / None = dense). r_pol: polarizable inner
    zone (outer zone first-order, screened). Benchmark (dense heptacene film, 10 sites, reference dense R = 25 Å):
    dense R = 20 10.2 s / site, rms 2.5–3.3 meV; r_dd = 10: 1.05 s, 2.8–3.2 meV; r_pol = 15: 2.0 s, 2.5–2.6 meV.
    Truncation shifts all sites of a charge by the same amount (absolute level), not the differences.
    geometry: "md" (MD coordinates), "qm" (reference geometry superposed onto each molecule — for λ_out from the
    frame-to-frame fluctuations, so that intramolecular vibrations of the force field are not counted) or "auto"
    (qm for the residues whose molecules match the rigid reference, md for flexible ones; filmcoupling.choose_geometry).
    info: optional dict, receives "geometry_report".
    z_period / trim: periodic in z or surface layers removed (filmexc.z_setup); removed molecules are neither sites
    nor environment; mol keeps the index of the full film (same as film-couplings with the same options).
    n_jobs: worker processes (molecules of all frames split into chunks; same result as n_jobs = 1). On Windows the
    calling script needs the usual  if __name__ == "__main__":  guard (the command line has it).
    Returns (records, boxes): records [{frame, res, mol, x, y, z, <state>: E, <state>_parts}], boxes [(3,3) / (4,3)]."""
    if mode not in ("full", "static"):
        raise ValueError("mode: full or static")
    rng = np.random.default_rng(seed)
    boxes, work = [], []                           # work: (frame, mols, box, orig, idx)
    from .filmcoupling import choose_geometry, superpose, superposed_coords
    allm, rms = [], {}
    for fr in frames:
        mols = FE.map_film(fr, species)
        if geometry != "md":
            superpose(mols, species)
            for m in mols:
                rms.setdefault(m["res"], []).append(m["rmsd"])
        allm.append(mols)
    qm_res, rep = choose_geometry(rms, geometry) if geometry != "md" else (set(), {})
    if info is not None:
        info["geometry_report"] = rep
    for f, (fr, mols) in enumerate(zip(frames, allm)):
        zrep = {}
        keep, box = FE.z_setup(mols, fr["box"], z_period, trim, zrep)   # MD coordinates (same as film-couplings)
        if info is not None and zrep:
            info.setdefault("z_auto", []).append(zrep)
        for m in mols:                            # rigid reference molecules: packing only, no FF vibrations
            if m["res"] in qm_res:
                m["X"] = superposed_coords(m, species)
                m["c"] = m["X"].mean(0)
        orig = [int(k) for k in keep]
        mols = [mols[k] for k in keep]
        boxes.append(box)
        idx = [i for i, m in enumerate(mols) if residues is None or m["res"] in residues]
        if max_sites and len(idx) > max_sites:
            idx = sorted(rng.choice(idx, max_sites, replace=False).tolist())
        work.append((f, mols, box, orig, idx))
    total = sum(len(w[4]) for w in work)
    # chunks: about four per worker over all frames (load balance), at least one per frame
    requested = max(1, int(n_jobs or 1))
    n_jobs = worker_count(requested, total)
    if info is not None:
        info["workers"] = {"requested": requested, "effective": n_jobs}
    if requested != n_jobs:
        print(f"[site-disorder] workers requested={requested}, effective={n_jobs}, sites={total}", flush=True)
    size = max(1, int(np.ceil(total / (4 * n_jobs)))) if n_jobs > 1 else 10
    tasks = []
    for f, mols, box, orig, idx in work:
        for a in range(0, len(idx), size):
            tasks.append((f, idx[a:a + size]))
    byf = {w[0]: w for w in work}
    results = {}
    done = 0

    def report(f, n):
        if on_progress:
            on_progress(f"frame {f + 1}/{len(frames)}: {done}/{total} molecules")
    if n_jobs == 1:
        for t, (f, ch) in enumerate(tasks):
            w = byf[f]
            results[t] = _site_chunk((w[1], species, w[2], ch, R, states, mode, r_pol, r_dd))
            done += len(ch)
            report(f, done)
    else:
        if on_progress and total > 4 * n_jobs and tasks:      # time of one site → total, before days are spent
            import time
            from . import mdguard as MG
            w, t0 = byf[tasks[0][0]], time.monotonic()
            _site_chunk((w[1], species, w[2], tasks[0][1][:1], R, states, mode, r_pol, r_dd))
            hours = (time.monotonic() - t0) * total / n_jobs / 3600
            on_progress(MG.msg("sd_eta", t=MG.duration(hours), n=total, w=n_jobs))
            limit = MG._env("MOBILIS_MAX_HOURS", 0)
            if limit and hours > limit:
                raise MG.SlowRun(MG.msg("eta_long", t=MG.duration(hours), limit=MG.duration(limit)))
        with _pool(n_jobs) as ex:
            fut = {ex.submit(_site_chunk, (byf[f][1], species, byf[f][2], ch, R, states, mode, r_pol, r_dd)): t
                   for t, (f, ch) in enumerate(tasks)}
            from concurrent.futures import as_completed
            for fu in as_completed(fut):
                t = fut[fu]
                results[t] = fu.result()
                done += len(tasks[t][1])
                report(tasks[t][0], done)
    recs = []
    for t, (f, ch) in enumerate(tasks):
        _, mols, box, orig, _ = byf[f]
        for I, e in zip(ch, results[t]):
            if e is None:
                continue
            c = mols[I]["c"]
            rec = {"frame": f, "res": mols[I]["res"], "mol": orig[I], "x": float(c[0]), "y": float(c[1]),
                   "z": float(c[2])}
            for st, v in e.items():
                rec[st] = float(v["total"])
                rec[f"{st}_parts"] = v
            recs.append(rec)
    return recs, boxes


# ---------------------------------------------------------------------------------------------- statistics
def _groups(recs, state, res=None):
    rr = [r for r in recs if state in r and (res is None or r["res"] == res)]
    return rr


def deviations(recs, state):
    """δ = E − mean of the same residue (pooled over frames); the offset between species (traps) is not disorder."""
    means = {}
    for res in {r["res"] for r in recs if state in r}:
        means[res] = float(np.mean([r[state] for r in recs if state in r and r["res"] == res]))
    return {id(r): r[state] - means[r["res"]] for r in recs if state in r}, means


def disorder_stats(recs, state, res=None):
    """σ_total, σ_static (per-molecule frame averages), σ_dyn; mean; per component (static / cross / pol) widths."""
    rr = _groups(recs, state, res)
    if len(rr) < 2:
        raise ValueError(f"fewer than two site energies for {state}")
    E = np.array([r[state] for r in rr])
    out = {"state": state, "res": res or "all", "n": len(rr), "mean_eV": float(E.mean()),
           "sigma_total_eV": float(E.std(ddof=1))}
    by = {}
    for r in rr:
        by.setdefault((r["res"], r["mol"]), []).append(r[state])
    nf = max(len(v) for v in by.values())
    out["frames"] = nf
    if nf > 1:
        avg = np.array([np.mean(v) for v in by.values() if len(v) == nf])
        fl = np.concatenate([np.asarray(v) - np.mean(v) for v in by.values() if len(v) > 1])
        out["sigma_static_eV"] = float(avg.std(ddof=1)) if len(avg) > 1 else None
        out["sigma_dyn_eV"] = float(np.sqrt(np.mean(fl ** 2) * nf / (nf - 1)))
    parts = [k for k in ("static", "cross", "pol") if all(k in r.get(f"{state}_parts", {}) for r in rr)]
    for k in parts:
        out[f"sigma_part_{k}_eV"] = float(np.std([r[f"{state}_parts"][k] for r in rr], ddof=1))
    return out


def _min_image_xy(d, box):
    """Minimum image in x and y for a box with rows a, b, c (a, b in the film plane); also along z for a 4-row box
    (z-periodic, see filmexc.z_setup)."""
    Bf = np.asarray(box, float)
    out = d.copy()
    if len(Bf) == 4:                               # z period first (vector along z)
        L = Bf[3][2]
        out[..., :3] -= np.round(out[..., 2] / L)[..., None] * Bf[3]
    B = Bf[:2, :2]
    inv = np.linalg.inv(B)
    f = out[..., :2] @ inv
    f -= np.round(f)
    out[..., :2] = f @ B
    return out


TREE_MIN = 1500          # films with more sites per frame use the k-d tree for C(r) (memory O(N) instead of O(N²))


def _pair_tree(pos, box):
    """Periodic k-d tree of the centroids for an orthorhombic cell (x, y periodic; z too for a 4-row box), with the
    coordinates wrapped into the cell; None for a non-orthogonal cell."""
    from scipy.spatial import cKDTree
    B = np.asarray(box, float)
    lx, ly = B[0][0], B[1][1]
    if abs(B[0][1]) > 1e-6 or abs(B[1][0]) > 1e-6 or lx <= 0 or ly <= 0:
        return None
    P = np.asarray(pos, float).copy()
    P[:, 0] %= lx
    P[:, 1] %= ly
    if len(B) == 4 and abs(B[3][0]) < 1e-6 and abs(B[3][1]) < 1e-6:
        lz = B[3][2]
        P[:, 2] %= lz
        size = [lx, ly, lz]
    else:
        P[:, 2] -= P[:, 2].min()
        size = [lx, ly, 10 * (P[:, 2].max() + 100.0)]
    try:
        return cKDTree(P, boxsize=size), P
    except ValueError:
        return None


def spatial_correlation(recs, boxes, state, res=None, r_max=30.0, dr=1.0, r_nn=None, average_frames=False):
    """C(r) = ⟨δ_i δ_j⟩/σ² binned by centroid distance (pairs within each frame, minimum image in x, y).
    average_frames: correlate the frame-averaged (static) site energies instead of the instantaneous ones.
    r_nn: neighbour cutoff for σ_ΔE (default: first minimum of the centroid g(r) after its first peak, else 1.3 ×
    the most frequent nearest-neighbour distance). Returns a dict with r, C, counts, fits and σ_ΔE."""
    dev, _ = deviations(recs, state)
    rr = _groups(recs, state, res)
    sets = []
    if average_frames:
        by = {}
        for r in rr:
            by.setdefault((r["res"], r["mol"]), []).append(r)
        pos = np.array([[np.mean([x["x"] for x in v]), np.mean([x["y"] for x in v]), np.mean([x["z"] for x in v])]
                        for v in by.values()])
        val = np.array([np.mean([dev[id(x)] for x in v]) for v in by.values()])
        sets.append((pos, val, boxes[0]))
    else:
        for f in sorted({r["frame"] for r in rr}):
            v = [r for r in rr if r["frame"] == f]
            sets.append((np.array([[r["x"], r["y"], r["z"]] for r in v]), np.array([dev[id(r)] for r in v]), boxes[f]))
    nb = int(np.ceil(r_max / dr))
    num, cnt = np.zeros(nb), np.zeros(nb)
    allv = np.concatenate([s[1] for s in sets])
    var = float(np.mean(allv ** 2))
    nn_d, pairs = [], []
    for pos, val, box in sets:
        if len(pos) < 2:
            continue
        tree = _pair_tree(pos, box) if len(pos) > TREE_MIN else None
        if tree is not None:                     # large films (v2.1): pairs within r_max from a periodic k-d tree
            t, P_ = tree
            ij = t.query_pairs(r_max, output_type="ndarray")
            d = _min_image_xy(P_[ij[:, 1]] - P_[ij[:, 0]], box)
            rv = np.linalg.norm(d, axis=-1)
            prod = val[ij[:, 0]] * val[ij[:, 1]]
            diff = val[ij[:, 0]] - val[ij[:, 1]]
            nn_d.append(t.query(P_, k=2)[0][:, 1])
        else:
            d = _min_image_xy(pos[:, None, :] - pos[None, :, :], box)
            r = np.linalg.norm(d, axis=-1)
            iu = np.triu_indices(len(pos), 1)
            rv = r[iu]
            prod = val[iu[0]] * val[iu[1]]
            diff = val[iu[0]] - val[iu[1]]
            rr_ = r + np.eye(len(pos)) * 1e9
            nn_d.append(rr_.min(1))
        ok = rv < r_max
        b = (rv[ok] / dr).astype(int)
        np.add.at(num, b, prod[ok])
        np.add.at(cnt, b, 1)
        pairs.append((rv[ok], diff[ok]))
    r_c = (np.arange(nb) + 0.5) * dr
    with np.errstate(invalid="ignore", divide="ignore"):
        C = np.where(cnt > 0, num / np.maximum(cnt, 1) / var, np.nan)
    nn = np.concatenate(nn_d) if nn_d else np.array([np.nan])
    if r_nn is None:
        # g(r) shape from the pair counts per shell volume: first minimum after the first maximum
        shell = cnt / np.maximum(r_c ** 2, 1e-9)
        first = int(np.nanargmax(shell[: max(2, int(15 / dr))]))
        mins = [k for k in range(first + 1, nb - 1) if shell[k] <= shell[k - 1] and shell[k] <= shell[k + 1]]
        r_nn = r_c[mins[0]] if mins else 1.3 * float(np.median(nn))
    rv_all = np.concatenate([p[0] for p in pairs])
    df_all = np.concatenate([p[1] for p in pairs])
    near = rv_all <= r_nn
    sigma = float(np.sqrt(var))
    s_de = float(np.sqrt(np.mean(df_all[near] ** 2))) if near.any() else float("nan")
    C_nn = float(np.average(C[(r_c <= r_nn) & (cnt > 0)], weights=cnt[(r_c <= r_nn) & (cnt > 0)])) \
        if ((r_c <= r_nn) & (cnt > 0)).any() else float("nan")
    out = {"state": state, "res": res or "all", "static_average": bool(average_frames), "r": r_c.tolist(),
           "C": [None if not np.isfinite(x) else float(x) for x in C], "counts": cnt.astype(int).tolist(),
           "sigma_eV": sigma, "r_nn_A": float(r_nn), "nearest_neighbour_A": float(np.median(nn)),
           "sigma_dE_nn_eV": s_de, "sigma_dE_uncorrelated_eV": float(np.sqrt(2) * sigma),
           "C_nn": C_nn, "n_pairs_nn": int(near.sum())}
    out.update(_fits(r_c, C, cnt, r_nn))
    return out


def _fits(r, C, cnt, r_nn, min_count=20):
    """C(r) beyond the first shell: exponential A e^(−r/ξ) and dipolar-like A (r_nn/r)^p (log–log line)."""
    ok = (cnt >= min_count) & np.isfinite(C)
    m = np.zeros_like(ok)
    for k in np.where(ok & (r >= r_nn))[0]:  # continuous decay after the first shell, up to the first C ≤ 0.01
        if C[k] <= 0.01:
            break
        m[k] = True
    out = {"xi_A": None, "power": None}
    if m.sum() >= 3:
        x, y = r[m], np.log(C[m])
        w = np.sqrt(cnt[m])
        p = np.polyfit(x, y, 1, w=w)
        if p[0] < 0:
            out["xi_A"] = float(-1 / p[0])
        q = np.polyfit(np.log(x), y, 1, w=w)
        out["power"] = float(-q[0])
    return out


def gdm_ratio(sigma_eV, T=300.0):
    """Gaussian disorder model, zero field: μ/μ∞ = exp[−(2σ/3kT)²]; also σ/kT."""
    s = sigma_eV / (KB_EV * T)
    return {"sigma_over_kT": float(s), "mu_over_mu_inf": float(np.exp(-(2 * s / 3) ** 2))}


# ---------------------------------------------------------------------------------------------- output
def write_sites_csv(path, recs, states):
    """One row per (frame, molecule): position and site energies — the input of a correlated-disorder KMC."""
    with open(path, "w", newline="", encoding="utf-8") as fh:
        w = csv.writer(fh)
        w.writerow(["frame", "res", "mol", "x_A", "y_A", "z_A"] + [f"E_{s}_eV" for s in states])
        for r in recs:
            w.writerow([r["frame"], r["res"], r["mol"], f"{r['x']:.3f}", f"{r['y']:.3f}", f"{r['z']:.3f}"]
                       + [f"{r[s]:.5f}" if s in r else "" for s in states])
    return path


def plot(path, recs, stats, corr, T=300.0):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    sts = [c["state"] for c in corr]
    fig, axs = plt.subplots(2, len(sts), figsize=(3.4 * len(sts), 5.4), squeeze=False)
    cols = ["#3C5DA8", "#C8423B", "#4E9F6E", "#D4A23A"]
    for k, (c, st) in enumerate(zip(corr, sts)):
        dev, _ = deviations(recs, st)
        v = 1000 * np.array(list(dev.values()))
        ax = axs[0][k]
        ax.hist(v, bins=30, color=cols[k % 4], alpha=0.75, density=True)
        s = 1000 * c["sigma_eV"]
        x = np.linspace(v.min(), v.max(), 200)
        ax.plot(x, np.exp(-0.5 * (x / s) ** 2) / (s * np.sqrt(2 * np.pi)), color="k", lw=0.8)
        ss = next((d for d in stats if d["state"] == st and d["res"] == "all"), {})
        lab = f"σ {s:.0f} meV" + (f"\nσ_static {1000 * ss['sigma_static_eV']:.0f} meV"
                                     if ss.get("sigma_static_eV") else "")
        ax.text(0.97, 0.95, lab, transform=ax.transAxes, ha="right", va="top", fontsize=8)
        ax.set_xlabel(f"δE ({st}) / meV")
        ax.set_ylabel("density / meV⁻¹")
        ax.set_title(st, fontsize=9)
        ax = axs[1][k]
        r = np.array(c["r"])
        C = np.array([np.nan if x is None else x for x in c["C"]])
        ok = np.array(c["counts"]) >= 20
        ax.plot(r[ok], C[ok], "o-", ms=3, color=cols[k % 4])
        ax.axhline(0, color="0.6", lw=0.6)
        ax.axvline(c["r_nn_A"], color="0.6", lw=0.6, ls="--")
        txt = f"C_nn {c['C_nn']:.2f}\nσ_ΔE {1000 * c['sigma_dE_nn_eV']:.0f} meV (√2σ {1000 * c['sigma_dE_uncorrelated_eV']:.0f})"
        if c.get("xi_A"):
            txt += f"\nξ {c['xi_A']:.1f} Å"
        ax.text(0.97, 0.95, txt, transform=ax.transAxes, ha="right", va="top", fontsize=8)
        ax.set_xlabel("r / Å")
        ax.set_ylabel("C(r)")
    fig.tight_layout()
    fig.savefig(path, dpi=200)
    plt.close(fig)
    return path


def write_json(path, obj):
    with open(path, "w", encoding="utf-8") as fh:
        json.dump(obj, fh, ensure_ascii=False, indent=1, default=float)
    return path


# ---------------------------------------------------------------------------------------------- thermal mean shift
def mean_shift(recs, ref_recs, state):
    """Shift of the mean site energy of the MD frames against a reference structure (e.g. the minimized crystal or
    the 0 K film), per residue: Δ = ⟨E⟩_MD − ⟨E⟩_ref, with the widths of both. Thermal disorder moves the levels as
    a whole (Landi et al., J. Mater. Chem. C (2025), doi:10.1039/D5TC03115J); a common shift of all sites does not
    change the mobility of a one-component film, but it changes trap depths of guests, injection barriers and the
    comparison with measured IP / EA."""
    out = []
    for res in sorted({r["res"] for r in recs if state in r}):
        md = np.array([r[state] for r in recs if state in r and r["res"] == res])
        rf = np.array([r[state] for r in ref_recs if state in r and r["res"] == res])
        if not len(md) or not len(rf):
            continue
        out.append({"state": state, "res": res, "n_md": int(len(md)), "n_ref": int(len(rf)),
                    "mean_md_eV": float(md.mean()), "mean_ref_eV": float(rf.mean()),
                    "shift_eV": float(md.mean() - rf.mean()),
                    "shift_err_eV": float(md.std(ddof=1) / np.sqrt(len(md))) if len(md) > 1 else None,
                    "sigma_md_eV": float(md.std(ddof=1)) if len(md) > 1 else 0.0,
                    "sigma_ref_eV": float(rf.std(ddof=1)) if len(rf) > 1 else 0.0})
    return out


def level_table(recs, state, gas=None, k_onset=2.0, res=None):
    """Solid-state level of a carrier split as in Mondal et al., Chem. Phys. Rev. 2, 031304 (2021), Table II:
    gas-phase value, mean electrostatic shift (permanent charges), mean induction shift (Thole), mean level, σ and the
    onset compared with UPS / PESA (IE) or IPES (EA): IE_onset = ⟨IE⟩ − kσ, EA_onset = ⟨EA⟩ + kσ (k = 2 in the paper).

    Sign convention of the shifts: they are changes of the level itself.
        hole      IE = IE_gas + ΔE(cation)  →  ΔIE_elec = ⟨static⟩, ΔIE_ind = ⟨cross + pol⟩
        electron  EA = EA_gas − ΔE(anion)   →  ΔEA_elec = −⟨static⟩, ΔEA_ind = −⟨cross + pol⟩
    gas: {"IP": eV} for cations, {"EA": eV} for anions (per residue), or None (shifts only)."""
    if state not in ("cation", "anion"):
        raise ValueError("level_table: cation or anion")
    rr = _groups(recs, state, res)
    if len(rr) < 2:
        raise ValueError(f"fewer than two site energies for {state}")
    E = np.array([r[state] for r in rr])
    have = all("static" in r.get(f"{state}_parts", {}) for r in rr)
    st = np.array([r[f"{state}_parts"]["static"] for r in rr]) if have else None
    ind = (E - st) if have else None
    sgn = 1.0 if state == "cation" else -1.0
    out = {"state": state, "res": res or "all", "n": len(rr), "sigma_eV": float(E.std(ddof=1)),
           "shift_total_eV": float(sgn * E.mean()), "k_onset": float(k_onset)}
    if have:
        out["shift_elec_eV"] = float(sgn * st.mean())
        out["shift_ind_eV"] = float(sgn * ind.mean())
    key = "IP" if state == "cation" else "EA"
    g = (gas or {}).get(res) if res else None
    if g is None and gas:
        vals = {v.get(key) for v in gas.values() if key in v}
        g = {key: vals.pop()} if len(vals) == 1 else None
    if g and key in g:
        out["gas_eV"] = float(g[key])
        out["mean_eV"] = float(g[key] + out["shift_total_eV"])
        out["onset_eV"] = float(out["mean_eV"] - sgn * k_onset * out["sigma_eV"])
    return out
