"""Optimal tuning of the range-separation parameter ω (IP tuning; Stein, Kronik & Baer, JACS 131, 2818 (2009)).

For each ω, three single points at a fixed geometry (neutral N, cation N−1, anion N+1) give
    J_IP(ω) = ε_HOMO(N) + IP(N),   IP(N) = E(N−1) − E(N)
    J_EA(ω) = ε_HOMO(N+1) + IP(N+1) = ε_HOMO(N+1) + E(N) − E(N+1)
    J(ω)    = sqrt(J_IP² + J_EA²)          → ω* = argmin J
Gaussian sets ω of a range-separated functional with IOp(3/107=MMMMM00000, 3/108=MMMMM00000), ω = MMMMM × 10⁻⁴ bohr⁻¹.
A solvent (PCM) can be added, but tuning is normally done in the gas phase (screened tuning in a dielectric lowers ω
strongly and is a different scheme). For solid-state levels Lin et al. (Front. Chem. 9, 800027 (2021)) tune in a
generic PCM with ε = 3 (omega-gen --eps 3) with J = |J_IP| + |J_EA| (omega-read --j-form l1); ω* is then
0.01–0.04 bohr⁻¹, so start the grid low (e.g. --omegas 0.005:0.06:0.005).
"""
import glob
import os
import re

import numpy as np

HARTREE_EV = 27.211386245988


def iop_code(omega):
    return f"{int(round(omega * 1e4)):05d}00000"


def omega_iop(omega):
    c = iop_code(omega)
    return f"iop(3/107={c},3/108={c})"


def write_omega(outdir, name, sym, X, omegas, functional="wb97xd", basis="6-31g(d)", nproc=32, mem="40GB",
                solvent=None, charge=0, mult=1, eps=None, eps_inf=None):
    """One input per ω with three Link1 jobs (N, N−1, N+1). eps: PCM with a generic dielectric (solvent=generic,read;
    Eps / EpsInf after the geometry) instead of a named solvent. Returns the written file names."""
    d = os.path.join(outdir, name)
    os.makedirs(d, exist_ok=True)
    scrf = f" scrf=(pcm,solvent={solvent})" if solvent else ""
    tail = ""
    if eps:
        scrf = " scrf=(pcm,solvent=generic,read)"
        tail = f"eps={eps:g}\nepsinf={(eps_inf or eps):g}\n\n"
    geo = "\n".join(f" {s:<2s} {x:14.8f} {y:14.8f} {z:14.8f}" for s, (x, y, z) in zip(sym, X))
    written = []
    for w in omegas:
        tag = f"{name}_w{int(round(w * 1e4)):04d}"
        blocks = []
        for lab, q, m in (("N", charge, mult), ("cation", charge + 1, 2 if mult == 1 else mult - 1),
                          ("anion", charge - 1, 2 if mult == 1 else mult + 1)):
            u = "u" if m != 1 else ""
            route = f"#p {u}{functional}/{basis} {omega_iop(w)}{scrf} nosymm scf=(xqc,maxcycle=300) pop=regular"
            blocks.append("\n".join([f"%chk={tag}_{lab}.chk", f"%nprocshared={nproc}", f"%mem={mem}", route, "",
                                     f"{name} omega={w:.4f} {lab}", "", f"{q} {m}", geo, ""] + ([tail.rstrip("\n"), "", ""] if tail else [""])))
        fn = os.path.join(d, tag + ".gjf")
        with open(fn, "w", newline="\r\n") as fh:
            fh.write("--Link1--\n".join(blocks))
        written.append(os.path.basename(fn))
    return written


def _sections(text):
    parts = re.split(r"\n\s*Initial command:", text)
    return parts[1:] if len(parts) > 1 else [text]


def _nums(line):
    return [float(v) for v in re.findall(r"-?\d+\.\d+", line.split("--", 1)[1].replace("-", " -"))]


def _parse_section(t):
    cm = re.search(r"Charge\s*=\s*(-?\d+)\s+Multiplicity\s*=\s*(\d+)", t)
    e = re.findall(r"SCF Done:\s+E\([^)]*\)\s*=\s*(-?\d+\.\d+)", t)
    if not cm or not e:
        return None
    homo, last_occ, homo_b, last_occ_b = None, None, None, None
    for line in t.split("\n"):
        s = line.strip()
        if s.startswith("Alpha  occ. eigenvalues"):
            last_occ = _nums(s)[-1]
        elif s.startswith("Alpha virt. eigenvalues") and last_occ is not None:
            homo, last_occ = last_occ, None
        elif s.startswith("Beta  occ. eigenvalues"):
            last_occ_b = _nums(s)[-1]
        elif s.startswith("Beta virt. eigenvalues") and last_occ_b is not None:
            homo_b, last_occ_b = last_occ_b, None
    if homo is None:
        return None
    # the highest occupied spin orbital (alpha for doublets with an extra alpha electron)
    top = homo if homo_b is None else max(homo, homo_b)
    return {"charge": int(cm.group(1)), "mult": int(cm.group(2)), "E": float(e[-1]), "homo": top,
            "ok": "Normal termination" in t}


def read_omega_file(path):
    t = open(path, encoding="utf-8", errors="ignore").read()
    secs = [s for s in (_parse_section(x) for x in _sections(t)) if s]
    return secs


def read_omega(folder, name=None, neutral_charge=0, j_form="l2"):
    """Table of ω, energies, J_IP, J_EA, J (eV) from all outputs in the folder. j_form: l2 = sqrt(J_IP² + J_EA²),
    l1 = |J_IP| + |J_EA| (the target function of Sun et al. used by Lin et al., Front. Chem. 9, 800027 (2021))."""
    rows = []
    for out in sorted(glob.glob(os.path.join(folder, "*_w[0-9][0-9][0-9][0-9].out")) +
                      glob.glob(os.path.join(folder, "*_w[0-9][0-9][0-9][0-9].log"))):
        m = re.search(r"_w(\d{4})\.(out|log)$", out)
        w = int(m.group(1)) / 1e4
        secs = read_omega_file(out)
        by = {s["charge"]: s for s in secs}
        q = neutral_charge
        if not all(k in by for k in (q, q + 1, q - 1)):
            rows.append({"omega": w, "file": os.path.basename(out), "complete": False})
            continue
        N, C, A = by[q], by[q + 1], by[q - 1]
        ip = (C["E"] - N["E"]) * HARTREE_EV
        ea = (N["E"] - A["E"]) * HARTREE_EV
        jip = N["homo"] * HARTREE_EV + ip
        jea = A["homo"] * HARTREE_EV + ea
        rows.append({"omega": w, "file": os.path.basename(out), "complete": True, "IP_eV": ip, "EA_eV": ea,
                     "eHOMO_N_eV": N["homo"] * HARTREE_EV, "eHOMO_anion_eV": A["homo"] * HARTREE_EV,
                     "J_IP": jip, "J_EA": jea,
                     "J": float(abs(jip) + abs(jea)) if j_form == "l1" else float(np.hypot(jip, jea)), "j_form": j_form})
    rows.sort(key=lambda r: r["omega"])
    return rows


def optimal_omega(rows):
    """ω* from the minimum of J(ω): parabola through the lowest point and its neighbours (or the grid minimum)."""
    r = [x for x in rows if x.get("complete")]
    if len(r) < 2:
        return None
    w = np.array([x["omega"] for x in r])
    J = np.array([x["J"] for x in r])
    k = int(np.argmin(J))
    if 0 < k < len(r) - 1:
        a, b, c = np.polyfit(w[k - 1:k + 2], J[k - 1:k + 2], 2)
        if a > 0:
            ws = -b / (2 * a)
            if w[k - 1] <= ws <= w[k + 1]:
                return {"omega": float(ws), "J": float(np.polyval([a, b, c], ws)), "interior": True}
    return {"omega": float(w[k]), "J": float(J[k]), "interior": 0 < k < len(r) - 1}


def omega_figure(rows, best, out, title=""):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    r = [x for x in rows if x.get("complete")]
    w = [x["omega"] for x in r]
    fig, ax = plt.subplots(figsize=(4.4, 3.2))
    ax.plot(w, [x["J"] for x in r], "o-", color="#C8423B", label="J")
    ax.plot(w, [abs(x["J_IP"]) for x in r], "s--", color="#3C5DA8", ms=4, label="|J_IP|")
    ax.plot(w, [abs(x["J_EA"]) for x in r], "^--", color="#4E9F6E", ms=4, label="|J_EA|")
    if best:
        ax.axvline(best["omega"], color="0.4", ls=":", lw=1)
        ax.text(best["omega"], ax.get_ylim()[1] * 0.95, f" ω* = {best['omega']:.3f}", va="top", fontsize=8)
    ax.set_xlabel("ω / bohr⁻¹")
    ax.set_ylabel("J / eV")
    ax.legend(frameon=False, fontsize=8)
    if title:
        ax.set_title(title, fontsize=9)
    for s in ("top", "right"):
        ax.spines[s].set_visible(False)
    fig.tight_layout()
    fig.savefig(out, dpi=300, facecolor="white")
    plt.close(fig)
    return out
