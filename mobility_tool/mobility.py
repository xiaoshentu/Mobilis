"""Marcus 跳跃速率 + Einstein 关系计算迁移率。

  k_i = (2π/ħ) |J_i|^2 (4π λ k_B T)^(-1/2) exp[-(λ + ΔG)^2 / (4 λ k_B T)]
  标量 (默认): D = (1/2n) Σ_i m_i r_i² k_i；含 P_i 的 DG 结果仅供比较
  张量 (需给出跳跃矢量): D_ab = 1/2 Σ_i k_i r_ia r_ib   (晶格随机行走的严格长时极限)
  μ = e D / (k_B T)
"""
import json
from pathlib import Path

import numpy as np

KB_EV = 8.617333262e-5         # eV/K
HBAR_EVS = 6.582119569e-16     # eV·s
ANG2CM = 1e-8


def marcus_rate(j_ev, lam_ev, temperature, dg_ev=0.0):
    kt = KB_EV * temperature
    return (2 * np.pi / HBAR_EVS) * j_ev ** 2 / np.sqrt(4 * np.pi * lam_ev * kt) \
        * np.exp(-(lam_ev + dg_ev) ** 2 / (4 * lam_ev * kt))


# ----------------------------------------------------------------------------------------------
# 非绝热–绝热统一速率 (rate="marcus-lz")
#   k = κ_el ν_n exp[−(ΔE_a − Δ)/kT]   (Brunschwig, Logan, Newton, Sutin, JACS 1980, 102, 5798;
#                                        Oberhofer, Blumberger, PCCP 2012, 14, 13846)
#   κ_el = 2P/(1+P)，P = 1 − exp(−2πγ)，2πγ = π^(3/2) J² / (h ν_n √(λkT))   (Landau–Zener，多次穿越)
#   势垒 ΔE‡：二态模型 (E₁ = λx²，E₂ = λ(1−x)² + ΔG，耦合 J) 下绝热面的精确势垒。ΔG = 0 时 ΔE‡ = (λ − 2J)²/4λ；
#     文献式 ΔE‡ = E²/4λ − Δ，Δ = |J| + E/2 − √(E²/4 + J²) (E = λ + ΔG) 假定势垒顶在交叉点：ΔG = 0 时与精确值
#     差 O(J⁴/λ³)，但 2J/λ ≳ 0.6 时偏低 (2J/λ = 0.8 时已把势垒降为 0，精确值仍为 λ/20)；ΔG ≠ 0 时势垒顶离开
#     交叉点，精确的一阶降低为 J√(1 − ΔG²/λ²) 而非 J。
#   J → 0：κ_el → 2·2πγ，k → Marcus；J 大：κ_el → 1，k → ν_n exp(−ΔE‡/kT)，不再随 J² 增长。
#   ν_n 为反应坐标的有效频率 (reorg-decomp 模式的 λ 加权均方根频率，或手动给出)。
#   2J ≥ λ 时势垒消失、电荷离域，跳跃速率不再有定义 (势垒截断为 0，并在结果中标出)。
#   细致平衡：先算下坡速率，上坡速率 = 下坡速率 · exp(−ΔG/kT) (原式的正反势垒差不严格等于 ΔG)。
# ----------------------------------------------------------------------------------------------
C_CM_S = 2.99792458e10          # cm/s
CM_TO_EV = 1.239841984e-4
RATE_MODELS = ("marcus", "marcus-lz")


def omega_eff_from_modes(modes):
    """[(ω / cm⁻¹, S)] → λ 加权的均方根频率 ω_eff = √(Σλ_jω_j² / Σλ_j) / cm⁻¹ (λ_j = S_j ħω_j)。"""
    f = np.array([m[0] for m in modes], float)
    lam = f * CM_TO_EV * np.array([m[1] for m in modes], float)
    if lam.sum() <= 0:
        raise ValueError("模式文件中没有正的重组能贡献")
    return float(np.sqrt(np.sum(lam * f ** 2) / lam.sum()))


def adiabatic_barrier(j_ev, lam_ev, dg_ev=0.0):
    """二态模型下绝热基态面从反应物极小到过渡态的势垒 (eV)；ΔG ≤ 0 (下坡) 方向。无内部极大时为 0。"""
    scalar = np.ndim(j_ev) == 0 and np.ndim(dg_ev) == 0
    j, dg = np.broadcast_arrays(np.atleast_1d(np.abs(np.asarray(j_ev, float))),
                                np.atleast_1d(-np.abs(np.asarray(dg_ev, float))))
    out = np.maximum(lam_ev - 2 * j, 0.0) ** 2 / (4 * lam_ev)          # ΔG = 0：解析解
    x = np.linspace(-0.3, 1.3, 16001)
    for idx in zip(*np.nonzero(dg != 0)):
        e1, e2 = lam_ev * x ** 2, lam_ev * (1 - x) ** 2 + dg[idx]
        lo = (e1 + e2) / 2 - np.sqrt((e2 - e1) ** 2 / 4 + j[idx] ** 2)
        d = np.diff(lo)
        tops = np.nonzero((d[:-1] > 0) & (d[1:] <= 0))[0] + 1
        if len(tops) == 0:
            out[idx] = 0.0
            continue
        t = tops[0]
        out[idx] = max(float(lo[t] - lo[:t].min()), 0.0)
    return float(out[0]) if scalar else out


def lz_details(j_ev, lam_ev, temperature, dg_ev=0.0, omega_cm=None):
    """Landau–Zener 统一速率及其组成：返回 dict(k, kappa, barrier_eV, P_LZ, two_J_over_lambda, barrierless)。"""
    if not omega_cm or omega_cm <= 0:
        raise ValueError("marcus-lz 速率需要反应坐标的有效频率 ω_eff (cm⁻¹)")
    j = np.abs(np.asarray(j_ev, float))
    dg = np.asarray(dg_ev, float)
    kt = KB_EV * temperature
    nu = C_CM_S * omega_cm
    barrier = np.asarray(adiabatic_barrier(j, lam_ev, dg), float)       # 下坡方向
    g2pi = np.pi ** 1.5 * j ** 2 / (2 * np.pi * HBAR_EVS * nu * np.sqrt(lam_ev * kt))
    p = -np.expm1(-g2pi)
    kappa = 2 * p / (1 + p)
    k = kappa * nu * np.exp(-barrier / kt) * np.exp(-np.maximum(dg, 0.0) / kt)
    return {"k": k, "kappa": kappa, "barrier_eV": barrier, "P_LZ": p,
            "two_J_over_lambda": 2 * j / lam_ev, "barrierless": barrier <= 0}


def lz_rate(j_ev, lam_ev, temperature, dg_ev=0.0, omega_cm=None):
    return lz_details(j_ev, lam_ev, temperature, dg_ev, omega_cm)["k"]


def hopping_rate(j_ev, lam_ev, temperature, dg_ev=0.0, rate="marcus", omega_cm=None):
    if rate == "marcus":
        return marcus_rate(j_ev, lam_ev, temperature, dg_ev)
    if rate == "marcus-lz":
        return lz_rate(j_ev, lam_ev, temperature, dg_ev, omega_cm)
    raise ValueError(f"未知的速率模型 {rate} (可选 {', '.join(RATE_MODELS)})")


def pathway_count(value):
    """Validate before conversion, including numeric text from CSV / Tk."""
    try:
        x = float(value)
    except (ValueError, TypeError, OverflowError) as exc:
        raise ValueError("count: positive integer required") from exc
    if isinstance(value, (bool, np.bool_)) or not x.is_integer() or x < 1:
        raise ValueError("count: positive integer required")
    return int(x)


def _pathway_j_ev(p):
    if "J_meV" in p:
        return abs(p["J_meV"]) / 1000
    if "J_eV" in p:
        return abs(p["J_eV"])
    raise ValueError(f"路径 {p.get('name', '?')} 缺少 J_meV 或 J_eV")


def compute_mobility(lam_ev, pathways, temperature=298.15, dimension=3, dg_ev=0.0, point_ops=None, rate="marcus",
                     omega_cm=None):
    """pathways: [{name, J_meV|J_eV, r (Å) 或 vector [x,y,z] (Å), count (等价近邻数, 默认 1)}]
    point_ops: 晶体点群的笛卡尔转动矩阵 (dimers.json 的 point_ops)。给出时张量按晶体对称性平均：
    每个晶胞多于两个分子 (如 Z = 4 的苝、芘) 时，单个参考分子的近邻不满足晶体对称性。
    rate: "marcus" (默认) 或 "marcus-lz" (Landau–Zener 非绝热–绝热统一速率，需要 omega_cm)。"""
    if rate == "marcus-lz" and omega_cm is not None and (not np.isfinite(omega_cm) or omega_cm <= 0):
        raise ValueError("omega_eff_cm > 0")
    if not np.all(np.isfinite([temperature, lam_ev, dg_ev])) or temperature <= 0 or lam_ev <= 0:
        raise ValueError("T > 0, lambda > 0, finite deltaG")
    if dimension not in (1, 2, 3):
        raise ValueError("dimension: 1, 2, 3")
    kt = KB_EV * temperature
    rows, k_list, r_list, m_list, vecs = [], [], [], [], []
    for p in pathways:
        j = _pathway_j_ev(p)
        vec = np.array(p["vector"], float) if "vector" in p else None
        r = float(np.linalg.norm(vec)) if vec is not None else float(p["r"])
        if (vec is not None and vec.shape != (3,)) or not np.isfinite(r) or not np.isfinite(j) or r <= 0:
            raise ValueError("path: finite J, positive r, 3D vector")
        m = pathway_count(p.get("count", 1))
        k = float(hopping_rate(j, lam_ev, temperature, dg_ev, rate, omega_cm))
        row = {"name": p.get("name", f"P{len(rows) + 1}"), "r_A": r, "J_meV": j * 1000, "count": m, "k_s-1": k,
               "two_J_over_lambda": 2 * j / lam_ev}
        if rate == "marcus-lz":
            d = lz_details(j, lam_ev, temperature, dg_ev, omega_cm)
            km = float(marcus_rate(j, lam_ev, temperature, dg_ev))
            row.update({"kappa_el": float(d["kappa"]), "barrier_meV": 1000 * float(d["barrier_eV"]),
                        "k_Marcus_s-1": km, "k_over_Marcus": k / km if km > 0 else float("inf"),
                        "barrierless": bool(d["barrierless"])})
        rows.append(row)
        k_list.append(k), r_list.append(r * ANG2CM), m_list.append(m), vecs.append(vec)

    k, r, m = map(np.array, (k_list, r_list, m_list))
    if not rows or not np.isfinite(k).all():
        raise ValueError("pathways: missing or nonfinite")
    total = np.sum(m * k)
    p_single = k / total if total > 0 else np.zeros_like(k)           # 每个近邻的跳跃概率
    for row, pi in zip(rows, p_single):
        row["P"] = float(pi)
    # 标量扩散系数 (无规行走)：D = (1/2n) Σ_i m_i k_i r_i²，即停留时间 τ = 1/Σk 内的均方位移 Σ P_i r_i² 除以 τ；
    # n = 3 时等于迁移率张量的迹 / 3。
    # Deng–Goddard 式 D = (1/2n) Σ_i m_i r_i² k_i P_i (J. Phys. Chem. B 2004, 108, 8614) 多乘了跳跃概率 P_i、
    # 没有除以停留时间，系统偏小约有效近邻数倍 (v1.23.1 起只作为对比输出)。
    d_scalar = float(np.sum(m * r ** 2 * k) / (2 * dimension))
    d_dg = float(np.sum(m * r ** 2 * k * p_single) / (2 * dimension))
    out = {
        "temperature_K": temperature, "lambda_eV": lam_ev, "dimension": dimension,
        "pathways": rows,
        "D_cm2_s": d_scalar, "mobility_cm2_Vs": d_scalar / kt,
        "D_DG_cm2_s": d_dg, "mobility_DG_cm2_Vs": d_dg / kt,
        "scalar_formula": "D = (1/2n) Σ m k r² (random walk); DG = Deng–Goddard (1/2n) Σ m k r² P, comparison only",
    }
    out["rate"] = rate
    if rate == "marcus-lz":
        out["omega_eff_cm-1"] = float(omega_cm)
        out["barrierless_paths"] = [rw["name"] for rw in rows if rw["barrierless"]]
        km = np.array([rw["k_Marcus_s-1"] for rw in rows])
        out["mobility_Marcus_cm2_Vs"] = float(np.sum(m * r ** 2 * km) / (2 * dimension)) / kt

    if all(v is not None for v in vecs):
        tensor = np.zeros((3, 3))
        for ki, mi, v in zip(k, m, vecs):
            vc = v * ANG2CM
            tensor += 0.5 * mi * ki * np.outer(vc, vc)
        mu_t = tensor / kt
        if point_ops:
            from .crystal import symmetrize_tensor
            asym = float(np.abs(mu_t - symmetrize_tensor(mu_t, point_ops)).max())
            mu_t = symmetrize_tensor(mu_t, point_ops)
            out["symmetrized"] = {"n_ops": len(point_ops), "max_change_cm2_Vs": asym}
        w, u = np.linalg.eigh(mu_t)
        out["mobility_tensor_cm2_Vs"] = mu_t.tolist()
        out["mobility_principal_cm2_Vs"] = w[::-1].tolist()
        out["principal_axes"] = u[:, ::-1].T.tolist()
        out["mobility_tensor_average_cm2_Vs"] = float(np.trace(mu_t) / 3)
    return out


def mobility_from_config(path, *, temperature=None, lam=None, dimension=None, rate=None, omega_cm=None):
    """Explicit CLI values override file values. A single temperature replaces a scan."""
    cfg = dict(path) if isinstance(path, dict) else json.loads(Path(path).read_text(encoding="utf-8-sig"))
    if temperature is not None:
        cfg["temperatures"] = [temperature]
    for key, value in (("lambda_eV", lam), ("dimension", dimension), ("rate", rate), ("omega_eff_cm", omega_cm)):
        if value is not None:
            cfg[key] = value
    temps = cfg.get("temperatures") or [cfg.get("temperature", 298.15)]
    return [compute_mobility(cfg["lambda_eV"], cfg["pathways"], t, cfg.get("dimension", 3),
                             cfg.get("deltaG_eV", 0.0), rate=cfg.get("rate", "marcus"),
                             omega_cm=cfg.get("omega_eff_cm")) for t in temps]


def angular_mobility(tensor, plane="xy", n=361):
    """迁移率张量在给定平面内的角分布 μ(θ) = d̂ᵀ μ d̂。plane 取 'xy' / 'xz' / 'yz' 或两个三维向量。"""
    t = np.asarray(tensor, float)
    if isinstance(plane, str):
        axes = {"x": [1, 0, 0], "y": [0, 1, 0], "z": [0, 0, 1]}
        u, v = (np.array(axes[c], float) for c in plane)
    else:
        u = np.array(plane[0], float)          # 复制：传入的可能是晶格矢量，不能原地归一化
        u = u / np.linalg.norm(u)
        v = np.array(plane[1], float)
        v = v - (v @ u) * u
        v = v / np.linalg.norm(v)
    theta = np.linspace(0, 2 * np.pi, n)
    d = np.outer(np.cos(theta), u) + np.outer(np.sin(theta), v)
    return theta, np.einsum("ij,jk,ik->i", d, t, d)


# ----------------------------------------------------------------------------------------------
# 二维角分辨迁移率
#   修正式 (默认，model="tensor")：μ_φ = e/(2 k_B T) Σ_i W_i r_i² cos²γ_i cos²(θ_i − φ)
#     = 无规行走迁移率张量在 φ 方向的投影 n̂ᵀ μ n̂。由 D = ⟨r²⟩/(2nτ)，⟨r²⟩ = Σ P_i r_i²，1/τ = Σ_j W_j 得到：
#     P_i 与 1/τ 成对出现，相乘后正好是 W_i。
#   Wen 原式 (model="wen"; Wen, Deng, Han, PCCP 2010, 12, 9267)：μ_φ = e/(2 k_B T) Σ_i r_i² W_i P_i cos²γ_i cos²(θ_i − φ)
#     保留了 P_i 而没有 1/τ：整体偏低 (约为有效近邻数分之一)，且按 W_i² 加权，压低弱路径、放大强弱路径之差。
#     保留它是为了与文献对比。
#   θ_i: 跳跃路径在传输平面内的投影与参考轴的夹角；γ_i: 路径与传输平面的夹角
#   多分子晶胞中跳跃不成 ±v 对 (Z > 2 或 P2₁ 等) 时，单参考分子的修正式也只是近似，精确值用 KMC /
#   kmc.analytic_equivalent_sites (全晶体图的均匀化解)。
# ----------------------------------------------------------------------------------------------
def plane_angles(vector, plane="xy"):
    """由三维跳跃矢量求 (r, θ, γ)，θ/γ 以度为单位。plane 为 'xy'/'xz'/'yz' 或 (u, v) 两个向量。"""
    vec = np.asarray(vector, float)
    if isinstance(plane, str):
        axes = {"x": [1, 0, 0], "y": [0, 1, 0], "z": [0, 0, 1]}
        u, v = (np.array(axes[c], float) for c in plane)
    else:
        u = np.array(plane[0], float)          # 复制：传入的可能是晶格矢量，不能原地归一化
        u = u / np.linalg.norm(u)
        v = np.array(plane[1], float)
        v = v - (v @ u) * u
        v = v / np.linalg.norm(v)
    r = float(np.linalg.norm(vec))
    pu, pv = vec @ u, vec @ v
    inplane = np.hypot(pu, pv)
    theta = float(np.degrees(np.arctan2(pv, pu)))
    gamma = float(np.degrees(np.arctan2(abs(vec @ np.cross(u, v)), inplane)))
    return r, theta, gamma


def angular_mobility_2d(lam_ev, pathways, temperature=298.15, coupling_key="V_eV", n=361, dg_ev=0.0, model="tensor",
                        rate="marcus", omega_cm=None):
    """pathways: [{name, r (Å), theta (°), gamma (°, 默认 0), <coupling_key>: eV, count}]。
    返回 φ 网格、μ(φ)、各路径速率与概率、最大/最小迁移率等。"""
    kt = KB_EV * temperature
    names, r, th, ga, w, m = [], [], [], [], [], []
    for i, p in enumerate(pathways):
        v = p.get(coupling_key)
        if v is None or v == "":
            continue
        names.append(p.get("name", f"P{i + 1}"))
        r.append(float(p["r"]) * ANG2CM)
        th.append(np.radians(float(p.get("theta", 0.0))))
        ga.append(np.radians(float(p.get("gamma", 0.0))))
        w.append(float(hopping_rate(abs(float(v)), lam_ev, temperature, dg_ev, rate, omega_cm)))
        m.append(pathway_count(p.get("count", 1)))
    if not w:
        raise ValueError(f"没有可用的转移积分 ({coupling_key})")
    r, th, ga, w, m = map(np.array, (r, th, ga, w, m))
    prob = w / np.sum(m * w)
    phi = np.linspace(0, 2 * np.pi, n)
    if model not in ("tensor", "wen"):
        raise ValueError("model 应为 tensor (修正式) 或 wen (Wen 原式)")
    weight = w * prob if model == "wen" else w
    terms = (m * r ** 2 * weight * np.cos(ga) ** 2)[None, :] * np.cos(th[None, :] - phi[:, None]) ** 2
    mu = terms.sum(1) / (2 * kt)
    k = int(np.argmax(mu))
    return {
        "phi": phi, "mu": mu, "mu_max": float(mu[k]), "phi_max_deg": float(np.degrees(phi[k]) % 360),
        "mu_min": float(mu.min()), "mu_avg": float(mu.mean()),
        "anisotropy": float(mu.max() / mu.min()) if mu.min() > 0 else float("inf"),
        "pathways": [{"name": nm, "r_A": float(ri / ANG2CM), "theta_deg": float(np.degrees(t)),
                      "gamma_deg": float(np.degrees(g)), "W_s-1": float(wi), "P": float(pi), "count": int(mi)}
                     for nm, ri, t, g, wi, pi, mi in zip(names, r, th, ga, w, prob, m)],
        "lambda_eV": lam_ev, "temperature_K": temperature, "model": model,
    }


# ----------------------------------------------------------------------------------------------
# 三维各向异性迁移率
#   Wen 公式的三维推广：μ(n̂) = e/(2k_BT) Σ_i m_i r_i² W_i P_i (r̂_i·n̂)² = n̂ᵀ M n̂，
#     M = e/(2k_BT) Σ_i m_i W_i P_i r_i r_iᵀ；n̂ 取在传输平面内时即二维角分辨迁移率 μ_φ。
#   无规行走迁移率张量：μ = e/(k_BT) · ½ Σ_i m_i W_i r_i r_iᵀ (与 KMC 的扩散张量对应)。
# ----------------------------------------------------------------------------------------------
def mobility_3d(lam_ev, pathways, temperature=298.15, coupling_key="V_eV", model="tensor", dg_ev=0.0, rate="marcus",
                omega_cm=None):
    """pathways: [{name, vector [x,y,z] (Å), <coupling_key>: eV, count}]。model: "tensor" (修正式 / 无规行走，默认)
    或 "wen" (Wen 原式的三维推广，仅供与文献对比)。
    返回二阶张量 M (cm² V⁻¹ s⁻¹) 及其主值、主轴、最大 / 最小方向。"""
    kt = KB_EV * temperature
    vecs, w, m, names = [], [], [], []
    for i, p in enumerate(pathways):
        v = p.get(coupling_key)
        if v is None or v == "":
            continue
        if p.get("vector") is None:
            raise ValueError(f"路径 {p.get('name', i + 1)} 没有三维跳跃矢量 (x, y, z)")
        vecs.append(np.asarray(p["vector"], float) * ANG2CM)
        w.append(float(hopping_rate(abs(float(v)), lam_ev, temperature, dg_ev, rate, omega_cm)))
        m.append(pathway_count(p.get("count", 1)))
        names.append(p.get("name", f"P{i + 1}"))
    if not w:
        raise ValueError(f"没有可用的转移积分 ({coupling_key})")
    vecs, w, m = np.array(vecs), np.array(w), np.array(m)
    if model == "wen":
        prob = w / np.sum(m * w)
        M = np.einsum("i,ia,ib->ab", m * w * prob, vecs, vecs) / (2 * kt)
    elif model == "tensor":
        M = np.einsum("i,ia,ib->ab", 0.5 * m * w, vecs, vecs) / kt
    else:
        raise ValueError("model 应为 wen 或 tensor")
    ev, U = np.linalg.eigh(M)
    order = np.argsort(ev)[::-1]
    ev, U = ev[order], U[:, order]
    return {"M": M, "principal": ev, "axes": U.T, "mu_max": float(ev[0]), "dir_max": U[:, 0],
            "mu_min": float(ev[-1]), "dir_min": U[:, -1], "mu_avg": float(np.trace(M) / 3),
            "anisotropy": float(ev[0] / ev[-1]) if ev[-1] > 1e-12 * ev[0] else float("inf"),
            "model": model, "lambda_eV": lam_ev, "temperature_K": temperature, "names": names}


def mobility_on_sphere(M, n_theta=61, n_phi=121):
    """单位球面网格上的 μ(n̂) = n̂ᵀ M n̂。返回 (n̂ (nθ, nφ, 3), μ (nθ, nφ))。"""
    th = np.linspace(0, np.pi, n_theta)
    ph = np.linspace(0, 2 * np.pi, n_phi)
    T, P = np.meshgrid(th, ph, indexing="ij")
    n = np.stack([np.sin(T) * np.cos(P), np.sin(T) * np.sin(P), np.cos(T)], -1)
    return n, np.einsum("...a,ab,...b->...", n, np.asarray(M, float), n)


def crystal_direction(vec, lattice):
    """笛卡尔方向 → 晶体学方向 [u v w] (分数坐标，最大分量归一为 1) 与它和 a、b、c 的夹角 (°)。"""
    lat = np.asarray(lattice, float)
    f = np.asarray(vec, float) @ np.linalg.inv(lat)
    f = f / np.abs(f).max()
    if f[np.argmax(np.abs(f))] < 0:
        f = -f
    v = np.asarray(vec, float) / np.linalg.norm(vec)
    ang = [float(np.degrees(np.arccos(min(1.0, abs(v @ (a / np.linalg.norm(a))))))) for a in lat]
    return f, ang
