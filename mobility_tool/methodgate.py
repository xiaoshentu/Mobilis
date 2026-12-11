"""Which mobility methods suit the crystal: the result of `diagnose` turned into a status for every transport command
and page of the interface (v1.69).

Every method belongs to a family that is justified in some transport regimes only:
    hopping   Marcus / MLJ / FGR rates (mobility, mobility2d, mobility3d, kmc, tunneling, hopping): 2|J|/λ < 1
    tlt       transient localization (tlt): 2|J|/λ ≳ 1 with dynamic disorder
    band      deformation potential / band transport (dp, dp-gen, strain-scan): delocalized, σ_J/|J| < 0.1
    any       diagnosis, self-checks and dynamic-disorder tools (diagnose, kmc-validate, ceds): always offered

Status of a method for one carrier:
    with the probabilities of diagnose --uq: P(valid regime) ≥ 0.9 → "ok", ≥ 0.1 → "caution", else "unsuitable";
    without them: the thresholds of diagnose (2|J|/λ < 0.6 hopping, 0.6–1.5 undecided, ≥ 1.5 TLT / band by σ_J/|J|).
The warnings of diagnose lower "ok" to "caution" (J_max > 2k_BT in the hopping range, weak interlayer coupling for
the 3D tensor, σ_J/|J| > 1 for rates from a single J). A command is unsuitable for the study when it is unsuitable for
every carrier considered; the interface greys it out and gives the reason, and the user can still override.
The thresholds mark where a model stops being justified, not sharp physical transitions.
"""

from . import diagnose as D

OK, CAUTION, UNSUITABLE = "ok", "caution", "unsuitable"
RANK = {OK: 0, CAUTION: 1, UNSUITABLE: 2}
MARK = {OK: "✓", CAUTION: "⚠", UNSUITABLE: "✗"}
CARRIER_ZH = {"hole": "空穴", "electron": "电子"}

FAMILY = {
    "mobility": "hopping", "mobility2d": "hopping", "mobility3d": "hopping", "kmc": "hopping", "tunneling": "hopping",
    "hopping": "hopping",
    "tlt": "tlt",
    "dp": "band", "dp-gen": "band", "strain-scan": "band",
    "diagnose": "any", "kmc-validate": "any", "ceds": "any",
}
# interactive pages of the interface and the family of their main method
PAGE_FAMILY = {"迁移率": "hopping"}
VALID = {"hopping": ("hopping",), "tlt": ("transient localization", "band-like"), "band": ("band-like",)}
FAMILY_ZH = {"hopping": "跳跃 (Marcus / KMC)", "tlt": "瞬态局域化 (TLT)", "band": "能带 / 形变势", "any": "通用"}
REGIME_ZH = {"hopping": "跳跃", "intermediate": "中间区 (未定)", "transient localization": "瞬态局域化",
             "band-like": "类能带"}


def regime_key(regime):
    """The regime text of diagnose → hopping / intermediate / transient localization / band-like."""
    r = str(regime)
    for k in ("hopping", "intermediate", "transient localization", "band-like"):
        if r.startswith(k.split()[0]):
            return k
    return r


def _status_from_p(p):
    return OK if p >= D.P_DECIDED else (CAUTION if p >= 1.0 - D.P_DECIDED else UNSUITABLE)


def carrier_status(c, family, T=300.0):
    """Status and reason of one method family for one carrier (c: diagnose()["carriers"][carrier])."""
    if family == "any":
        return OK, "诊断与自检工具，任何区间都可用"
    r = float(c["two_J_over_lambda"])
    s = c.get("sigma_rel")
    reg = regime_key(c["regime"])
    uq = c.get("uq")
    txt = f"2|J|/λ = {r:.2f}" + (f"，σ_J/|J| = {s:.2f}" if s is not None else "")
    if uq:
        p = sum(uq["probabilities"].get(k, 0.0) for k in VALID[family])
        st = _status_from_p(p)
        txt += f"，P(适用区间) = {p:.2f}"
    else:
        if family == "hopping":
            st = OK if r < D.BAND[0] else (CAUTION if r < D.BAND[1] else UNSUITABLE)
        elif family == "tlt":
            st = OK if r >= D.BAND[1] else (CAUTION if r >= D.BAND[0] else UNSUITABLE)
        else:
            if r < D.BAND[1]:
                st = UNSUITABLE
            elif s is None:
                st = CAUTION
            else:
                st = OK if s < D.SIGMA_LOW else (CAUTION if s < 1.5 * D.SIGMA_LOW else UNSUITABLE)
    if st == UNSUITABLE:
        why = {"hopping": "电荷离域于多个分子，非绝热跳跃的前提 2|J|/λ < 1 不成立；改用 TLT",
               "tlt": "电荷局域在单个分子上，TLT 不适用；改用 Marcus 跳跃 / KMC",
               "band": "热涨落或局域化破坏布洛赫态，能带输运不成立"}[family]
    elif st == CAUTION:
        why = "处在区间边界 (EHT 耦合的不确定度内)，结果只作参考，建议与另一类模型对比或用 DFT 算主要二聚体"
    else:
        why = f"与诊断区间一致 ({REGIME_ZH.get(reg, reg)})"
    return st, f"{txt}：{why}"


def _extra(cmd, family, c, T):
    """Warnings of diagnose that lower "ok" to "caution" for a particular command."""
    out = []
    reg = regime_key(c["regime"])
    s = c.get("sigma_rel")
    kT = 8.617333e-5 * T * 1000.0
    if family == "hopping" and reg == "hopping" and c["J_max_meV"] > 2 * kT:
        out.append(f"J_max = {c['J_max_meV']:.0f} meV > 2k_BT，建议与 TLT 对比")
    inter = c.get("interlayer_ratio")
    if cmd == "mobility3d" and family == "hopping" and inter is not None and inter < D.INTERLAYER_WEAK:
        out.append(f"层间/层内耦合比 {inter:.2f}，垂直于分子层的跳跃迁移率不可靠")
    if family == "hopping" and cmd != "hopping" and s is not None and s > 1.0:
        out.append(f"σ_J/|J| = {s:.2f} > 1，耦合热涨落变号，速率应使用 ⟨J²⟩ (动态无序跳跃 hopping 或 ceds md)")
    return out


def gate(diag, carriers=("hole", "electron")):
    """diag: result of diagnose.diagnose() (or its JSON). Returns
    {"commands": {cmd: {"status", "reason", "per_carrier": {car: (status, reason)}}},
     "pages": {page: {...}}, "carriers": [...], "regimes": {car: regime}, "summary": text}."""
    T = float(diag.get("T", 300.0))
    cars = [c for c in carriers if c in diag.get("carriers", {})]
    if not cars:
        raise ValueError("诊断结果中没有所选载流子")

    def one(cmd, family):
        per = {}
        for car in cars:
            c = diag["carriers"][car]
            st, why = carrier_status(c, family, T)
            ex = _extra(cmd, family, c, T)
            if ex and st == OK:
                st = CAUTION
            if ex:
                why += "；" + "；".join(ex)
            per[car] = (st, why)
        best = min((v[0] for v in per.values()), key=RANK.get)
        reason = "；".join(f"{CARRIER_ZH[c]}：{per[c][1]}" for c in cars)
        return {"status": best, "reason": reason, "family": family, "per_carrier": per}

    cmds = {cmd: one(cmd, fam) for cmd, fam in FAMILY.items()}
    pages = {pg: one(pg, fam) for pg, fam in PAGE_FAMILY.items()}
    regimes = {car: regime_key(diag["carriers"][car]["regime"]) for car in cars}
    summary = "  ·  ".join(f"{CARRIER_ZH[c]} {REGIME_ZH.get(regimes[c], regimes[c])} "
                           f"(2|J|/λ = {diag['carriers'][c]['two_J_over_lambda']:.2f})" for c in cars)
    return {"commands": cmds, "pages": pages, "carriers": cars, "regimes": regimes, "summary": summary}


def status_of(g, name):
    """Status entry of a command or page, None when the gate does not judge it (no diagnosis or other domain)."""
    if not g:
        return None
    return g["commands"].get(name) or g["pages"].get(name)


def is_blocked(g, name, override=False):
    e = status_of(g, name)
    return bool(e) and e["status"] == UNSUITABLE and not override


def table_rows(g, labels=None):
    """[(command, label, family, status, reason)] ordered unsuitable last, for the dialog and the CSV."""
    labels = labels or {}
    rows = [(cmd, labels.get(cmd, cmd), FAMILY_ZH[e["family"]], e["status"], e["reason"])
            for cmd, e in g["commands"].items()]
    return sorted(rows, key=lambda r: (RANK[r[3]], r[2], r[0]))
