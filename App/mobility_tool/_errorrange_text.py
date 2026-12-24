# -*- coding: utf-8 -*-
"""Messages of the mobility error range in both languages: key → (Chinese, English)."""

TEXT = {
    "head": ("  数值误差范围 (95%)：μ = {mu:.2e}，{low:.2e} – {high:.2e} cm²/Vs (÷{fl:.1f} / ×{fh:.1f})",
             "  Numerical error range (95%): μ = {mu:.2e}, {low:.2e} – {high:.2e} cm²/Vs (÷{fl:.1f} / ×{fh:.1f})"),
    "p_sigma": ("    位点能 σ 只由 {n} 个分子统计：{who} → μ ÷{fl:.1f} / ×{fh:.1f}",
                "    σ of the site energies comes from {n} molecules only: {who} → μ ÷{fl:.1f} / ×{fh:.1f}"),
    "p_sigma_one": ("{res} σ = {s:.0f} ({lo:.0f}–{hi:.0f}) meV", "{res} σ = {s:.0f} ({lo:.0f}–{hi:.0f}) meV"),
    "p_sigma_none": ("    位点能 σ 的统计误差无法估计 (分子太少)，范围偏窄", "    the statistical error of σ cannot be estimated (too few molecules); the range is too narrow"),
    "p_gdm": ("    (旧结果没有直接求解的数据，σ 的影响按高斯无序公式估计，通常偏大)",
              "    (older result without the direct solution: effect of σ from the Gaussian-disorder formula, usually too large)"),
    "p_net": ("    随机网络 {n} 个 → ÷/× {f:.1f}", "    {n} random networks → ÷/× {f:.1f}"),
    "p_net_none": ("    只有 1 个随机网络，网络之间的差别无法估计，范围偏窄 (--seeds 至少 3)",
                   "    one random network only: the scatter between networks is unknown and the range is too narrow (--seeds 3 or more)"),
    "p_shuffle": ("    薄膜只有 {n} 个位点，深位点的排布靠运气 → ÷/× {f:.1f}",
                  "    the film has {n} sites only and depends on where the deep ones are → ÷/× {f:.1f}"),
    "p_size": ("    盒子尺寸未收敛，{side}侧已计入与大体系外推值 {mu:.2e} cm²/Vs 的差距",
               "    box size not converged: the {side} side includes the distance to the large-system value {mu:.2e} cm²/Vs"),
    "side_low": ("低", "low"),
    "side_high": ("高", "high"),
    "scope": ("    以上只是计算本身的统计误差，不是与实验的误差；也不含不同薄膜形貌之间的差别 (用 film-ensemble 比较独立形貌)",
              "    This is the statistical error of the calculation, not the error against experiment. Differences between "
              "independent films are not included (compare them with film-ensemble)"),
    "scope_ens": ("    以上只是独立形貌之间的统计误差，不是与实验的误差",
                  "    This is the statistical error between independent films, not the error against experiment"),
    "field": ("    场强下的迁移率可套用同样的倍数 (零场倍数，高场时略偏大)",
              "    The same factors can be used for the mobility at a field (zero-field factors, slightly too wide at high field)"),
    "order": ("  [警告] 只能看数量级：{why}。不要用这个数值做定量比较或给相近的材料排序",
              "  [warning] Order of magnitude only: {why}. Do not use this value for quantitative comparison or to rank similar materials"),
    "unfinished": ("  [警告] 还没有算够：{why}。补算之前只作数量级参考",
                   "  [warning] Calculation not complete: {why}. Until then the value is an order of magnitude"),
    "why_disorder": ("能量无序太大 (σ/kT = {x:.1f} ≥ 5)，少数深位点决定迁移率",
                     "energetic disorder too large (σ/kT = {x:.1f} ≥ 5), a few deep sites decide the mobility"),
    "why_size": ("盒子尺寸未收敛 (加大 --sizes 或增加 --seeds)", "box size not converged (larger --sizes or more --seeds)"),
    "why_film": ("薄膜太小，只有约 {x:.0f} 个位点被有效占据 (改用 film-network)",
                 "film too small, only about {x:.0f} sites effectively occupied (use film-network)"),
    "why_networks": ("随机网络少于 2 个", "fewer than 2 random networks"),
    "why_wide": ("数值误差范围跨度达 {x:.0f} 倍", "the numerical range spans a factor of {x:.0f}"),
    "why_morph": ("其中至少一个形貌只能看数量级", "at least one of the films gives an order of magnitude only"),
    "why_ens_wide": ("形貌之间的误差范围跨度达 {x:.0f} 倍", "the range between the films spans a factor of {x:.0f}"),
    "exp_hole": ("  与实验的偏差 (另算，不在上面的范围内)：空穴只检验过 4 个分子，计算/实验为 {list}。这些分子在开发中反复用来检验方法，"
                 "不能当作对新分子的准确度",
                 "  Deviation from experiment (separate, not part of the range above): checked for holes of 4 molecules only, "
                 "calculated/measured {list}. The method was tested on these molecules throughout its development, so this is not "
                 "the accuracy for a new molecule"),
    # calculated / measured hole mobility with Marcus rates, multipole site energies and DFT-calibrated couplings
    "checked": ("TAPC 1.0–1.6、CBP 1.0–2.3、NPB 2.7–3.6、mCP 0.76–0.84 (4 个独立形貌的平均；95% 范围 0.2–3，单个形貌 0.12–2.5)",
                "TAPC 1.0–1.6, CBP 1.0–2.3, NPB 2.7–3.6, mCP 0.76–0.84 (mean of 4 independent morphologies, 95% range "
                "0.2–3; single morphologies 0.12–2.5)"),
    "exp_electron": ("  与实验的偏差 (另算，不在上面的范围内)：电子迁移率还没有系统检验过",
                     "  Deviation from experiment (separate, not part of the range above): not checked systematically for electrons"),
    "exp_like": ("  σ/kT 与本例相近的 mCP，4 个独立形貌之间相差 5–7 倍，平均值接近实验 (95% 范围 0.2–3 倍)；请用多个独立形貌 (film-ensemble)",
                 "  For mCP, with a similar σ/kT, 4 independent morphologies differ by 5–7 times and their mean is close to "
                 "experiment (95% range 0.2–3 times); use several independent morphologies (film-ensemble)"),
    "ens_head": ("  {n} 个独立形貌：μ = {mu:.2e} cm²/Vs", "  {n} independent films: μ = {mu:.2e} cm²/Vs"),
    "ens_range": ("  几何均值的数值误差范围 (95%)：{low:.2e} – {high:.2e} cm²/Vs (÷{fl:.1f} / ×{fh:.1f})",
                  "  Numerical error range of the geometric mean (95%): {low:.2e} – {high:.2e} cm²/Vs (÷{fl:.1f} / ×{fh:.1f})"),
    "ens_one": ("  只有 1 个形貌，形貌之间的误差无法估计", "  one film only: the error between films cannot be estimated"),
    "frames": ("  逐帧计算时不给误差范围：各帧来自同一薄膜，不是独立样本 (用默认的 --frame-mode average)",
               "  No error range for single frames: they come from the same film and are not independent (use the default --frame-mode average)"),
    # interface
    "g_col": ("数值误差范围 (95%)", "numerical range (95%)"),
    "g_banner": ("{car}：μ = {mu:.2e}，数值误差范围 (95%) {low:.2e} – {high:.2e} cm²/Vs；不是与实验的误差",
                 "{car}: μ = {mu:.2e}, numerical range (95%) {low:.2e} – {high:.2e} cm²/Vs; not the error against experiment"),
    "g_order": ("{car}：只能看数量级。{why}", "{car}: order of magnitude only: {why}"),
    "g_unfinished": ("{car}：还没有算够，补算之前只作数量级参考。{why}",
                     "{car}: calculation not complete, order of magnitude until then: {why}"),
    "hole": ("空穴", "holes"),
    "electron": ("电子", "electrons"),
    "sep": ("；", "; "),
    # material database (both languages in one line, as the other notes there)
    "v_order": ("σ/kT = {x:.1f} ≥ 5，迁移率只能看数量级 / Order of magnitude only", ""),
    "v_sigma": ("σ 的统计误差约 ±{x:.0f} meV ({n} 个分子)，不是与实验的误差 / Statistical error of σ, not the error against experiment", ""),
}


def msg(key, **kw):
    from . import i18n
    return TEXT[key][0 if i18n.CLI_LANG == "zh" else 1].format(**kw)


def gui_msg(key, **kw):
    from . import i18n
    return TEXT[key][0 if i18n.LANG == "zh" else 1].format(**kw)
