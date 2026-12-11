# -*- coding: utf-8 -*-
"""Translations of the v2.0 additions: site-conf --conf-source, the mobility range of film-kmc and
film-network --lambda-json / --temperatures (EN_ZH_V2: English source → Chinese; ZH_EN_V2: Chinese source → English)."""

EN_ZH_V2 = {
    "    compare a measured σ from μ(T) with the fitted σ, and a σ from TSL with the DOS width":
        "    实验 μ(T) 得到的 σ 与拟合的 σ 比较，热释光 (TSL) 得到的 σ 与态密度宽度比较",
    "    fitted like experimental data: GDM σ = ": "    按实验的做法拟合：GDM σ = ",
    " meV; width of the network DOS ": " meV；网络态密度宽度 ",
    ") cm²/Vs; effectively occupied sites ": ") cm²/Vs；有效占据位点数 ",
    "× networks (frozen; geometric mean over the realizations):": "× 网络的 μ(T) (冻结；各随机网络的几何平均)：",
    "  μ(T) of the ": "  ",
    "JSON of film-lambda: λ, λ_out and gas-phase levels per carrier (as film-kmc); --lam and --lam-out override it":
        "film-lambda 的 JSON：每种载流子的 λ、λ_out 与气相能级 (同 film-kmc)；--lam、--lam-out 优先",
    "conformational term from gas-phase single points (gas) or from the embedded single points minus the "
    "site-disorder shift of the same molecule (env: the term as it acts inside the film; needs --embed jobs and "
    "--sites)": "构象项来源：气相单点 (gas)，或嵌入单点减去同一分子的 site-disorder 位移 (env：薄膜中实际起作用的构象项；"
                "需要 --embed 作业与 --sites)",
    "do not run the non-dispersive extrapolation automatically when fewer than 20 sites are effectively occupied "
    "(by default the result is then reported as a range, direct – extrapolated)":
        "有效占据位点数 < 20 时不自动做非色散区外推 (默认会自动外推，并把结果报告为区间：直接解 – 外推值)",
    "outer-sphere (classical) reorganization energy / eV; MLJ needs a finite value (default: from --lambda-json, "
    "else 0.1)": "外重组能 (经典) / eV；MLJ 需要有限值 (默认取 --lambda-json，否则 0.1)",
    "μ(T) of the largest networks at these temperatures / K, fitted like experimental data (GDM σ, Arrhenius E_a) "
    "without the finite-size error of the film, e.g. 200 225 250 275 300 325 350":
        "在这些温度 / K 下计算最大网络的 μ(T)，按实验的做法拟合 (GDM σ、Arrhenius E_a)，不含薄膜有限尺寸的误差，"
        "例如 200 225 250 275 300 325 350",
    "give --lam (internal reorganization energy) or --lambda-json (result of film-lambda)":
        "给出 --lam (内重组能) 或 --lambda-json (film-lambda 的结果)",
    "[note] λ_out = 0.1 eV (default): film-lambda usually gives 0.02–0.09 eV; give --lambda-json or --lam-out, "
    "otherwise the rates and the temperature dependence are too slow":
        "[注意] λ_out = 0.1 eV (默认值)：film-lambda 通常给出 0.02–0.09 eV；请给出 --lambda-json 或 --lam-out，"
        "否则速率偏慢、温度依赖偏强",
    "; effectively occupied sites ": "；有效占据位点数 ",
}

ZH_EN_V2 = {
    "  (有效占据位点数 < 20，已自动做非色散区外推；--no-auto-range 可关闭)":
        "  (fewer than 20 effectively occupied sites: the non-dispersive extrapolation was run automatically; "
        "--no-auto-range turns it off)",
    "  结论：μ = ": "  Conclusion: μ = ",
    "  结论：μ 在 ": "  Conclusion: μ between ",
    " cm²/Vs 之间 (直接解 – 非色散外推)": " cm²/Vs (direct solution – non-dispersive extrapolation)",
    " cm²/Vs，但有效占据位点数只有 ": " cm²/Vs, but only ",
    ")，非色散外推也不可用：结果偏低的可能很大，用 film-network 估计大体系极限":
        ") sites are effectively occupied and the non-dispersive extrapolation is not possible either: the value is "
        "probably too low; estimate the large-system limit with film-network",
    "：薄膜太小，单个数值不收敛，与实验比较时用这个区间":
        ": the film is too small, a single value is not converged; compare this range with experiment",
    "；尺寸已足够)": "; the film is large enough)",
    "；有效占据位点数 ": "; effectively occupied sites ",
    " meV (比值 ": " meV (ratio ",
    " meV → 环境中 ": " meV → in the film ",
    "：静态构象 σ 气相 ": ": static conformational σ gas phase ",
    ")；动态 ": "); dynamic ",
    "--conf-source env 需要 --sites (site-disorder 的位点 CSV，与单点同一薄膜、同样的帧)":
        "--conf-source env needs --sites (sites CSV of site-disorder, same film and frames as the single points)",
    "--conf-source env：没有可用的嵌入单点 (导出时加 --embed 15 并算完 *_emb 作业)，或位点 CSV 中没有这些分子"
    " (--sites 要与导出时同样的 --gro、--frames、--species)":
        "--conf-source env: no usable embedded single points (export with --embed 15 and finish the *_emb jobs), or "
        "the molecules are not in the sites CSV (--sites with the same --gro, --frames and --species as the export)",
    "--lambda-json 中没有 {car} 的重组能 (需要 film-lambda 写出的 JSON，含 kmc 一节)；或用 --lam 直接给出":
        "--lambda-json has no reorganization energy for {car} (needs the JSON written by film-lambda, with a kmc "
        "section); or give --lam",
    "构象项取自环境中的单点：嵌入 DFT 减去 site-disorder 的静电与诱导位移 (同一帧、同一分子)，"
    "剩下的是薄膜中 (邻居屏蔽后) 的构象变化，不重复计算静电部分":
        "Conformational term from the single points in the environment: embedded DFT minus the electrostatic and "
        "induction shift of site-disorder (same frame and molecule); what remains is the conformational variation "
        "in the film (screened by the neighbours), without counting the electrostatics twice",
}

# interface (gui_domains, gui_extras)
ZH_EN_V2.update({
    "env：用嵌入单点 (导出时 --embed 15) 减去 site-disorder 位移，需同时填 --sites":
        "env: embedded single points (export with --embed 15) minus the site-disorder shift; also fill in --sites",
    "film-lambda 的 JSON：自动取 λ 与 λ_out (推荐)": "JSON of film-lambda: λ and λ_out taken from it (recommended)",
    "与 --export 已有文件夹一起用：每个分子再加几帧": "with --export of an existing folder: more frames per molecule",
    "大网络 μ(T) 按实验做法拟合：": "μ(T) of the large networks fitted like experimental data: ",
    "报告区间 / cm²V⁻¹s⁻¹": "Range to report / cm²V⁻¹s⁻¹",
    "最大网络的 μ(T)，拟合 GDM σ 与 E_a，例如 250 275 300 325 350":
        "μ(T) of the largest networks, fitted GDM σ and E_a, e.g. 250 275 300 325 350",
    "有效占据位点数足够，直接解可以直接与实验比较":
        "enough effectively occupied sites: the direct solution can be compared with experiment as it is",
    "有效占据位点": "Occupied sites",
    "构象单点加帧 (--extend-frames)：已有作业不变，每个分子再加几帧":
        "More frames for the conformer single points (--extend-frames): finished jobs are kept, each molecule gets "
        "more frames",
    "环境中的构象项 (--conf-source env)：嵌入单点减去静电位移，得到薄膜中被邻居屏蔽后的构象无序":
        "Conformational term in the environment (--conf-source env): embedded single points minus the electrostatic "
        "shift give the conformational disorder screened by the neighbours in the film",
    "环境中的构象项 (静态 σ，气相 → 薄膜中)：": "Conformational term in the environment (static σ, gas phase → film): ",
    "由 fchk 直接计算分布多极，写成 punch 文件，供位点能 --multipoles 使用":
        "Distributed multipoles directly from an fchk, written as a punch file for --multipoles of the site energies",
    "直接解": "Direct",
    "读入 film-lambda 的 λ 与 λ_out (--lambda-json)；大网络的 μ(T) 与 GDM σ、E_a (--temperatures)":
        "λ and λ_out from film-lambda (--lambda-json); μ(T) of the large networks with GDM σ and E_a (--temperatures)",
    "迁移率结论": "Mobility to report",
    "迁移率结论：薄膜太小 (有效占据位点 < 20) 时自动做非色散外推，并给出区间 (直接解 – 外推值)":
        "Mobility to report: for a film that is too small (fewer than 20 occupied sites) the non-dispersive "
        "extrapolation runs automatically and a range is given (direct – extrapolated)",
    "非色散区外推 (--nondispersive)：高温下求解冻结薄膜，外推到室温的大体系极限":
        "Non-dispersive extrapolation (--nondispersive): the frozen film solved at high temperatures and extrapolated "
        "to the large-system limit at room temperature",
    "非色散外推": "Extrapolated",
    "高温求解后外推到目标温度 (大体系极限)": "solve at high temperatures, extrapolate to the target (large-system limit)",
    "默认：有效占据位点 < 20 时自动外推并报告区间":
        "default: extrapolate automatically and report a range when fewer than 20 sites are occupied",
    "：薄膜太小，单个数值不收敛；与实验比较时用区间 (或用“迁移率随盒子尺寸外推”)":
        ": the film is too small, a single value is not converged; compare the range with experiment (or use "
        "“Mobility extrapolated over box size”)",
})
