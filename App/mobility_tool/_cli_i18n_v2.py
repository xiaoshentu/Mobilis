# -*- coding: utf-8 -*-
"""Translations of the v2.0 additions: site-conf --conf-source, the mobility range of film-kmc and
film-network --lambda-json / --temperatures (EN_ZH_V2: English source → Chinese; ZH_EN_V2: Chinese source → English)."""

EN_ZH_V2 = {
    # v2.26.4: error range
    "do not compute and print the numerical error range of the mobility (it is given by default)":
        "不计算、不显示迁移率的数值误差范围 (默认给出)",
    # v2.21.0: film-network --experiment, site-conf --conf-model combined
    "carrier density ": "载流子浓度 ",
    " cm⁻³ outside the range of the model (0 to half of the ": " cm⁻³ 超出模型范围 (0 到位点数的一半，位点密度 ",
    " sites per cm³)": " /cm³)",
    "occupation not converged at F = ": "占据数未收敛，F = ",
    " V/cm, ": " V/cm，",
    " carriers per site": " 载流子每位点",
    "with --experiment tof: random films of the full thickness for the photocurrent transients (0 = skip; about half a minute per film and field for 1 µm)":
        "与 --experiment tof 一起用：计算光电流瞬态的全厚度随机薄膜数 (0 = 不算；1 µm 膜每个薄膜、每个场强约半分钟)",
    "  (photocurrent transients need a film periodic along z: --z-period in site-disorder and film-couplings)":
        "  (光电流瞬态需要 z 方向周期的薄膜：site-disorder 与 film-couplings 用 --z-period)",
    "  time of flight through ":
        "  飞行时间，膜厚 ",
    " nm: ":
        " nm：",
    " films × ":
        " 个随机薄膜 × ",
    " fields…":
        " 个场强…",
    "    film ":
        "    薄膜 ",
    " V/cm done":
        " V/cm 完成",
    "  μ(TOF, tangents) = ":
        "  μ(TOF，切线交点) = ",
    " cm²/Vs; slopes ":
        " cm²/Vs；两段斜率 ",
    "mobility at the conditions of a measurement: carrier density of a time-of-flight (tof, upper bound from C·V) or space-charge-limited current (sclc) experiment, from --thickness and the fields":
        "按实验条件计算迁移率：由 --thickness 与场强给出飞行时间 (tof，C·V 给出的上限) 或空间电荷限制电流 (sclc) 实验的载流子浓度",
    "film thickness of the measurement / nm, e.g. 1200":
        "实验薄膜厚度 / nm，例如 1200",
    "applied voltages / V (minus the built-in voltage) instead of --fields; field = V / thickness":
        "外加电压 / V (已减去内建电压)，代替 --fields；场强 = 电压 / 厚度",
    "carrier density / cm⁻³, when it is known, instead of the value from --experiment":
        "载流子浓度 / cm⁻³；已知时填写，代替 --experiment 给出的值",
    "relative permittivity of the film for --experiment":
        "--experiment 用的薄膜相对介电常数",
    "--experiment and --voltages need the film thickness in nm: --thickness, e.g. 1200":
        "--experiment 与 --voltages 需要薄膜厚度 (nm)：--thickness，例如 1200",
    "--thickness and --density must be positive, --eps-r at least 1":
        "--thickness 与 --density 必须为正，--eps-r 至少为 1",
    "--voltages must be positive":
        "--voltages 必须为正",
    "give the measured fields (--fields, V/cm) or voltages (--voltages with --thickness)":
        "请给出实验场强 (--fields，V/cm) 或电压 (--voltages 与 --thickness)",
    "  the density is the upper bound of a time-of-flight measurement (charge below C·V); the measured value lies between both columns":
        "  浓度取飞行时间实验的上限 (电荷小于 C·V)；实验对应的值在两列之间",
    "  mean density of the space-charge-limited profile; diffusion from the contacts adds carriers in films thinner than about 100 nm":
        "  浓度为空间电荷限制分布的平均值；薄于约 100 nm 的膜中，电极扩散会使载流子更多",
    "  mobility at the measuring conditions":
        "  实验条件下的迁移率",
    ", film ":
        "，膜厚 ",
    "  one carrier ":
        "  单载流子 ",
    ", at this density ":
        "，该浓度下 ",
    " per site)":
        " 每位点)",
    "the carrier density needs a film periodic along x and y":
        "载流子浓度需要在 x、y 方向周期的薄膜",
    "conformational term: map (linear EHT → DFT map), gauss (per-molecule static offsets with the static σ of the DFT conformers), auto (gauss when the map has R² < 0.5), combined (optional: map between molecules plus an offset for the part it misses, with a bootstrap interval; wants 12 or more molecules)":
        "构象项：map (EHT → DFT 线性映射)、gauss (每个分子取静态偏移，σ 为 DFT 构象的静态 σ)、auto (映射 R² < 0.5 时用 gauss)、combined (可选：分子间映射加上映射以外的偏移，给出自举区间；建议 12 个以上分子)",
    "--conf-model gauss or combined: random seed":
        "--conf-model gauss 或 combined：随机数种子",
    "{res} {key}: the combined model needs at least 4 molecules in several frames (--repeat-frames ≥ 2)":
        "{res} {key}：组合模型至少需要 4 个分子、每个分子多帧 (--repeat-frames ≥ 2)",
    "with --conf-dir: model of the conformational term, see site-conf":
        "与 --conf-dir 一起用：构象项模型，见 site-conf",
    "extra step film-network: mobility of large networks at the field and carrier density of a time-of-flight (tof) or space-charge-limited current (sclc) measurement":
        "附加一步 film-network：大网络在飞行时间 (tof) 或空间电荷限制电流 (sclc) 实验的场强与载流子浓度下的迁移率",
    "applied voltages / V (minus the built-in voltage) of --experiment; else --fields is used":
        "--experiment 的外加电压 / V (已减去内建电压)；不填则用 --fields",
    # v2.20.8: film-network --fields, ref-pairs
    "field strengths / V/cm: μ(F) of the largest networks and the Poole–Frenkel slope, to compare with time-of-flight "
    "data at the measured fields, e.g. 1.66e5 2.5e5 3.33e5 4.13e5":
        "场强 / V/cm：最大网络的 μ(F) 与 Poole–Frenkel 斜率，用于与飞行时间实验在相同场强下比较，例如 1.66e5 2.5e5 3.33e5 4.13e5",
    "--fields must be positive (zero field is always computed)": "--fields 必须为正 (零场总会计算)",
    "  μ(F) of the ": "  大网络的 μ(F)：",
    "× networks (geometric mean over the realizations):": "× 超胞 (对各随机实现取几何平均)：",
    "  Poole–Frenkel slope ": "  Poole–Frenkel 斜率 ",
    " (cm/V)^½, extrapolated to zero field ": " (cm/V)^½，外推到零场 ",
    "Match an exported neighbour-pair SQLite table to the Mobilis pair table": "把导出的近邻对 SQLite 表与 Mobilis 近邻表逐对匹配",
    "crystal graph: ": "晶格图：",
    " dimer(s) of symmetry-inequivalent molecules ": " 个二聚体属于对称不等价分子 ",
    " match no coupling group and are left out; compute their couplings with workflow.eht_couplings_for_crystal(all_refs=True)": "，未匹配耦合组，已忽略。请用 workflow.eht_couplings_for_crystal(all_refs=True) 补算。",
    "Incomplete crystal graph: rerun EHT": "晶格图不完整，请重新计算 EHT",
    "count: positive integer required": "近邻数必须为正整数",
    "pathways: missing or nonfinite": "缺少路径或速率非有限值",
    "KMC incomplete: unfinished=": "KMC 未完成，剩余轨迹数=",
    "SCLC: finite voltages >= 0 V": "SCLC 仅支持有限的非负电压",
    "SCLC: unconverged mobility, F=": "SCLC 迁移率未收敛，F=",
    "KMC: invalid rates": "KMC 跳跃速率无效",
    "MLJ: nonfinite rates": "MLJ 速率非有限值",
    "path: finite J, positive r, 3D vector": "路径要求有限耦合、正距离和三维向量",
    "TADF: finite rates >= 0": "TADF 速率应为有限非负数",
    "T > 0, lambda > 0, finite deltaG": "温度和重组能必须为正，自由能变化必须有限",
    "--config / --path / --dimers / --table: mutually exclusive": "配置文件不能与路径、二聚体或表格同时使用",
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
    # v2.21.0
    "    组合模型：映射 σ ":
        "    combined model: map σ ",
    " meV (分子间斜率 ":
        " meV (slope between molecules ",
    ")，映射以外 σ ":
        "), rest σ ",
    " meV；静态构象 σ ":
        " meV; static conformational σ ",
    " meV，自举区间 ":
        " meV, bootstrap interval ",
    "    注意：区间宽于 20 meV，构象 σ 尚未确定；先增加分子 (--extend-molecules)，再决定是否把构象项加入迁移率":
        "    note: the interval is wider than 20 meV, the conformational σ is not settled; add molecules (--extend-molecules) before using the term in a mobility",
    "实验条件下的迁移率 film-network":
        "mobility at the measuring conditions film-network",
    "--experiment 需要 --thickness (nm) 和 --voltages (V) 或 --fields (V/cm)":
        "--experiment needs --thickness (nm) and --voltages (V) or --fields (V/cm)",
    "晶体或截断条件已变，请重新计算 EHT": "CIF / cutoff changed: rerun EHT",
    "晶格图不完整，请重新计算 EHT": "Incomplete crystal graph: rerun EHT",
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
    " cm⁻¹ 只比打印精度大几倍，舍入误差可达 ±": " cm⁻¹ is only a few times the print resolution, rounding error up to ±",
    "%，速率误差约为其两倍": "%, about twice that in the rate",
    " cm⁻¹，用它算的直接 ISC/RISC 只是上限或为零，请结合 Herzberg–Teller / 经 T2 的二阶耦合判断": " cm⁻¹, so the direct ISC/RISC from it is only an upper bound or zero; judge with the Herzberg–Teller and second-order (via T2) couplings",
    "⟩ 打印为 0 (ORCA 只打印两位小数)：真实值小于 ": "⟩ is printed as 0 (ORCA prints two decimals): the true value is below ",
    "SOC 表的文件名 (默认 <输出>_soc.csv)": "file name of the SOC table (default <output>_soc.csv)",
    "写出的能量文件 (默认 energies.json，供 tadf --energies)": "energy file to write (default energies.json, for tadf --energies)",
    "匹配结果 JSON (态对应表与重叠矩阵；orca-soc --map 可用)": "result JSON (state map and overlap matrices; usable by orca-soc --map)",
    "  竖直激发能已写入 ": "  vertical excitation energies written to ",
    " (tadf --energies)；绝热能量请用 dh-energies 组合三个构型": " (tadf --energies); for adiabatic energies combine the three geometries with dh-energies",
    "把第一个输出的竖直激发能写成 energies.json (tadf --energies)；绝热能量用 dh-energies": "write the vertical excitation energies of the first output as energies.json (tadf --energies); adiabatic energies: dh-energies",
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

# v2.1: film-units, ion multipoles, calibration check
EN_ZH_V2.update({
    "    [note] the frontier orbitals do not separate well into the units (population < 70%): check the unit definition":
        "    [注意] 前线轨道不能很好地分到各单元上 (布居 < 70%)：检查单元的划分",
    "    intramolecular coupling rms ": "    分子内耦合均方根 ",
    " (cation or anion)": " (cation 或 anion)",
    " meV; unit energy difference median ": " meV；单元能量差中位数 ",
    " meV; σ of the unit orbital energies ": " meV；单元轨道能的 σ ",
    "; localization term σ ": "；定域项 σ ",
    " unit pairs over ": " 个单元对，帧数 ",
    " frames (": " (",
    " intramolecular)": " 个分子内)",
    " unit sites, ": " 个单元位点，",
    ": unit orbitals on their unit ": "：单元轨道在本单元上的布居平均 ",
    "% on average (lowest ": "% (最低 ",
    "Hopping units inside molecules: split molecules of weakly coupled units (e.g. two triarylamine halves) into units "
    "with unit energies, intramolecular and intermolecular unit couplings; sites and pairs CSV for film-kmc":
        "分子内的跳跃单元：把由弱耦合单元组成的分子 (例如两个三芳胺半边) 拆成单元，计算单元能量、分子内与单元间耦合；"
        "输出 film-kmc 用的位点与近邻对 CSV",
    "[note] the pairs CSV was computed with several orbitals; only its neighbour list and images are used":
        "[注意] 近邻对 CSV 是用多个轨道算的；这里只用它的近邻表与周期像",
    "_pairs.csv --lambda-json … (λ per species as before)": "_pairs.csv --lambda-json … (每种分子的 λ 与原来相同)",
    "  next: film-kmc --sites ": "  下一步：film-kmc --sites ",
    "_pairs.csv of film-couplings (neighbour list and images)": "film-couplings 的 _pairs.csv (近邻表与周期像)",
    "_sites.csv of site-disorder (molecule level)": "site-disorder 的 _sites.csv (分子级)",
    "box: 3D-periodic bulk glass": "box：三维周期的体相玻璃",
    "distributed multipoles of the ions (e.g. TAPC:cation=TAPC_cation.punch): the charge change and the dipole and "
    "quadrupole changes of the ion in the permanent field; needs --multipoles of the neutral molecule (same charge "
    "model)": "离子的分布多极 (例如 TAPC:cation=TAPC_cation.punch)：离子的电荷变化以及偶极、四极变化在永久电场中的能量；"
              "需要同时给出中性分子的 --multipoles (同一电荷模型)",
    "environment radius / Å of the localization term": "定域项的环境半径 / Å",
    "ion multipoles: state ": "离子多极：态 ",
    "last N frames of each .gro (0 = all; as site-disorder)": "每个 .gro 的最后 N 帧 (0 = 全部；与 site-disorder 相同)",
    "leave out the electrostatic localization term (charge change on one unit instead of the whole molecule); for "
    "comparison": "不加静电定域项 (电荷变化集中在一个单元而不是整个分子)；作对照",
    "no sites: use the same --gro, --frames and --species as site-disorder and film-couplings":
        "没有位点：请用与 site-disorder、film-couplings 相同的 --gro、--frames 与 --species",
    "prefix of the outputs (default film_units)": "输出文件前缀 (默认 film_units)",
    "same .gro as site-disorder and film-couplings": "与 site-disorder、film-couplings 相同的 .gro",
    "scale of the EHT unit-energy differences (EHT usually underestimates conformational shifts)":
        "EHT 单元能量差的缩放 (EHT 通常低估构象引起的能级变化)",
    "the units must contain every atom 1–": "单元必须恰好包含每个原子 1–",
    " exactly once": " 各一次",
    "units per residue: RES=auto (split at sp³ carbons) or atom ranges RES=1-40;41-80":
        "每种残基的单元：RES=auto (在 sp³ 碳处自动拆分) 或原子范围 RES=1-40;41-80",
    "  → the carrier is localized on one unit in ": "  → 载流子定域在一个单元上的分子占 ",
    "% of the molecules: use the unit network (film-kmc --sites ": "%：用单元网络 (film-kmc --sites ",
    "  → the carrier is shared by the units in most molecules (": "  → 多数分子中载流子由各单元共享 (",
    "% localized): the molecule as one site (the usual network) is the better model":
        "% 定域)：整个分子作为一个位点 (通常的网络) 更合适",
    ": the automatic split finds only one unit (no sp³ carbon between two conjugated parts); give the atom ranges, e.g. ":
        "：自动拆分只找到一个单元 (两个共轭部分之间没有 sp³ 碳)；请给出原子范围，例如 ",
    ": expected RES=auto or RES=1-40;41-80 (atom numbers from 1, every atom in one unit)":
        "：格式为 RES=auto 或 RES=1-40;41-80 (原子序号从 1 开始，每个原子属于一个单元)",
    ": ion multipoles need the multipoles of the neutral molecule as well (--multipoles RES=neutral.punch), so that "
    "the neutral molecule and the ion use the same charge model":
        "：离子多极需要同时给出中性分子的多极 (--multipoles RES=neutral.punch)，使中性分子与离子用同一电荷模型",
    " units, ": " 个单元，",
    " heavy)": " 个重原子)",
    "unit ": "单元 ",
    " atoms ": " 原子 ",
    ": total charge ": "：总电荷 ",
    ", expected ": "，应为 ",
    " for the ": "，对应 ",
    " multipoles ": " 多极 ",
    " (atom match RMSD ": " (原子匹配 RMSD ",
    " Å): Δq from the two punch files": " Å)：Δq 取自两个 punch 文件",
    " (max change against the batch charges ": " (与批处理电荷相比的最大变化 ",
    "; Δμ, ΔΘ in the permanent field": "；Δμ、ΔΘ 进入永久电场项",
    "Written: ": "已写出：",
})
ZH_EN_V2.update({
    "    偏差 > 3 倍的二聚体 pair_": "    dimer off by more than a factor of 3: pair_",
    "    去掉这些对：k = ": "    without these pairs: k = ",
    "    建议：": "    advice: ",
    " meV (校准后 / DFT = ": " meV (calibrated / DFT = ",
    "--ion-multipoles {it}：格式为 RES:cation=文件.punch 或 RES:anion=文件.punch":
        "--ion-multipoles {it}: expected RES:cation=file.punch or RES:anion=file.punch",
    "EHT 单元能量差的缩放 (EHT 通常低估构象引起的能级变化)":
        "scale of the EHT unit-energy differences (EHT usually underestimates conformational shifts)",
    "RES:cation=阳离子.punch (需同时给中性分子的 --multipoles)": "RES:cation=cation.punch (also give --multipoles of the neutral molecule)",
    "RES=auto 自动在 sp³ 碳处拆分，或 RES=1-40;41-80 (原子序号从 1 开始)":
        "RES=auto splits at sp³ carbons, or RES=1-40;41-80 (atom numbers from 1)",
    "film-couplings 的近邻对 CSV (只用近邻表与周期像)": "pairs CSV of film-couplings (only the neighbour list and images are used)",
    "k (中位数)": "k (median)",
    "k (最小二乘)": "k (least squares)",
    "site-disorder 的分子级位点 CSV (同样的 --gro、--frames)": "molecule-level sites CSV of site-disorder (same --gro, --frames)",
    "一个前线轨道时拟合差：分子可能有两个弱耦合单元、前线轨道近简并，用 --orbitals {n} 重算近邻对并重新校准":
        "poor fit with one frontier orbital: the molecule may have two weakly coupled units with near-degenerate "
        "frontier orbitals; recompute the pairs with --orbitals {n} and calibrate again",
    "一般": "fair",
    "偏差 > 3 倍": "Off > 3×",
    "分子内耦合 / meV": "J intra / meV",
    "分子内跳跃单元": "Hopping units in the molecules",
    "分子拆成跳跃单元 (分子内跳跃)": "Hopping units in molecules (intramolecular hops)",
    "分子拆成跳跃单元：自动在 sp³ 碳处拆分，单元能量、分子内与单元间耦合，输出给薄膜迁移率计算":
        "Molecules split into hopping units: automatic split at sp³ carbons, unit energies, intramolecular and "
        "intermolecular unit couplings, written for the film mobility",
    "单元数": "Units",
    "单元能差中位数 / meV": "Median unit gap / meV",
    "参照对": "Pairs",
    "可用的参照对少于 15 个：导出更多二聚体 (--export-dimers … --calib-pairs 30)":
        "fewer than 15 usable reference pairs: export more dimers (--export-dimers … --calib-pairs 30)",
    "可靠": "good",
    "定域在一个单元": "Localized",
    "差": "poor",
    "拟合由一两个二聚体决定：检查这些对的 DFT 结果 (轨道是否在同一单元上、SCF 是否收敛)；它们的 DFT 值已直接替换":
        "one or two dimers decide the fit: check their DFT results (orbitals on the same unit, SCF converged); their "
        "DFT values already replace the calibrated ones",
    "校准仍不可靠：耦合的整体比例不确定；被校准的对已用 DFT 值，迁移率请分别用最小二乘 k 与中位数 k 计算并报告范围":
        "the calibration is still unreliable: the overall scale of the couplings is uncertain; the reference pairs use "
        "their DFT values; compute the mobility with the least-squares k and with the median k and report the range",
    "校准可靠": "calibration reliable",
    "校准质量：": " calibration quality: ",
    "离子也可用分布多极 (--ion-multipoles RES:cation=文件)：电荷、偶极、四极的变化都进入位点能":
        "Distributed multipoles for the ions too (--ion-multipoles RES:cation=FILE): the changes of charge, dipole and "
        "quadrupole all enter the site energies",
    "耦合校准质量诊断：可靠 / 一般 / 差，列出偏差大的二聚体并给出下一步建议":
        "Quality check of the coupling calibration: good / fair / poor, the dimers that are far off, and what to do next",
    "轨道在本单元": "On own unit",
    "转移积分校准": "Calibration of the couplings",
    "，中位数比值 k = ": ", median-ratio k = ",
    "；最小二乘 k = ": "; least-squares k = ",
    "：校准不可靠，输出中列出了偏差大的二聚体和下一步建议":
        ": calibration unreliable; the output lists the dimers that are far off and what to do next",
    "：载流子多数在各单元间共享，整个分子作为一个位点更合适":
        ": the carrier is shared by the units in most molecules; the molecule as one site is the better model",
    "：载流子多数定域在一个单元上，用单元网络计算迁移率 (位点与近邻对文件已填入下一步)":
        ": the carrier is localized on one unit in most molecules; compute the mobility on the unit network (the "
        "sites and pairs files are filled in for the next step)",
    "空穴校准质量：": "hole calibration quality: ",
    "电子校准质量：": "electron calibration quality: ",
})

# v2.2: site-conf --relax / --conf-source relax / --conf-polarize / sampling report / --extend-molecules
EN_ZH_V2.update({
    "--conf-polarize reference Δq: mean of the conformers (same charge model) or the species Δq of site-disorder":
        "--conf-polarize 的参照 Δq：各构象的平均 (同一电荷模型) 或 site-disorder 的物种 Δq",
    "--conf-polarize: molecules within this distance / Å carry induced dipoles (self-consistent); the others "
    "polarize to first order (0 = whole cluster, slow)":
        "--conf-polarize：此距离 (Å) 内的分子带自洽诱导偶极，其余按一阶极化 (0 = 整个团簇，较慢)",
    "add the conformer-specific charge redistribution of the ion in the polarizable film: Δq of each conformer (from "
    "its outputs) instead of one Δq per species, Thole induction as site-disorder":
        "加入构象专属的离子电荷重新分布在可极化薄膜中的能量：每个构象用自己输出中的 Δq 代替物种平均 Δq，"
        "诱导按 site-disorder 的 Thole 模型",
    "also export a partial relaxation: neutral optimized with the torsions of the rotatable bonds frozen at the MD "
    "values, ions at that geometry (*_rlx jobs; removes force-field bond-length noise)":
        "同时导出局部弛豫：中性分子优化、可转动键的二面角冻结在 MD 值，离子在该几何上算单点 (*_rlx 作业；去掉力场键长噪声)",
    "conformational term from gas-phase single points (gas), from the embedded single points minus the "
    "site-disorder shift of the same molecule (env: the term as it acts inside the film; needs --embed jobs and "
    "--sites) or from the partially relaxed single points (relax: --relax jobs)":
        "构象项来源：气相单点 (gas)；嵌入单点减去同一分子的 site-disorder 位移 (env：薄膜中实际起作用的构象项，"
        "需要 --embed 作业与 --sites)；或局部弛豫单点 (relax：--relax 作业)",
    "target standard error (meV) of the conformational σ: the report says how many molecules it needs":
        "构象 σ 的目标标准误差 (meV)：报告给出达到它需要多少个分子",
    "with --export of an existing conformer folder: add this many new molecules per species, chosen where the EHT "
    "HOMO distribution has the largest gaps, each in --repeat-frames frames":
        "与 --export 已有构象文件夹一起用：每个物种再加这么多个新分子 (选在 EHT HOMO 分布空缺最大处)，每个取 --repeat-frames 帧",
    "conf_{c:03d}: no charges in {f} (Gaussian output without population analysis?)":
        "conf_{c:03d}：{f} 中没有原子电荷 (Gaussian 输出没有布居分析？)",
    "conf_{c:03d}: {n} charges in {f}, the molecule has {m} atoms": "conf_{c:03d}：{f} 中有 {n} 个电荷，分子有 {m} 个原子",
    "no conformer has the charges of the neutral molecule and an ion (needed for --conf-polarize)":
        "没有构象同时有中性分子和离子的电荷 (--conf-polarize 需要)",
})
ZH_EN_V2.update({
    "    注意：输出中没有 ESP 电荷，用的是 Mulliken 电荷 (噪声较大，主要抬高动态部分)；新导出的单点已带 pop=chelpg":
        "    note: no ESP charges in the outputs, Mulliken charges used (noisier, raises mainly the dynamic part); new "
        "exports already request pop=chelpg",
    "  另有局部弛豫 (*_rlx)：中性分子优化键长键角、可转动键的二面角冻结在 MD 值，离子在弛豫后的几何上算单点；"
    "去掉力场键长噪声，用 --conf-source relax 读取":
        "  also partial relaxation (*_rlx): neutral bond lengths and angles optimized, torsions of the rotatable bonds "
        "frozen at the MD values, ions at the relaxed geometry; removes force-field bond-length noise, read with "
        "--conf-source relax",
    "--conf-source relax：没有算完的局部弛豫单点 (导出时加 --relax 并算完 *_rlx 作业)":
        "--conf-source relax: no finished partial-relaxation single points (export with --relax and run the *_rlx jobs)",
    "--extend-frames 与 --extend-molecules 不能同时用": "--extend-frames and --extend-molecules cannot be used together",
    "构象专属电荷的极化修正：每个构象用自己的离子电荷变化 Δq 代替物种平均，在半径 ":
        "polarization correction with conformer-specific charges: Δq of each conformer instead of the species mean, "
        "recomputed in the polarizable environment of radius ",
    " Å 的可极化环境中重算 (同一帧、同一分子)…": " Å (same frame, same molecule)…",
    "构象项取自局部弛豫的单点 (键长键角已优化，二面角保持 MD 值)":
        "conformational term from the partially relaxed single points (bond lengths and angles optimized, torsions at "
        "the MD values)",
    "：静态构象 σ MD 几何 ": ": static conformational σ at the MD geometry ",
    " meV → 局部弛豫 ": " meV → partially relaxed ",
    " meV；动态 ": " meV; dynamic ",
    "诱导部分 (嵌入单点已含静电)": "induction part (the embedded single points contain the electrostatics)",
    "构象平均 Δq": "conformer-mean Δq",
    "物种 Δq (与位点 CSV 相同)": "species Δq (as in the sites CSV)",
    " 个构象 (": " conformers (",
    " 电荷，参照 ": " charges, reference ",
    ")：修正平均 ": "): mean correction ",
    " meV，构象间 σ ": " meV, σ over conformers ",
    "，与原构象能的相关系数 ": ", correlation with the uncorrected conformer energy ",
    "    修正后 ": "    corrected ",
    "静态 σ": "static σ",
    " 构象样本：": " conformer sample: ",
    " 个构象，": " conformers, ",
    " meV (自举 68% 区间 ": " meV (bootstrap 68% interval ",
    "；映射 R² 68% 区间 ": "; map R² 68% interval ",
    "    样本不足：标准误差降到 ": "    too few molecules: a standard error of ",
    " meV 约需 ": " meV needs about ",
    " 个分子；可加 --export 同一文件夹 --extend-molecules ": " molecules; add --export <same folder> --extend-molecules ",
    " (按 EHT 分布的空缺补分子)": " (new molecules where the EHT distribution has gaps)",
    "    样本足够：标准误差 ≤ ": "    enough molecules: standard error ≤ ",
    "  加到已有的导出中：": "  added to the existing export: ",
    " 个新分子 (填补 EHT 分布的空缺)，每个 ": " new molecules (filling the gaps of the EHT distribution), each in ",
})
ZH_EN_V2.update({
    "构象项局部弛豫 (--relax)：二面角冻结在 MD 值、只优化键长键角，去掉力场键长噪声 (--conf-source relax 读取)":
        "Partial relaxation for the conformational term (--relax): torsions frozen at the MD values, only bond lengths "
        "and angles optimized, removes force-field bond-length noise (read with --conf-source relax)",
    "构象项的极化修正 (--conf-polarize)：每个构象用自己的离子电荷分布，在可极化薄膜中重算能量":
        "Polarization correction of the conformational term (--conf-polarize): each conformer with its own ion charge "
        "distribution, energy recomputed in the polarizable film",
    "构象样本够不够：自举给出静态 σ 的不确定度与所需分子数，--extend-molecules 按缺口补新分子":
        "Is the conformer sample large enough: bootstrap uncertainty of the static σ and the number of molecules "
        "needed; --extend-molecules adds new molecules where the distribution has gaps",
    "与 --export 已有文件夹一起用：按 EHT 分布的空缺再加几个新分子":
        "with --export of an existing folder: add new molecules where the EHT distribution has gaps",
    "导出时同时写局部弛豫作业 (*_rlx)：二面角冻结、键长键角优化":
        "also write partial-relaxation jobs (*_rlx) on export: torsions frozen, bond lengths and angles optimized",
    "需配合 --calibrate：每个构象用自己的离子电荷，在可极化环境中修正构象能":
        "with --calibrate: each conformer with its own ion charges, conformational energy corrected in the "
        "polarizable environment",
    "极化修正的参照：mean (构象平均，推荐) 或 species (与位点 CSV 相同)":
        "reference of the polarization correction: mean (conformer mean, recommended) or species (as in the sites CSV)",
    "极化修正的团簇半径 / Å": "cluster radius of the polarization correction / Å",
    "此距离内自洽极化，其余一阶 (0 = 全部自洽，较慢)":
        "self-consistent polarization within this distance, first order beyond (0 = all self-consistent, slow)",
    "构象 σ 的目标标准误差 / meV：报告所需分子数": "target standard error of the conformational σ / meV: the number of molecules needed is reported",
    "个分子": "molecules",
    "约需": "needs about",
    "构象样本不足 (自举标准误差)：": "too few conformer molecules (bootstrap standard error): ",
    "。可用 --extend-molecules 补新分子": ". Add new molecules with --extend-molecules",
    "构象样本足够：": "conformer sample large enough: ",
    "构象专属电荷的极化修正 (构象间)：": "polarization correction with conformer-specific charges (over conformers): ",
    "局部弛豫后的静态构象 σ (MD 几何 → 弛豫)：": "static conformational σ after partial relaxation (MD geometry → relaxed): ",
})

# v2.3: film-units --unit-lambda / --induction / --export-fragments
EN_ZH_V2.update({
    "    induction of the localized charge: mean ": "    电荷定域在单元上的诱导能：平均 ",
    " meV (static part σ ": " meV (静电部分 σ ",
    " meV): ion charge on the units ": " meV)：离子电荷在各单元上 ",
    "; λ share ": "；λ 份额 ",
    " → λ_unit / λ_molecule ": " → λ_单元 / λ_分子 ",
    ": λ decomposition (harmonic ": "：λ 原子分解 (谐振 ",
    ": unit λ ": "：单元 λ ",
    ": units with different λ get their own labels ": "：λ 不同的单元在位点与近邻对文件中用各自的标签 ",
    " in the sites and pairs": "",
    "--induction: molecules within this distance / Å are polarized self-consistently, the others to first order":
        "--induction：此距离 (Å) 内的分子自洽极化，其余按一阶",
    "JSON of film-lambda (λ, λ_out, gas-phase levels): the unit λ replace the molecular λ in a copy "
    "(<out>_lambda.json)": "film-lambda 的 JSON (λ、λ_out、气相能级)：在副本 (<前缀>_lambda.json) 中用单元 λ 替换分子 λ",
    "localization term with induction: the charge of each unit in the polarizable environment (Thole, as "
    "site-disorder) instead of the permanent-charge potential only":
        "定域项加诱导能：每个单元的电荷放在可极化环境中计算 (Thole，同 site-disorder)，不只用永久电荷的电势",
    "reorganization energy of the units: RES=λ (eV, all units), RES=λ1,λ2 (one per unit) or "
    "RES=neutral_freq,ion_freq (frequency outputs of the molecule: atom decomposition of λ scaled by the ion charge "
    "on each unit; needs --lambda-json). Writes <out>_lambda.json for film-kmc":
        "单元的重组能：RES=λ (eV，所有单元)、RES=λ1,λ2 (每个单元一个) 或 RES=中性freq输出,离子freq输出 (整分子 λ 的原子分解，"
        "按各单元上的离子电荷换算；需要 --lambda-json)。写出给 film-kmc 的 <前缀>_lambda.json",
    "write capped unit fragments (H on the cut bonds) to this folder, for a four-point λ of each unit (reorg-gen)":
        "把带氢封端 (切断的键上加 H) 的单元片段写到这个文件夹，用 reorg-gen 算每个单元的四点法 λ",
    "wrote {n} capped unit fragments (H on the cut bonds) to {d}: four-point λ of each unit with reorg-gen":
        "已把 {n} 个带氢封端的单元片段写到 {d}：可用 reorg-gen 算每个单元的四点法 λ",
    "localization term with induction: each unit's charge in the polarizable environment (self-consistent within "
    "{r:g} Å), one cluster calculation per molecule and frame":
        "定域项含诱导能：每个单元的电荷放在可极化环境中 ({r:g} Å 内自洽)，每帧每个分子一次团簇计算",
    "--induction needs the localization term (remove --no-loc)": "--induction 需要定域项 (去掉 --no-loc)",
    "--unit-lambda {it}: expected RES=λ, RES=λ1,λ2 (one per unit, eV) or RES=neutral_freq,ion_freq (outputs)":
        "--unit-lambda {it}：应为 RES=λ、RES=λ1,λ2 (每个单元一个，eV) 或 RES=中性freq输出,离子freq输出",
    "--unit-lambda {res}: the factors from the decomposition need the λ of the molecule: give --lambda-json":
        "--unit-lambda {res}：原子分解给出的是比例，需要分子的 λ：请给出 --lambda-json",
    "--unit-lambda {res}: {n} values for {m} units": "--unit-lambda {res}：给了 {n} 个值，但有 {m} 个单元",
    "{res} unit {u}: only {p:.0%} of the ion charge in the decomposed calculation; factor taken from an equivalent unit":
        "{res} 单元 {u}：分解所用计算中只有 {p:.0%} 的离子电荷在该单元上；比例取自等价单元",
    "{res} unit {u}: only {p:.0%} of the ion charge and no equivalent unit; the molecular λ is used":
        "{res} 单元 {u}：只有 {p:.0%} 的离子电荷，且没有等价单元；用分子的 λ",
})
ZH_EN_V2.update({
    "RES=0.20 或 RES=0.20,0.22 (每个单元)，或 RES=中性freq输出,离子freq输出 (按原子分解换算，需 --lambda-json)":
        "RES=0.20 or RES=0.20,0.22 (one per unit), or RES=neutral_freq_output,ion_freq_output (atom decomposition, "
        "needs --lambda-json)",
    "film-lambda 的 JSON：单元 λ 替换其中分子 λ，写出 <前缀>_lambda.json 给 film-kmc":
        "JSON of film-lambda: the unit λ replace the molecular λ, written to <prefix>_lambda.json for film-kmc",
    "写出带氢封端的单元片段 (xyz)，可用 reorg-gen 直接算每个单元的四点法 λ":
        "write capped unit fragments (xyz) for a four-point λ of each unit with reorg-gen",
    "单元带电时的诱导能 (--induction)：电荷定域在一个单元上时邻居极化更强，按可极化环境计入位点能":
        "Induction energy of charged units (--induction): a charge localized on one unit polarizes the neighbours more "
        "strongly; included in the site energies through the polarizable environment",
    "单元重组能 λ：": "unit reorganization energy λ: ",
    "定域项加诱导能：每个单元的电荷在可极化环境中计算 (较慢，每帧每个分子一次团簇计算)":
        "localization term with induction: the charge of each unit in the polarizable environment (slower: one "
        "cluster calculation per molecule and frame)",
    "电荷定域在单元上的诱导能 (平均，σ)：": "induction energy of the charge localized on a unit (mean, σ): ",
    "诱导能：此距离内自洽极化，其余一阶 / Å": "induction: self-consistent within this distance, first order beyond / Å",
    "跳跃单元的重组能 (--unit-lambda)：由整分子 λ 的原子分解按单元电荷换算，或手动给值；可导出带氢封端的单元片段":
        "Reorganization energy of hopping units (--unit-lambda): from the atom decomposition of the molecular λ scaled "
        "by the unit charge, or given directly; capped unit fragments can be exported",
    "；单元 λ 文件已填入下一步的 film-kmc": "; the unit λ file is filled in for the next film-kmc",
})

# v2.4.0 exp-compare
EN_ZH_V2.update({
    '{k}: {f}, column {c}, x in {u}, {n} points': '{k}：{f}，列 {c}，横轴单位 {u}，{n} 个点',
    'calculated absorption from {n} vertical excitations of {f} (Gaussian FWHM {w:g} eV)': '计算吸收谱：{f} 中 {n} 个竖直激发展宽而成 (高斯 FWHM {w:g} eV)',
    '\nBands (calculated and measured):': '\n谱带 (计算与实测)：',
    '\nDecay {f} ({n} points, time in {u}; {m}{p}):': '\n衰减曲线 {f} ({n} 个点，时间单位 {u}；{m}{p})：',
    'tail fit from the maximum': '从最大值开始的尾部拟合',
    'reconvolution with the instrument response': '与仪器响应重卷积拟合',
    '; Poisson weights': '；泊松权重',
    '[note] {f}: no calculated rates (k_r_S1) found': '[注意] {f}：没有找到计算的速率 (k_r_S1)',
    '  calculated ({f}, T = {t} K) against measured:': '  计算值 ({f}，T = {t} K) 与实测值：',
    '\nn, k ({x} against {c}), {lo:.0f}–{hi:.0f} nm:': '\nn、k ({x} 对比 {c})，{lo:.0f}–{hi:.0f} nm：',
    '  ← preferred (BIC)': '  ← 推荐 (BIC)',
    ' (half width mirrored)': ' (半宽按另一侧镜像)',
    '  {k:<28s} peak {pe:.3f} eV ({pn:.1f} nm), FWHM {w:.0f} meV ({wn:.1f} nm){m}{o}': '  {k:<20s} 峰 {pe:.3f} eV ({pn:.1f} nm)，FWHM {w:.0f} meV ({wn:.1f} nm){m}{o}',
    '    calc − exp: peak {dp:+.0f} meV ({dn:+.1f} nm), FWHM {dw:+.0f} meV; overlap {ov:.3f} (peaks aligned {ovs:.3f}), RMS error {rm:.3f} (aligned {rms:.3f})': '    计算 − 实测：峰 {dp:+.0f} meV ({dn:+.1f} nm)，FWHM {dw:+.0f} meV；线形重叠 {ov:.3f} (峰对齐后 {ovs:.3f})，均方根误差 {rm:.3f} (对齐后 {rms:.3f})',
    '    measured 10 % onset: {e:.3f} eV ({n:.0f} nm)': '    实测 10% 起始：{e:.3f} eV ({n:.0f} nm)',
    '  Stokes shift ({src}): measured {x:.0f} meV, calculated {c}': '  Stokes 位移 ({src})：实测 {x:.0f} meV，计算 {c}',
    '  0-0 energy from the crossing of absorption and emission: measured {x:.3f} eV, calculated {c}': '  吸收与发射交点给出的 0-0 能量：实测 {x:.3f} eV，计算 {c}',
    '  → the calculated {k} is {d:.0f} meV {hl}: a typical excitation-energy error of the functional; spectrum --e-s1 / refractive --td-shift {s:+.2f} moves it onto the measurement (the shape is compared separately: aligned overlap {ov:.2f})': '  → 计算的{k}{hl} {d:.0f} meV：泛函激发能的典型误差；spectrum --e-s1 / refractive --td-shift {s:+.2f} 可移到实测位置 (线形单独比较：对齐后重叠 {ov:.2f})',
    '  → the measured band is wider by {d:.0f} meV: inhomogeneous broadening of the film (or solvent); try spectrum --broaden {b:.0f}': '  → 实测谱带宽 {d:.0f} meV：薄膜 (或溶剂) 的非均匀展宽；可试 spectrum --broaden {b:.0f}',
    '  → the calculated band is wider by {d:.0f} meV: check soft low-frequency modes (spectrum --duschinsky none --curvilinear, --env-cage)': '  → 计算谱带宽 {d:.0f} meV：检查软的低频模 (spectrum --duschinsky none --curvilinear、--env-cage)',
    '  → with the peaks aligned the band shapes agree (overlap {ov:.2f} ≥ 0.95)': '  → 峰对齐后线形一致 (重叠 {ov:.2f} ≥ 0.95)',
    '  {n}-exponential: τ = {taus} ns, intensity fractions {fr}; ⟨τ⟩_int {ti:.3g} ns; χ²_red {c:.2f}{p}': '  {n} 指数：τ = {taus} ns，强度份额 {fr}；强度加权 ⟨τ⟩ {ti:.3g} ns；χ²_red {c:.2f}{p}',
    '  with PLQY {q:.2f}: k_r = {kr:.2e} s⁻¹, k_nr = {knr:.2e} s⁻¹': '  结合 PLQY {q:.2f}：k_r = {kr:.2e} s⁻¹，k_nr = {knr:.2e} s⁻¹',
    '  with PLQY {q:.2f} (prompt {pp:.2f}, delayed {pd:.2f}): k_r = {kr:.2e}, k_ISC ≤ {ki:.2e}, k_RISC = {kri:.2e} s⁻¹ (S1 internal conversion neglected)': '  结合 PLQY {q:.2f} (瞬时 {pp:.2f}，延迟 {pd:.2f})：k_r = {kr:.2e}，k_ISC ≤ {ki:.2e}，k_RISC = {kri:.2e} s⁻¹ (忽略 S1 内转换)',
    '    {k:<14s} calc {c:.3g}  exp {x:.3g}  log10(calc/exp) {r:+.2f}': '    {k:<14s} 计算 {c:.3g}  实测 {x:.3g}  log10(计算/实测) {r:+.2f}',
    '  n_{c}: mean Δn (calc − exp) {m:+.3f}, RMS {r:.3f}{t}': '  n_{c}：平均 Δn (计算 − 实测) {m:+.3f}，均方根 {r:.3f}{t}',
    '; transparent part {m:+.3f} (RMS {r:.3f})': '；透明区 {m:+.3f} (均方根 {r:.3f})',
    '    λ = {L} nm: n calc {c:.3f}, exp {x:.3f}': '    λ = {L} nm：n 计算 {c:.3f}，实测 {x:.3f}',
    '    k maximum: calc {kc:.3f} at {lc:.0f} nm, exp {kx:.3f} at {lx:.0f} nm (Δλ {d:+.0f} nm)': '    k 最大值：计算 {kc:.3f} 位于 {lc:.0f} nm，实测 {kx:.3f} 位于 {lx:.0f} nm (Δλ {d:+.0f} nm)',
    '  birefringence n_e − n_o at {L:.0f} nm: calc {c:+.3f}, exp {x:+.3f}': '  双折射 n_e − n_o ({L:.0f} nm)：计算 {c:+.3f}，实测 {x:+.3f}',
    '  [note] the measured n, k have one component: compared with the in-plane n_o of the calculation (what near-normal ellipsometry of an anisotropic film mostly sees)': '  [注意] 实测 n、k 只有一个分量：与计算的面内 n_o 比较 (各向异性薄膜的近正入射椭偏主要反映 n_o)',
    'too high': '偏高',
    'too low': '偏低',
    'absorption band': '吸收谱带',
    'PLE band': '激发谱带',
    'emission band': '发射谱带',
    'phosphorescence band': '磷光谱带',
    'absorption band (calc)': '吸收谱带 (计算)',
    'absorption band (exp)': '吸收谱带 (实测)',
    'PLE band (calc)': '激发谱带 (计算)',
    'PLE band (exp)': '激发谱带 (实测)',
    'emission band (calc)': '发射谱带 (计算)',
    'emission band (exp)': '发射谱带 (实测)',
    'phosphorescence band (calc)': '磷光谱带 (计算)',
    'phosphorescence band (exp)': '磷光谱带 (实测)',
    '  [note] transmittance converted to absorbance A = −log10 T': '  [注意] 透过率已换算为吸光度 A = −log10 T',
    ' columns: column 2 (': ' 列：使用第 2 列 (',
    ') used; choose another with FILE@N or FILE@name': ')；用 文件@列号 或 文件@列名 选择其它列',
    ' does not exist (': ' 不存在 (共 ',
    ' vertical excitations of ': ' 个竖直激发，来自 ',
    '--calc-td: shift of the excitation energies / eV': '--calc-td：激发能平移 / eV',
    ': no dispersion and no n_o (refractive JSON with --e0 or --td expected)': '：没有色散数据也没有 n_o (需要带 --e0 或 --td 的 refractive JSON)',
    ': no positive intensity in column ': '：该列没有正的强度：',
    ': no table of numbers found (at least 3 rows of numeric columns are needed)': '：没有找到数据表 (至少需要 3 行数值列)',
    ': only one column; a second (intensity) column is needed': '：只有一列；还需要强度列',
    'CSV of the spectrum command (E_eV, absorption, fluorescence, phosphorescence)': 'spectrum 命令输出的 CSV (E_eV、吸收、荧光、磷光)',
    'Gaussian or ORCA excited-state output: vertical excitations broadened into an absorption spectrum': 'Gaussian 或 ORCA 激发态输出：竖直激发展宽为吸收谱',
    'JSON of tadf, tvcf or emitter-report (k_r, k_ISC, k_RISC, τ, PLQY)': 'tadf、tvcf 或 emitter-report 的 JSON (k_r、k_ISC、k_RISC、τ、PLQY)',
    'Measured optical data against the predictions: PL / absorption / PLE / phosphorescence spectra (peak, FWHM, onset, Stokes shift, shape overlap), decay curves (one or two exponentials, rates with the PLQY) and ellipsometry n, k; text exports of the instruments are read directly': '实测光学数据与预测对比：PL / 吸收 / PLE / 磷光光谱 (峰位、半峰宽、起始、Stokes 位移、线形重叠)，寿命衰减曲线 (单 / 双指数，结合 PLQY 得到速率常数) 与椭偏 n、k；直接读取仪器导出的文本文件',
    'absorption band compared: the lowest-energy band (S0→S1) or the strongest': '比较哪个吸收谱带：能量最低的谱带 (S0→S1) 或最强的谱带',
    'baseline of measured spectra: auto (emission: lowest points; absorption: none), edge, none': '实测光谱的基线：auto (发射谱取最低点；吸收谱不扣)、edge (边缘)、none (不扣)',
    'calculated absorption as a table (x, intensity)': '计算的吸收谱表格 (x, 强度)',
    'calculated absorption from ': '计算吸收谱：',
    'calculated and measured n, k have no common wavelength range': '计算与实测的 n、k 没有共同的波长范围',
    'calculated emission as a table (x, intensity)': '计算的发射谱表格 (x, 强度)',
    'calculated phosphorescence as a table (x, intensity)': '计算的磷光谱表格 (x, 强度)',
    'end of the fitted range / ns': '拟合区间终点 / ns',
    'fewer than 6 points in the fitted range of the decay': '衰减曲线拟合区间内少于 6 个点',
    'figure: move each calculated band onto the measured peak': '作图：把每条计算谱带移到实测峰位',
    'instrument response of the decay (same time axis): reconvolution fit': '衰减曲线的仪器响应 (同一时间轴)：重卷积拟合',
    'largest number of exponentials fitted': '拟合的最多指数项数',
    'measured PL excitation spectrum (compared with the calculated absorption)': '实测 PL 激发谱 (与计算吸收谱比较)',
    'measured PLQY (0–1): rate constants from the decay': '实测 PLQY (0–1)：由衰减曲线得到速率常数',
    'measured absorption (absorbance or transmittance) spectrum': '实测吸收光谱 (吸光度或透过率)',
    'measured n, k (ellipsometry export: wavelength or energy, n, k; or n_o, k_o, n_e, k_e)': '实测 n、k (椭偏导出：波长或能量, n, k；或 n_o, k_o, n_e, k_e)',
    'measured phosphorescence spectrum (low temperature or delayed gate)': '实测磷光光谱 (低温或延迟门控)',
    'measured prompt part of the PLQY (default: from the intensity fractions of the fit)': '实测 PLQY 中的瞬时部分 (默认由拟合的强度份额得到)',
    'nothing to compare: give measured data (--pl, --abs, --ple, --phos, --decay, --nk)': '没有可比较的数据：请给出实测数据 (--pl、--abs、--ple、--phos、--decay、--nk)',
    'prefix of the outputs (default exp_compare)': '输出文件前缀 (默认 exp_compare)',
    'start of the fitted range / ns (default: maximum)': '拟合区间起点 / ns (默认取最大值处)',
    'temperature / K of the calculated rates': '计算速率对应的温度 / K',
    'the decay fit did not converge': '衰减曲线拟合不收敛',
    'time unit of the decay when the header does not say': '表头没有写明时，衰减曲线的时间单位',
    'x axis of the spectra figure': '光谱图的横轴',
    'measured PL (fluorescence) spectrum; FILE@N or FILE@name picks a column': '实测 PL (荧光) 光谱；文件@列号 或 文件@列名 选择列',
    'measured PL decay (time, counts)': '实测 PL 衰减曲线 (时间, 计数)',
    'calculated': '计算',
    'measured': '实测',
    'options': '选项',
    'refractive JSON (with --e0 or --td) or n k table (--write-nk)': 'refractive 的 JSON (带 --e0 或 --td) 或 n k 表 (--write-nk)',
    '--nk needs --calc-nk (refractive JSON or n k table)': '--nk 需要 --calc-nk (refractive 的 JSON 或 n k 表)',
    ': no column named ': '：没有名为此的列：',
    'unknown time unit ': '未知的时间单位 ',
})

# v2.4.0 exp-compare
ZH_EN_V2.update({
    'Gaussian / ORCA 输出': 'Gaussian / ORCA output',
    'PL 发射': 'PL emission',
    'Stokes 位移：实测 ': 'Stokes shift: measured ',
    'refractive JSON / n k 表': 'refractive JSON / n k table',
    'refractive 的 JSON (需 --e0 或 --td) 或 --write-nk 写出的 n k 表': 'refractive JSON (needs --e0 or --td) or the n k table of --write-nk',
    'spectrum 命令输出的 CSV (含吸收、荧光、磷光列)': 'CSV of the spectrum command (absorption, fluorescence, phosphorescence columns)',
    'tadf / emitter-report 的 JSON：计算的寿命与速率常数': 'JSON of tadf / emitter-report: calculated lifetimes and rate constants',
    '。线形另看“对齐后线形重叠”；按输出中的建议平移激发能后再比较': '. Judge the shape by the aligned overlap; shift the excitation energy as suggested in the output and compare again',
    '与实测光学数据对比': 'Comparison with measured optical data',
    '仪器响应函数 (同一时间轴)：给出后改为重卷积拟合，适合短寿命': 'instrument response (same time axis): reconvolution fit, for short lifetimes',
    '作图时把计算谱移到实测峰位，只比较线形': 'figure: move the calculated band onto the measured peak, compare the shape only',
    '半峰宽 计算/实测 / meV': 'FWHM calc/exp / meV',
    '只有 TD 计算时：Gaussian / ORCA 激发态输出，竖直激发展宽为吸收谱': 'with a TD calculation only: Gaussian / ORCA excited-state output, vertical excitations broadened into an absorption spectrum',
    '吸收谱': 'absorption',
    '实测 PL 光谱；多列时用 文件@列号 或 文件@列名 选择 (默认第 2 列)': 'measured PL spectrum; with several columns choose FILE@N or FILE@name (default column 2)',
    '实测 PLQY (0–1)：由衰减拟合得到 k_r、k_ISC、k_RISC': 'measured PLQY (0–1): k_r, k_ISC, k_RISC from the decay fit',
    '实测光谱、寿命与 n,k 对比': 'Measured spectra, lifetimes and n,k',
    '实测吸收光谱 (吸光度或透过率 %T，透过率自动换算为吸光度)': 'measured absorption spectrum (absorbance or transmittance %T, converted to absorbance)',
    '实测寿命衰减曲线 (时间, 计数)；时间单位从表头识别 (ps / ns / µs / ms)': 'measured decay curve (time, counts); time unit from the header (ps / ns / µs / ms)',
    '实测激发光谱 (PLE)，与计算吸收谱比较': 'measured excitation spectrum (PLE), compared with the calculated absorption',
    '实测磷光光谱 (低温或延迟门控)，与计算磷光比较': 'measured phosphorescence spectrum (low temperature or delayed gate), compared with the calculated phosphorescence',
    '对齐后线形重叠': 'aligned overlap',
    '导入实测 PL / 吸收 / PLE / 磷光光谱 (仪器导出的 txt、csv 直接读，自动识别表头、单位与多列)，与预测比较峰位、半峰宽、起始、Stokes 位移与线形重叠': 'import measured PL / absorption / PLE / phosphorescence spectra (txt, csv exports read directly, header, unit and columns recognised) and compare peak, FWHM, onset, Stokes shift and shape overlap with the prediction',
    '寿命 τ / ns': 'lifetime τ / ns',
    '峰位与实测相差在 100 meV 以内：': 'peaks within 100 meV of the measurement: ',
    '峰位偏差较大：': 'large peak deviation: ',
    '峰位差 / meV': 'Δpeak / meV',
    '椭偏 n,k 与 refractive 预测对比：透明区 Δn、550 / 633 nm 折射率、k 峰位置与双折射': 'ellipsometry n,k against the refractive prediction: Δn in the transparent range, n at 550 / 633 nm, k peak position and birefringence',
    '椭偏导出的 n,k (波长或能量, n, k；或 n_o, k_o, n_e, k_e)': 'n,k exported by the ellipsometer (wavelength or energy, n, k; or n_o, k_o, n_e, k_e)',
    '激发谱 (PLE)': 'excitation (PLE)',
    '由寿命与 PLQY：k_r = ': 'from lifetimes and PLQY: k_r = ',
    '磷光谱': 'phosphorescence',
    '荧光寿命衰减单 / 双指数拟合 (尾部拟合或用仪器响应重卷积)，配合实测 PLQY 得到 k_r、k_ISC、k_RISC 并与 tadf 结果比较': 'one- / two-exponential fit of PL decays (tail fit or reconvolution with the instrument response); with the measured PLQY k_r, k_ISC, k_RISC compared with tadf',
    '表格 / 仪器导出': 'table / instrument export',
    '计算与实测对比': 'Calculated vs measured',
    '计算激发能整体平移 / eV (按结果中建议的值可对齐实测峰)': 'shift of all calculated excitation energies / eV (the value suggested in the output aligns the measured peak)',
})

# v2.5.0 solvato / pl-aniso
EN_ZH_V2.update({
    '\nmeasured series ({n} media): Stokes shift = {m:.0f}·Δf + {c:.0f} cm⁻¹ (R² {r2:.3f}) → |Δμ| = {d:.2f}{se} D for a = {a:.2f} Å':
        '\n实测系列 ({n} 种介质)：Stokes 位移 = {m:.0f}·Δf + {c:.0f} cm⁻¹ (R² {r2:.3f}) → |Δμ| = {d:.2f}{se} D (a = {a:.2f} Å)',
    '\nrigid film (energy migration, R₀ = {r:g} nm, ρ = {d:g} g/cm³{th}):': '\n刚性薄膜 (能量迁移，R₀ = {r:g} nm，ρ = {d:g} g/cm³{th})：',
    '\nsolution (Perrin, sphere V = {v:.0f} Å³, T = {t:g} K):': '\n溶液 (Perrin 方程，球体 V = {v:.0f} Å³，T = {t:g} K)：',
    '  [note] geometries not superposable (different atoms): dipoles taken as given in their own frames':
        '  [注意] 两个结构的原子不一致，无法叠合：偶极按各自坐标系使用',
    '  excited-state dipole rotated into the ground-state frame (heavy-atom RMSD {r:.2f} Å)':
        '  激发态偶极已转到基态坐标系 (重原子 RMSD {r:.2f} Å)',
    '  homo-transfer Förster radius fitted to the measured film series: R₀ = {r:.2f} nm (given {g})':
        '  由实测薄膜浓度系列拟合的同分子 Förster 半径：R₀ = {r:.2f} nm (输入值 {g})',
    '  measured r₀ (rigid, dilute) {r:.3f} → β = {b}; calculated β {c:.1f}°': '  实测 r₀ (刚性、稀释) {r:.3f} → β = {b}；计算 β {c:.1f}°',
    '  measured {s}: r = {r:.3f}{x}': '  实测 {s}：r = {r:.3f}{x}',
    '  {k}: calc − exp offset {o:+.0f} meV (functional error, constant), trend RMS after the offset {r:.0f} meV ({n} media)':
        '  {k}：计算 − 实测 整体偏移 {o:+.0f} meV (泛函误差，常数)，扣除偏移后趋势均方根 {r:.0f} meV ({n} 种介质)',
    '  |Δμ| calculated {c:.2f} D, from the measured slope {x:.2f} D (ratio {q:.2f})': '  |Δμ| 计算 {c:.2f} D，由实测斜率 {x:.2f} D (比值 {q:.2f})',
    '  ΔE_ST from {lo} to {hi}: {a:+.0f} → {b:+.0f} meV (T1 dipole {mt:.2f} D)': '  ΔE_ST 从 {lo} 到 {hi}：{a:+.0f} → {b:+.0f} meV (T1 偶极 {mt:.2f} D)',
    '  → calculated and measured |Δμ| agree within 20 %': '  → 计算与实测 |Δμ| 相差在 20% 以内',
    '  → the calculated |Δμ| is larger than measured: excess charge-transfer character (too little exact exchange) or a cavity radius that is too small':
        '  → 计算 |Δμ| 大于实测：电荷转移性质偏强 (精确交换比例过低) 或空腔半径偏小',
    '  → the calculated |Δμ| is smaller than measured: the excited state is less charge-transfer than in solution (functional with too much exact exchange, or the S1 geometry is not relaxed in a polar medium)':
        '  → 计算 |Δμ| 小于实测：激发态的电荷转移性质弱于溶液中 (泛函精确交换比例过高，或 S1 几何未在极性介质中弛豫)',
    '  → β > 54.7° gives r₀ < 0: the absorbing state is not the emitting one (S2 or higher band excited)':
        '  → β > 54.7° 时 r₀ < 0：吸收态不是发射态 (激发到 S2 或更高谱带)',
    'Fluorescence anisotropy vs concentration': '荧光各向异性随浓度变化',
    'Fluorescence anisotropy: r₀ from the angle between the absorbing and emitting transition dipoles, Perrin depolarization in solvents and energy-migration depolarization in doped films against the concentration; comparison with measured r':
        '荧光偏振各向异性：由吸收与发射跃迁偶极夹角得到 r₀，溶液中的 Perrin 去偏振，掺杂膜中能量迁移去偏振随浓度的变化；与实测 r 比较',
    'Förster radius between identical molecules / nm (from fret)': '同种分子之间的 Förster 半径 / nm (可由 fret 计算)',
    'Lippert–Mataga plot': 'Lippert–Mataga 图',
    'Solvatochromism and host polarity: absorption and emission peaks, Stokes shift and ΔE_ST in solvents or rigid hosts from the ground- and excited-state dipoles (reaction field in a spherical cavity); fit of a measured solvent series (Lippert–Mataga)':
        '溶剂化显色与主体极性：由基态与激发态偶极 (球形空腔反应场) 预测溶剂或刚性主体中的吸收、发射峰、Stokes 位移与 ΔE_ST；拟合实测溶剂系列 (Lippert–Mataga)',
    'Stokes shift / cm⁻¹': 'Stokes 位移 / cm⁻¹',
    'T1 dipole / D (|μ| or x,y,z), overrides --t1-mode': 'T1 偶极 / D (|μ| 或 x,y,z)，优先于 --t1-mode',
    'TD output at the S0 geometry (absorbing state)': 'S0 几何的 TD 输出 (吸收态)',
    'TD output at the S0 geometry: vertical absorption energy of S1': 'S0 几何的 TD 输出：S1 竖直吸收能',
    'TD output at the S1 geometry (emitting state S1)': 'S1 几何的 TD 输出 (发射态 S1)',
    'TD output at the S1 geometry: vertical emission energy (and T1)': 'S1 几何的 TD 输出：竖直发射能 (及 T1)',
    'angle between the two dipoles / degree instead of the outputs': '两个偶极的夹角 / 度，代替输出文件',
    'calculated (change)': '计算 (相对变化)',
    'cavity radius / Å (default from the molar volume)': '空腔半径 / Å (默认由摩尔体积估算)',
    'cavity radius a = {a:.2f} Å ({src})': '空腔半径 a = {a:.2f} Å ({src})',
    'comma list of solvents (viscosity from the built-in table) or name:eps:n:eta': '溶剂列表，逗号分隔 (黏度取内置表)，或 名称:ε:n:黏度',
    'comma list of solvents or name:eps:n (default: eight solvents from cyclohexane to acetonitrile)': '溶剂列表，逗号分隔，或 名称:ε:n (默认环己烷到乙腈 8 种)',
    'density for the cavity volume / g/cm³': '估算空腔体积用的密度 / g/cm³',
    'density for the molecular volume / g/cm³': '估算分子体积用的密度 / g/cm³',
    'dipole of T1: le = like the ground state (locally excited), ct = like S1 (charge transfer)': 'T1 的偶极：le = 同基态 (局域激发)，ct = 同 S1 (电荷转移)',
    'dipoles and energies': '偶极与能量',
    'excited state of the absorption (1 = S1, 2 = S2 …)': '吸收对应的激发态 (1 = S1，2 = S2 …)',
    'excited-state dipole / D (|μ| or x,y,z) instead of --s1': '激发态偶极 / D (|μ| 或 x,y,z)，代替 --s1',
    'excited-state output with the relaxed S1 density (TD optimization): dipole and geometry': 'S1 弛豫密度的激发态输出 (TD 优化)：偶极与几何',
    'film density / g/cm³ (PMMA 1.18)': '薄膜密度 / g/cm³ (PMMA 1.18)',
    'fluorescence lifetime / ns (prompt component)': '荧光寿命 / ns (瞬时成分)',
    'fraction of the orientational relaxation around the excited state (1 solution; < 1 for rigid films)': '激发态周围取向弛豫的比例 (溶液 1；刚性薄膜 < 1)',
    'gas-phase T1 energy / eV (for ΔE_ST)': '气相 T1 能量 / eV (用于 ΔE_ST)',
    'gas-phase vertical absorption energy / eV': '气相竖直吸收能 / eV',
    'gas-phase vertical emission energy / eV': '气相竖直发射能 / eV',
    'ground-state dipole / D (|μ| or x,y,z) instead of --s0': '基态偶极 / D (|μ| 或 x,y,z)，代替 --s0',
    'ground-state output (Gaussian / ORCA): dipole and geometry': '基态输出 (Gaussian / ORCA)：偶极与几何',
    'horizontal dipole ratio Θ of the film (default isotropic)': '薄膜水平偶极比例 Θ (默认各向同性)',
    'include the electronic polarization term ½(μ_e² − μ_g²)R(n²) (by default part of the constant gas → solution offset)':
        '计入电子极化项 ½(μ_e² − μ_g²)R(n²) (默认归入气相到溶液的常数偏移)',
    'measured anisotropies: CSV with sample, r [, wt_percent, viscosity_cP, tau_ns]': '实测各向异性：CSV，列 sample、r [, wt_percent, viscosity_cP, tau_ns]',
    'measured series: CSV with solvent, abs, pl (nm or eV) [, eps, n]': '实测系列：CSV，列 solvent、abs、pl (nm 或 eV) [, eps, n]',
    'media': '介质',
    'medium': '介质',
    'molar mass / g/mol (default from the geometry)': '摩尔质量 / g/mol (默认由几何计算)',
    'molecular volume / Å³ (default M/ρ)': '分子体积 / Å³ (默认 M/ρ)',
    'prefix of the outputs (default pl_aniso)': '输出文件前缀 (默认 pl_aniso)',
    'prefix of the outputs (default solvato)': '输出文件前缀 (默认 solvato)',
    'random walks per concentration': '每个浓度的随机行走次数',
    'rigid film hosts: zeonex, ps, pmma or name:eps:n': '刚性薄膜主体：zeonex、ps、pmma 或 名称:ε:n',
    'solution and film': '溶液与薄膜',
    'transition dipoles': '跃迁偶极',
    'weight fractions of the film series / wt%%, comma list': '薄膜浓度系列 / wt%%，逗号分隔',
    '|Δμ| = {d:.2f} D; Lippert–Mataga slope 2|Δμ|²/a³ = {s:.0f} cm⁻¹ per unit Δf': '|Δμ| = {d:.2f} D；Lippert–Mataga 斜率 2|Δμ|²/a³ = {s:.0f} cm⁻¹ (每单位 Δf)',
    'β (absorbing vs emitting transition dipole) = {b:.1f}°, r₀ = {r:.3f}': 'β (吸收与发射跃迁偶极夹角) = {b:.1f}°，r₀ = {r:.3f}',
    'given': '输入值',
    'absorption peak': '吸收峰',
    'emission peak': '发射峰',
})

ZH_EN_V2.update({
    '溶剂效应与偏振荧光': 'Solvent effects and polarized fluorescence',
    '溶剂化显色与主体极性 (ΔE_ST 随极性)': 'Solvatochromism and host polarity (ΔE_ST vs polarity)',
    '荧光偏振各向异性 (r₀、溶液、浓度系列)': 'Fluorescence anisotropy (r₀, solution, concentration series)',
    '溶剂化显色与主体极性：由基态、激发态偶极预测各溶剂 / 聚合物主体中的吸收、发射峰与 Stokes 位移，CT 型 S1 与 LE 型 T1 位移不同 → ΔE_ST 随极性变化；实测溶剂系列按 Lippert–Mataga 拟合 Δμ 并与计算比较':
        'Solvatochromism and host polarity: absorption and emission peaks and Stokes shift in solvents / polymer hosts from the ground- and excited-state dipoles; a CT S1 and an LE T1 shift differently → ΔE_ST changes with polarity; a measured solvent series gives Δμ (Lippert–Mataga) for comparison',
    '荧光偏振各向异性：吸收与发射跃迁偶极夹角给出 r₀，溶液中按 Perrin 方程随黏度变化，掺杂膜中按同分子能量迁移随浓度去偏振；实测 r 反推夹角与 Förster 半径':
        'Fluorescence anisotropy: r₀ from the angle between the absorbing and emitting transition dipoles, Perrin dependence on viscosity in solution, depolarization by energy migration in doped films against concentration; measured r gives the angle and the Förster radius',
    '基态输出 (Gaussian / ORCA)：读取偶极与几何': 'ground-state output (Gaussian / ORCA): dipole and geometry',
    'S1 优化输出 (激发态弛豫密度)：读取激发态偶极；与基态几何叠合后转到同一坐标系': 'S1 optimization output (relaxed excited-state density): excited-state dipole, rotated into the ground-state frame',
    'S0 几何的 TD 输出：气相竖直吸收能 (不给时只输出相对位移)': 'TD output at the S0 geometry: gas-phase vertical absorption (without it only relative shifts are given)',
    'S1 几何的 TD 输出：气相竖直发射能，含三重态时同时读 T1': 'TD output at the S1 geometry: gas-phase vertical emission, and T1 when triplets are present',
    '基态偶极 / D：一个数或 x,y,z (代替 --s0)': 'ground-state dipole / D: one number or x,y,z (instead of --s0)',
    '激发态偶极 / D：一个数或 x,y,z (代替 --s1)': 'excited-state dipole / D: one number or x,y,z (instead of --s1)',
    'T1 的偶极：le = 局域激发 (同基态)，ct = 电荷转移 (同 S1)；用于 ΔE_ST 随极性的变化': 'dipole of T1: le = locally excited (as the ground state), ct = charge transfer (as S1); for ΔE_ST against polarity',
    '溶剂列表，逗号分隔 (内置常用溶剂)，或 名称:ε:n；默认环己烷到乙腈 8 种': 'comma list of solvents (common solvents built in) or name:ε:n; default eight from cyclohexane to acetonitrile',
    '固体主体：zeonex、ps、pmma，或 名称:ε:n': 'solid hosts: zeonex, ps, pmma or name:ε:n',
    '激发态周围取向弛豫的比例：溶液 1，刚性薄膜可小于 1': 'fraction of the orientational relaxation around the excited state: 1 in solution, below 1 in rigid films',
    '空腔半径 / Å；默认按摩尔体积 (密度 1 g/cm³) 估算': 'cavity radius / Å; default from the molar volume (density 1 g/cm³)',
    '实测溶剂系列：列 solvent、abs、pl (nm 或 eV)，可加 eps、n；拟合 Δμ 并比较': 'measured solvent series: columns solvent, abs, pl (nm or eV), optional eps, n; Δμ fitted and compared',
    'S0 几何的 TD 输出：吸收跃迁偶极 (与 --abs-state 对应的激发态)': 'TD output at the S0 geometry: absorbing transition dipole (state of --abs-state)',
    'S1 几何的 TD 输出：发射跃迁偶极；两个结构按重原子叠合': 'TD output at the S1 geometry: emitting transition dipole; the two structures are superposed on the heavy atoms',
    '激发到第几个激发态 (1 = S1；激发 S2 带时 r₀ 会变小甚至为负)': 'excited state of the absorption (1 = S1; exciting the S2 band lowers r₀, even below zero)',
    '直接给吸收与发射偶极夹角 / 度，代替两个输出': 'angle between absorbing and emitting dipole / degree, instead of the two outputs',
    '荧光寿命 / ns (瞬时成分)：溶液中按 Perrin 方程计算 r': 'fluorescence lifetime / ns (prompt part): r in solution from the Perrin equation',
    '溶剂列表 (黏度取内置表)，或 名称:ε:n:黏度': 'comma list of solvents (viscosity from the built-in table) or name:ε:n:viscosity',
    '掺杂膜浓度系列 / wt%，逗号分隔': 'concentration series of the doped film / wt%, comma list',
    '同种分子之间的 Förster 半径 / nm (可由 fret 计算)': 'Förster radius between identical molecules / nm (from fret)',
    '薄膜水平偶极比例 Θ (默认各向同性)': 'horizontal dipole ratio Θ of the film (default isotropic)',
    '实测各向异性：列 sample、r，可加 wt_percent、viscosity_cP、tau_ns': 'measured anisotropy: columns sample, r, optional wt_percent, viscosity_cP, tau_ns',
    '表格': 'table',
    '溶剂 / 主体': 'solvent / host',
    '吸收 / nm': 'absorption / nm',
    '发射 / nm': 'emission / nm',
    '溶剂与主体中的峰位': 'Peaks in solvents and hosts',
    'ΔE_ST 随极性：': 'ΔE_ST against polarity: ',
    'Δμ：计算 ': 'Δμ: calculated ',
    ' D，实测溶剂系列拟合 ': ' D, fitted to the measured solvent series ',
    ' D (比值 ': ' D (ratio ',
    '；两者一致': '; they agree',
    '；偏差超过 20%，见输出中的建议': '; deviation above 20 %, see the advice in the output',
    ' D，Lippert–Mataga 斜率 ': ' D, Lippert–Mataga slope ',
    '样品': 'sample',
    'r (计算)': 'r (calc)',
    '说明': 'note',
    '荧光偏振各向异性': 'Fluorescence anisotropy',
    'r₀ < 0：吸收与发射不是同一个激发态 (激发到 S2 或更高的谱带)': 'r₀ < 0: absorption and emission are not the same excited state (S2 or a higher band excited)',
    '基本各向异性 r₀ = ': 'fundamental anisotropy r₀ = ',
    '由实测浓度系列拟合的同分子 Förster 半径 R₀ = ': 'homo-transfer Förster radius fitted to the measured concentration series R₀ = ',
})


# ---------------------------------------------------------------------------------------------- v2.6 cif-substitute
EN_ZH_V2.update({
    'Isostructural substitution: replace side groups of a measured crystal by new groups (alkyl, branched alkyl, phenyl, cyclohexyl, phenylalkyl … or an xyz fragment), conformer search and relaxation of the groups, the molecule and the cell with a van der Waals force field, baseline correction from the parent; structures of not-yet-made molecules of a series for transfer integrals and mobility':
        '同构替换：把实测晶体中的侧基换成新基团 (烷基、支化烷基、苯基、环己基、苯烷基… 或 xyz 片段)，用范德华力场搜索基团构象并弛豫基团、分子与晶胞，再用母体晶体做基线校正；得到同系列未合成分子的晶体结构，用于转移积分与迁移率',
    'CIF of the measured parent crystal': '实测母体晶体的 CIF',
    'reference molecule (from 1); its symmetry copies are changed the same way': '参考分子序号 (从 1 开始)；与它对称等价的分子同样替换',
    'list the atoms and side groups that can be cut, then stop': '列出可切断的侧基与原子编号后退出',
    'list the group names, then stop': '列出基团名称后退出',
    'bonds A-B to cut (atom numbers of the reference molecule, from --list; comma list), or auto = side groups on the largest ring system':
        '要切断的键 A-B (参考分子中的原子编号，见 --list；逗号分隔)，或 auto = 最大稠环体系上的侧基',
    'new group(s), comma list: Cn, sec:a,b, br:a,b, tBu, Ph, PhCn, Cy6, ChxCn, 4-Hep, 2EH … or a .xyz fragment with a dummy atom X; one structure per group':
        '新基团，逗号分隔：Cn、sec:a,b、br:a,b、tBu、Ph、PhCn、Cy6、ChxCn、4-Hep、2EH… 或含哑原子 X 的 .xyz 片段；每个基团给出一个结构',
    'output folder (default <cif>_subst)': '输出文件夹 (默认 <cif>_subst)',
    'stem of the output files (default: CIF name)': '输出文件名前缀 (默认用 CIF 文件名)',
    'random conformers of the group tried (plus a 30° grid)': '尝试的随机基团构象数 (另加 30° 网格)',
    'best seeds relaxed in the fixed cell': '在固定晶胞中弛豫的最佳初始构象数',
    'conformers relaxed with the cell; alternatives within 1 kcal/mol are written too': '带晶胞一起弛豫的构象数；能量在 1 kcal/mol 以内的备选结构也写出',
    'steps per relaxation': '每次弛豫的最大步数',
    'keep the parent cell (only the groups and the molecule move)': '保持母体晶胞 (只移动基团与分子)',
    'relax only the cell lengths': '只弛豫晶胞边长',
    'do not remove the force-field cell error found on the parent': '不扣除母体晶体上的力场晶胞误差',
    '{n} molecule(s) in the cell, reference molecule {r}: {f} ({a} atoms)': '晶胞内 {n} 个分子，参考分子 {r}：{f} ({a} 个原子)',
    '\nside groups that can be cut (A–B: A stays, B and everything beyond it are replaced):': '\n可切断的侧基 (A–B：A 保留，B 及其以外的原子全部替换)：',
    '  {a:>4d}-{b:<4d} {ea}–{eb}  removed {f:<12s} {h:3d} heavy atoms{core}': '  {a:>4d}-{b:<4d} {ea}–{eb}  去掉 {f:<12s} {h:3d} 个重原子{core}',
    '  (on the largest ring system)': '  (位于最大稠环体系上)',
    '  --cut auto takes: {c}': '  --cut auto 选取：{c}',
    '  none found (no acyclic bond with a smaller side)': '  未找到 (没有可切断的非环键)',
    '  hydrogen positions ({n}; --cut A-H puts the new group there): {c}': '  氢原子位置 ({n} 个；--cut A-H 在该处接上新基团)：{c}',
    'groups for --group:': '--group 可用的基团：',
    '\nsummary: {j}, {c}': '\n汇总：{j}，{c}',
    '\n{g:<12s} {f:<12s} {v:>8s} {d:>8s} {e:>10s} {q:>7s}  {c}': '\n{g:<12s} {f:<12s} {v:>8s} {d:>8s} {e:>10s} {q:>7s}  {c}',
    '\nnext: the structure keeps the packing of the parent (assumption). Transfer integrals and mobility as for a measured crystal, e.g.\n  crystal {cif} --outdir dimers_{g}\nCompare with the parent computed the same way; treat groups with confidence \'low\' as qualitative.':
        '\n下一步：该结构沿用母体的堆积方式 (假设)。转移积分与迁移率按实测晶体同样计算，例如\n  crystal {cif} --outdir dimers_{g}\n与用同样方法计算的母体比较；可信度为“低”的基团只作定性参考。',
    'give --group (or --list to see the side groups, --groups for the group names)': '请给出 --group (用 --list 查看侧基，--groups 查看基团名称)',
    'molecule on a symmetry element: {n} equivalent side group(s) replaced by symmetry': '分子位于对称元素上：{n} 个等价侧基按对称性同时替换',
    'rigid-body motion frozen (molecule on a symmetry element)': '分子刚体运动已冻结 (分子位于对称元素上)',
    "{n} molecule(s) not equivalent to the reference (Z' > 1) are kept unchanged": "{n} 个与参考分子不等价的分子 (Z' > 1) 保持不变",
    '  seed {i}/{n}: {e0:12.2f} → {e1:10.2f} kcal/mol (group torsions)': '  初始构象 {i}/{n}：{e0:12.2f} → {e1:10.2f} kcal/mol (基团二面角)',
    '  candidate {i}: {e0:10.2f} → {e1:10.2f} kcal/mol (cell + rigid body, {k} steps)': '  候选 {i}：{e0:10.2f} → {e1:10.2f} kcal/mol (晶胞 + 刚体，{k} 步)',
    'X–H bonds set to neutron lengths for {n} hydrogen(s) (C–H 1.083 Å)': '{n} 个氢原子的 X–H 键长已校正为中子衍射值 (C–H 1.083 Å)',
    'parent with the force field: E_latt {e0:.2f} → {e1:.2f} kcal/mol, cell volume {dv:+.1f} % (removed from the new cells)':
        '母体晶体力场弛豫：E_latt {e0:.2f} → {e1:.2f} kcal/mol，晶胞体积 {dv:+.1f} % (已从新晶胞中扣除)',
    '  [note] {s}': '  [注意] {s}',
    '{g}: {n} side group(s) → {g}, {t} torsion(s) per group, {a} atoms per molecule ({f})': '{g}：{n} 个侧基 → {g}，每个基团 {t} 个二面角，每个分子 {a} 个原子 ({f})',
    '  → {cif}: ΔV {dv:+.1f} % (additive estimate {dx:+.1f} %), density {rho:.3f} g/cm³, E_latt {e:.1f} kcal/mol, shortest contact {c}, confidence {q}':
        '  → {cif}：ΔV {dv:+.1f} % (相对加和估计 {dx:+.1f} %)，密度 {rho:.3f} g/cm³，E_latt {e:.1f} kcal/mol，最短接触 {c}，可信度 {q}',
    '    [check] {m}': '    [检查] {m}',
    'volume per molecule differs by {v:+.0f} % from the additive estimate': '每个分子的体积与加和估计相差 {v:+.0f} %',
    'a cell length changes by {v:.0f} % (packing probably different)': '晶胞边长变化 {v:.0f} % (堆积方式可能改变)',
    'short contact {c} (ratio {q:.2f})': '分子间接触过近 {c} (比值 {q:.2f})',
    'crowded inside the molecule: {c} (ratio {q:.2f}); the parent skeleton is kept rigid, a full optimization of the molecule is advised':
        '分子内过于拥挤：{c} (比值 {q:.2f})；母体骨架保持刚性，建议对分子做完整优化',
    'new group has {v:.1f}× the heavy atoms of the removed group': '新基团的重原子数是原基团的 {v:.1f} 倍',
    "{n} molecule(s) of the cell (Z' > 1) keep the old group: run again with --ref on them": "晶胞中 {n} 个分子 (Z' > 1) 仍是原基团：请用 --ref 指定它们再替换一次",
    'second conformer within {v:.2f} kcal/mol: compare both structures': '第二个构象能量只高 {v:.2f} kcal/mol：两个结构都应比较',
})
ZH_EN_V2.update({
    '同构替换：同系列新分子的晶体结构': 'Isostructural substitution: crystal structures of new members of a series',
    '同构替换：把实测晶体中的侧基换成新基团 (烷基、支化烷基、苯基、环己基、苯烷基… 或自备 xyz 片段)，对称等价位置同时替换，搜索基团构象并弛豫分子与晶胞，用母体晶体校正力场的晶胞误差；给出同系列未合成分子的晶体结构与可信度检查，接着即可算转移积分与迁移率':
        'Isostructural substitution: side groups of a measured crystal replaced by new groups (alkyl, branched alkyl, phenyl, cyclohexyl, phenylalkyl … or your own xyz fragment), symmetry-equivalent positions replaced together, group conformers searched and molecule and cell relaxed, force-field cell error removed with the parent crystal; crystal structures and confidence checks for not-yet-made members of a series, ready for transfer integrals and mobility',
    '实测母体晶体的 CIF (同系列中结构最接近的分子)': 'CIF of the measured parent crystal (the closest member of the series)',
    '要替换的键 A-B (A 保留，B 及其以外全部换掉；原子编号先用 --list 查看)；auto = 最大稠环上的侧基': 'bond A-B to replace (A stays, B and everything beyond it go; see atom numbers with --list); auto = side groups on the largest ring system',
    '新基团，逗号分隔可一次算一个系列：C8、sec:3,3、2EH、Ph、PhC2、Cy6、ChxC2、tBu… 或 xyz 片段 (哑原子 X 标出连接位置)': 'new groups, a comma list gives a whole series: C8, sec:3,3, 2EH, Ph, PhC2, Cy6, ChxC2, tBu … or an xyz fragment (dummy atom X marks the attachment)',
    '参考分子序号；与它对称等价的分子同时替换': 'reference molecule; molecules equivalent to it by symmetry are replaced too',
    '只列出可替换的侧基、氢位置与基团名称，不计算': 'only list the replaceable side groups, hydrogen positions and group names',
    '尝试的随机基团构象数 (另加 30° 网格)；长链可加大': 'random group conformers tried (plus a 30° grid); more for long chains',
    '带晶胞一起弛豫的构象数；能量相差 1 kcal/mol 以内的也写出结构': 'conformers relaxed with the cell; structures within 1 kcal/mol are written too',
    '保持母体晶胞，只让基团与分子移动 (取代基很小时可用)': 'keep the parent cell, only groups and molecule move (for small substituents)',
    '基团': 'group',
    '分子式': 'formula',
    '密度 / g cm⁻³': 'density / g cm⁻³',
    '最短接触': 'shortest contact',
    '可信度': 'confidence',
    '同构替换得到的晶体结构': 'Crystal structures from isostructural substitution',
    '可信度低 (堆积可能改变，结果只作定性参考)：': 'low confidence (packing may change, use only qualitatively): ',
    '全部结构通过同构检查，可直接用于转移积分与迁移率计算': 'all structures pass the isostructural checks and can go straight to transfer integrals and mobility',
    '母体晶体的力场晶胞误差 ': 'force-field cell error on the parent crystal ',
    ' % 已从新结构中扣除': ' % removed from the new structures',
})

EN_ZH_V2.update({
    ' is in a ring and cannot be cut': ' 在环上，不能切断',
    ' lies on the removed side': ' 位于被去掉的一侧',
    ': the fragment needs exactly one dummy atom X at the position of the parent atom': '：片段中需要恰好一个哑原子 X，放在母体连接原子的位置',
    'no conformer could be evaluated': '没有可计算的构象',
    'no force-field parameters for ': '缺少力场参数：',
    'no side group found on the largest ring system; give --cut A-B': '最大稠环体系上没有找到侧基；请用 --cut A-B 指定',
    # v2.5 photosolv messages
    "': give name:eps:n (known: ": "'：请写成 名称:ε:n (内置：",
    "unknown solvent or host '": "未知溶剂或主体 '",
    ': at least two solvents are needed': '：至少需要两种溶剂',
    ': needs the columns solvent and pl (abs optional; nm, or eV if < 10)': '：需要 solvent 与 pl 两列 (abs 可选；单位 nm，数值 < 10 时按 eV)',
    ': no dipole moment found': '：未找到偶极矩',
    'cavity radius: give --radius (Å) or --mass (g/mol), or outputs with a geometry': '空腔半径：请给出 --radius (Å) 或 --mass (g/mol)，或带几何结构的输出',
    'film series needs --mass (g/mol) or a TD output with the geometry': '薄膜系列需要 --mass (g/mol) 或带几何结构的 TD 输出',
    'film series: give --r0-homo (Förster radius between identical molecules / nm; fret)': '薄膜系列：请给出 --r0-homo (同种分子间的 Förster 半径 / nm；可由 fret 计算)',
    'give --abs-log and --em-log (TD outputs at the S0 and S1 geometries) or --beta': '请给出 --abs-log 与 --em-log (S0、S1 几何的 TD 输出) 或 --beta',
    'ground- and excited-state dipoles are needed: --s0/--s1 outputs or --mu-g/--mu-e': '需要基态与激发态偶极：--s0/--s1 输出或 --mu-g/--mu-e',
    'solution anisotropy needs the molecular volume: --volume (Å³) or --mass': '溶液各向异性需要分子体积：--volume (Å³) 或 --mass',
    'the two outputs do not hold the same atoms in the same order: cannot superpose them': '两个输出的原子或顺序不一致，无法叠合',
})
# confidence words of cif-substitute (single characters: kept out of the fragment tables)
CONF_ZH = {"high": "高", "medium": "中等", "low": "低"}


# ---------------------------------------------------------------------------------------------- v2.7 ml-calib
EN_ZH_V2.update({
    'Calibrate computed mobilities against measured ones (Δ-learning on log μ: offset, linear, ridge on descriptors, Gaussian process), judged by leave-one-out cross-validation, with jackknife+ prediction intervals for new materials; regime-weighted consensus of TLT and hopping results as the physics baseline':
        '计算迁移率对实测值的校准 (log μ 上的 Δ-学习：常数偏移、线性、描述符岭回归、高斯过程)，用留一交叉验证评分，新材料给出 jackknife+ 预测区间；物理基线可用瞬态局域化与跳跃结果按输运区间加权的共识值',
    'CSV: name, mu_exp (empty for materials to predict), mu_calc or mu_tlt + mu_hop (+ p_tlt or j_over_lambda), optional mu_exp_sd and descriptor columns (J, sigma_J, lambda …)':
        'CSV：name、mu_exp (待预测的材料留空)、mu_calc 或 mu_tlt + mu_hop (+ p_tlt 或 j_over_lambda)，可加 mu_exp_sd 与描述符列 (J、sigma_J、lambda …)',
    'physics baseline: auto = mu_calc, else the TLT/hopping consensus, else the one given': '物理基线：auto = 优先 mu_calc，其次瞬态局域化/跳跃共识，再其次已有的一项',
    'descriptor columns for ridge / gp (comma list; default: every numeric column that is not reserved)': '岭回归 / 高斯过程使用的描述符列 (逗号分隔；默认用全部非保留的数值列)',
    'models to compare (default raw,scale,linear,ridge,gp; those with too few data are skipped)': '要比较的模型 (默认全部五种：不校正、常数偏移、线性、岭回归、高斯过程；数据太少的模型自动跳过)',
    'nominal coverage of the prediction intervals': '预测区间的名义覆盖率',
    'saved model (JSON of an earlier run) applied to the table': '把以前保存的模型 (ml-calib 的 JSON) 用于该表格',
    'prefix of the outputs (default <table>_mlcalib)': '输出文件前缀 (默认 <表格名>_mlcalib)',
    '\nleave-one-out cross-validation ({n} materials; errors in log10 μ):': '\n留一交叉验证 ({n} 个材料；误差为 log10 μ)：',
    '  {m:<7s} {mae:>6s} {rmse:>6s} {rho:>8s} {w2:>5s} {w3:>5s} {w10:>6s} {cov:>9s}': '  {m:<7s} {mae:>6s} {rmse:>6s} {rho:>8s} {w2:>5s} {w3:>5s} {w10:>6s} {cov:>9s}',
    '\nselected: {m} — {f}': '\n选用：{m} — {f}',
    '  error factor (10^MAE): {a:.2f} → {b:.2f}; within ×3: {c:.0%} → {d:.0%}': '  误差倍数 (10^MAE)：{a:.2f} → {b:.2f}；×3 以内：{c:.0%} → {d:.0%}',
    '  largest leave-one-out errors: {s}': '  留一误差最大的材料：{s}',
    '  GP {p:.0%} intervals hold {c:.0%} of the left-out materials': '  高斯过程 {p:.0%} 区间覆盖了 {c:.0%} 的留出材料',
    '\npredictions ({p:.0%} jackknife+ intervals):': '\n预测 ({p:.0%} jackknife+ 区间)：',
    '  {n:<18s} physics {a:9.3g}  →  {b:9.3g}   [{lo}, {hi}] cm²/Vs': '  {n:<18s} 物理模型 {a:9.3g}  →  {b:9.3g}   [{lo}, {hi}] cm²/Vs',
    '\noutputs: {j}, {c}, {p}': '\n输出：{j}，{c}，{p}',
    'model {k} applied ({b}); interval ±{q:.2f} in log10 (factor {f:.2f}):': '已应用模型 {k} ({b})；区间 log10 ±{q:.2f} (倍数 {f:.2f})：',
    '  → the uncorrected physics model is already the best: no systematic error the data can remove; check the outliers instead':
        '  → 不校正的物理模型已经最好：数据中没有可去掉的系统误差，请检查误差最大的材料',
    '  → fewer than 10 materials: keep to scale / linear and report the LOO numbers, not the training fit':
        '  → 不到 10 个材料：只用常数偏移 / 线性模型，论文中报告留一交叉验证的结果而不是训练拟合',
    'only {n} materials with a measured mobility: models with more parameters than data are skipped': '只有 {n} 个材料有实测迁移率：参数多于数据的模型已跳过',
    'no descriptor columns: ridge and gp use log μ_phys only': '没有描述符列：岭回归与高斯过程只用 log μ_phys',
    'physics baseline: {b}': '物理基线：{b}',
    'need at least two materials with both a measured and a computed mobility': '至少需要两个同时有实测和计算迁移率的材料',
    'descriptor column(s) not in the table: ': '表格中没有这些描述符列：',
    ': empty table': '：表格为空',
    'measured μ / cm² V⁻¹ s⁻¹': '实测 μ / cm² V⁻¹ s⁻¹',
    'predicted μ / cm² V⁻¹ s⁻¹': '预测 μ / cm² V⁻¹ s⁻¹',
    'physics model': '物理模型',
})
ZH_EN_V2.update({
    '机器学习校准：计算迁移率对实验 (交叉验证与预测区间)': 'Machine-learning calibration: computed against measured mobility (cross-validation and prediction intervals)',
    '机器学习校准：把计算迁移率与实测值对比，依次比较不校正、常数偏移、线性、岭回归 (描述符) 与高斯过程，全部用留一交叉验证评分并自动选最简单的可靠模型；新分子给出 jackknife+ 预测区间并检验覆盖率；跳跃与瞬态局域化结果按输运区间概率加权为共识迁移率':
        'Machine-learning calibration: computed mobilities compared with measured ones without correction, with a constant offset, linear, ridge regression on descriptors and a Gaussian process, all scored by leave-one-out cross-validation, the simplest reliable model chosen automatically; jackknife+ prediction intervals for new molecules with a coverage check; hopping and transient-localization results weighted by the regime probability into a consensus mobility',
    'CSV：name、mu_exp (待预测的留空)、mu_calc，或 mu_tlt + mu_hop + p_tlt / j_over_lambda；可加 mu_exp_sd 与描述符列': 'CSV: name, mu_exp (empty to predict), mu_calc, or mu_tlt + mu_hop + p_tlt / j_over_lambda; optional mu_exp_sd and descriptor columns',
    '物理基线：auto 优先 mu_calc，没有时用跳跃与瞬态局域化的区间加权共识': 'physics baseline: auto takes mu_calc, otherwise the regime-weighted consensus of hopping and transient localization',
    '岭回归 / 高斯过程用的描述符列，逗号分隔；默认用全部数值列': 'descriptor columns for ridge / Gaussian process, comma list; default all numeric columns',
    '要比较的模型；数据太少时自动跳过参数多的模型': 'models to compare; models with many parameters are skipped when data are few',
    '预测区间的名义覆盖率 (默认 0.8)': 'nominal coverage of the prediction intervals (default 0.8)',
    '以前保存的 ml-calib JSON：直接用于新表格的预测': 'saved ml-calib JSON: applied directly to a new table',
    '模型': 'model',
    '×3 以内': 'within ×3',
    '区间覆盖': 'interval coverage',
    '留一交叉验证': 'Leave-one-out cross-validation',
    ' 个实测值：结论以留一交叉验证为准，模型只用常数偏移或线性': ' measured values: rely on the leave-one-out numbers, use only offset or linear models',
    '不校正的物理模型已经最好：数据中没有可以去掉的系统误差，请检查误差最大的材料': 'the uncorrected physics model is already the best: no systematic error to remove, check the materials with the largest errors',
    '选用 ': 'selected ',
    '只有 ': 'only ',
    '：误差倍数 ': ': error factor ',
    '，×3 以内 ': ', within ×3 ',
})

# ---------------------------------------------------------------- v2.8 crystal-bench
EN_ZH_V2.update({
    'built-in measured mobilities ({n} rows; level A = read in the paper, B = quoted or best device):':
        '内置实测迁移率 ({n} 行；A 级 = 原文读取，B 级 = 转引或最佳器件值)：',
    '  {name:<16s} {car:<8s} {mu:>7s} {sd:>6s} {kind:<5s} {lev:<4s} {role:<10s} {src}': '  {name:<16s} {car:<8s} {mu:>7s} {sd:>6s} {kind:<5s} {lev:<4s} {role:<10s} {src}',
    'download checklist written: {p} (save each structure as <name>.cif in one folder)':
        '已写出结构下载清单：{p} (每个结构存为 <名称>.cif，放在同一个文件夹)',
    '{d}: no CIF files': '{d}：没有 CIF 文件',
    '  {f}: not in the reference set (computed and listed as a prediction; add it with --exp)':
        '  {f}：不在参考集中 (照常计算并列为预测；可用 --exp 补充实测值)',
    '  {name:<16s} {car:<8s} plane {pl}  σ/J {sig} ({how})  TLT {tlt:>8s}  hop {hop:>8s}  2J/λ {r:>5s}  exp {exp:>7s}':
        '  {name:<16s} {car:<8s} 平面 {pl}  σ/J {sig} ({how})  TLT {tlt:>8s}  跳跃 {hop:>8s}  2J/λ {r:>5s}  实测 {exp:>7s}',
    '      [warning] {w}': '      [警告] {w}',
    '  {f}: failed — {e}': '  {f}：失败 — {e}',
    '  note: no reorganization energy for {n}: hopping branch skipped (give --lambda-dir, --lambda-table or --lam)':
        '  提示：{n} 没有重组能，跳过跳跃模型 (给出 --lambda-dir、--lambda-table 或 --lam)',
    '\nagreement with experiment, {role} ({n} values; log10 errors):': '\n与实测的符合程度，{role} ({n} 个值；log10 误差)：',
    'core set': '校准集',
    'cross-check (earlier papers)': '交叉验证 (以前论文中的晶体)',
    ', cross-check crystals included': '，含交叉验证晶体',
    'also calibrate on the cross-check crystals of earlier papers': '校准时也使用以前论文中的交叉验证晶体',
    '  {k:<10s} n={n:<3d} error factor {f:6.2f}  bias {b:+.2f}  within ×3 {w:4.0%}':
        '  {k:<10s} n={n:<3d} 误差倍数 {f:6.2f}  偏差 {b:+.2f}  ×3 以内 {w:4.0%}',
    '\nml-calib on {n} calibration values (core set, level A averages and ranges{x}):': '\n用 {n} 个校准值做机器学习校准 (校准集，A 级平均值与范围{x})：',
    '\nonly {n} calibration value(s): ml-calib needs at least 2 (add structures or --include-b / --include-max)':
        '\n只有 {n} 个校准值：机器学习校准至少需要 2 个 (补充结构，或加 --include-b / --include-max)',
    '\noutputs: {a}, {b}': '\n输出：{a}，{b}',
    ', level B included': '，含 B 级',
    ', best-device values included': '，含最佳器件值',
    'σ_J/J = 0.3 assumed (no ADP)': '无原子位移参数，取 σ_J/J = 0.3',
    'no anisotropic displacement parameters (_atom_site_aniso_U_11 …) in the CIF': 'CIF 中没有各向异性原子位移参数 (_atom_site_aniso_U_11 …)',
    "Molecular-crystal mobility benchmark: a folder of CIF files → built-in EHT couplings, dynamic disorder from the measured displacement parameters, transient-localization and hopping mobilities → table against the built-in measured values → ml-calib":
        '分子晶体迁移率基准：CIF 文件夹 → 软件内 EHT 转移积分、由实测原子位移参数得到的动态无序、瞬态局域化与跳跃迁移率 → 与内置实测值对比的表格 → 机器学习校准',
    'folder with one <name>.cif per crystal (names as in --list)': '每个晶体一个 <名称>.cif 的文件夹 (名称同 --list)',
    'print the built-in measured values with sources': '列出内置实测值及来源',
    'with --list: write the structure download checklist (CSV)': '与 --list 一起用：写出结构下载清单 (CSV)',
    'own measured values (CSV: name, carrier, mu_exp, mu_exp_sd, kind, direction, method, T_K, source, level) replacing or adding to the built-in ones':
        '自己的实测值 (CSV：name、carrier、mu_exp、mu_exp_sd、kind、direction、method、T_K、source、level)，覆盖或补充内置值',
    'auto = the carriers measured in the reference set': 'auto = 参考集中有实测值的载流子',
    'folder of <name>_lambda.json from the reorganization-energy step': '重组能步骤写出的 <名称>_lambda.json 所在文件夹',
    'CSV name, lambda_hole, lambda_electron (eV)': 'CSV：name、lambda_hole、lambda_electron (eV)',
    'one reorganization energy (eV) for crystals without one': '没有重组能的晶体统一使用的值 (eV)',
    "transport plane per crystal, e.g. 'naphthalene=ab,rubrene=bc' (default: the plane with the strongest projected couplings)":
        "每个晶体的输运平面，如 'naphthalene=ab,rubrene=bc' (默认：投影耦合最强的平面)",
    'temperature (K)': '温度 (K)',
    'neighbour search cutoff (Å)': '近邻搜索截断 (Å)',
    'scale of the built-in EHT couplings (default bench)': '软件内 EHT 转移积分的缩放 (默认 bench)',
    'one σ_J/|J| for all crystals instead of the ADP value': '所有晶体统一使用的 σ_J/|J|，代替原子位移参数得到的值',
    'do not use displacement parameters (σ_J/J = 0.3)': '不用原子位移参数 (σ_J/J = 0.3)',
    'ħ/τ of the transient-localization model (meV)': '瞬态局域化模型的 ħ/τ (meV)',
    'disorder realizations per TLT run': '每次瞬态局域化计算的无序样本数',
    'also calibrate on level-B values': '校准时也使用 B 级实测值',
    'also calibrate on best-device values (×1.8 spread)': '校准时也使用最佳器件值 (按 ×1.8 离散)',
    'only the table, no ml-calib step': '只写表格，不做机器学习校准',
    'prefix of the outputs (default crystal_bench)': '输出文件前缀 (默认 crystal_bench)',
    ': no coupled neighbours within ': '：在此距离内没有有耦合的近邻：',
})
ZH_EN_V2.update({
    '分子晶体迁移率基准：CIF 文件夹 → 计算对实验 → 机器学习校准': 'Molecular-crystal mobility benchmark: CIF folder → computed against measured → machine-learning calibration',
    '分子晶体迁移率基准：把一组 CIF 放进一个文件夹即可批量计算 (软件内转移积分、由实测原子位移参数得到的动态无序、瞬态局域化与跳跃迁移率、2J/λ)，自动对上内置的实测迁移率 (附文献、方法与可信等级)，给出误差统计并接着做机器学习校准；--list 列出实测值与结构下载清单':
        'Molecular-crystal mobility benchmark: put a set of CIF files in one folder and compute them in one go (built-in couplings, dynamic disorder from the measured displacement parameters, transient-localization and hopping mobilities, 2J/λ), matched automatically with the built-in measured mobilities (with source, method and check level), with error statistics and a machine-learning calibration; --list prints the measured values and the structure download checklist',
    '每个晶体一个 <名称>.cif，名称与 --list 中一致 (大小写、连字符不计)': 'one <name>.cif per crystal, names as in --list (case and hyphens ignored)',
    '列出内置实测迁移率、来源与可信等级；加 --checklist 写出结构下载清单': 'print the built-in measured mobilities, sources and check levels; with --checklist write the structure download checklist',
    'auto 只算参考表中有实测值的载流子；both 两种都算': 'auto computes only the carriers measured in the reference set; both computes both',
    '重组能步骤写出的 <名称>_lambda.json 所在文件夹；没有 λ 时只算瞬态局域化': 'folder of <name>_lambda.json from the reorganization-energy step; without λ only transient localization is computed',
    '没有 λ 文件的晶体统一使用的重组能 (eV)': 'reorganization energy (eV) for crystals without a λ file',
    '指定输运平面，如 naphthalene=ab；默认自动选耦合最强的平面': 'transport plane, e.g. naphthalene=ab; default: the plane with the strongest couplings',
    '自己的实测值表 (name、carrier、mu_exp、mu_exp_sd …)，覆盖或补充内置值': 'own measured values (name, carrier, mu_exp, mu_exp_sd …) replacing or adding to the built-in ones',
    '校准时也使用 B 级 (转引) 实测值': 'also calibrate on level-B (quoted) values',
    '校准时也使用最佳器件值 (按 ×1.8 的离散处理)': 'also calibrate on best-device values (treated with a ×1.8 spread)',
    '晶体': 'crystal',
    '载流子': 'carrier',
    '平面': 'plane',
    '跳跃': 'hopping',
    '实测': 'measured',
    '等级': 'level',
    '计算与实测迁移率 (cm²/Vs)': 'Computed and measured mobilities (cm²/Vs)',
    '与实测最接近：': 'closest to experiment: ',
    '，误差倍数 ': ', error factor ',
    ' (共 ': ' (',
    ' 个实测值)': ' measured values)',
    '可用于校准的实测值不足 2 个：补充晶体结构，或勾选 --include-b / --include-max': 'fewer than 2 values usable for calibration: add crystal structures or tick --include-b / --include-max',
    '机器学习校准选用 ': 'machine-learning calibration selected ',
    '：留一误差倍数 ': ': leave-one-out error factor ',
    ' 个校准值)': ' calibration values)',
    '用途': 'role',
    '校准': 'calibration',
    '交叉验证': 'cross-check',
    '仅计算': 'computed only',
    '交叉验证晶体 (已发表论文中的晶体)：': 'cross-check crystals (from earlier papers): ',
    ' 误差倍数 ': ' error factor ',
    '校准时也使用交叉验证晶体 (以前论文中算过的红荧烯、C8-BTBT、DNTT、并五苯)': 'also calibrate on the cross-check crystals (rubrene, C8-BTBT, DNTT and pentacene, computed in earlier papers)',
})

# ---------------------------------------------------------------------------------------------- v2.10 dep-scan etc.
EN_ZH_V2.update({
    "   (Vuks form with the same tensors: ": "   (同一组张量用 Vuks 公式：",
    "  order / refractive / gsp take the seeds directory and give mean ± standard deviation":
        "  order / refractive / gsp 可直接给种子文件夹，结果为均值 ± 标准差",
    "  strongest order at T_sub = ": "  取向最强的基底温度 T_sub = ",
    " (dep-scan status lists how to get them)": " (dep-scan status 列出获取方法)",
    " (from the film)": " (由薄膜求得)",
    " K, mean ± standard deviation over the seeds": " K，各种子的均值 ± 标准差",
    " K; each new batch cooled from ": " K；每批新分子从 ",
    " film scripts in ": " 个薄膜脚本写在 ",
    " molecules, grid insertion, two thermostats (new molecules from ": " 个分子，格点插入，双热浴 (新分子从 ",
    " nm at each surface; all molecules used (the density from the film is then too low: give --density)":
        " nm 表面层；已使用全部分子 (这时由薄膜求得的密度偏低：请给 --density)",
    " ps per batch of ": " ps 一批，每批 ",
    " seeds per temperature": " 个种子 / 温度",
    "); on a cluster submit jobs/submit_slurm.sh or jobs/submit_pbs.sh and run run_all.sh once more afterwards "
    "(analysis and report)": ")；集群上提交 jobs/submit_slurm.sh 或 jobs/submit_pbs.sh，全部完成后再运行一次 run_all.sh "
                             "(分析与报告)",
    "--stages: deposit, backmap, analyse": "--stages 只能是 deposit、backmap、analyse",
    "--thole calibration: iso (mean polarizability) or full (also the three principal values)":
        "--thole 的校准：iso (平均极化率) 或 full (同时拟合三个主值)",
    "--thole needs --film (film frames, film directory or seeds directory)":
        "--thole 需要 --film (薄膜帧、薄膜文件夹或种子文件夹)",
    "--thole needs the geometry of the polarizability job (Gaussian output with archive, fchk or ORCA output)":
        "--thole 需要极化率计算的几何 (带存档段的 Gaussian 输出、fchk 或 ORCA 输出)",
    "--thole: at most this many molecules per frame (0: all)": "--thole：每帧最多取这么多分子 (0：全部)",
    "--thole: film surface layers left out at the bottom and top / nm": "--thole：去掉薄膜上下表面层的厚度 / nm",
    "--thole: wavelength of the result / nm, with --td or --e0 (ellipsometry is often quoted at 620)":
        "--thole：结果对应的波长 / nm，需配合 --td 或 --e0 (椭偏文献常用 620)",
    "/jobs, array scripts submit_slurm.sh / submit_pbs.sh, run_all.sh / .bat":
        "/jobs，阵列脚本 submit_slurm.sh / submit_pbs.sh，以及 run_all.sh / .bat",
    "1: whole film at T-sub; 2: film at T-sub and each new batch cooled from T-mol to T-sub":
        "1：整个薄膜处于 T-sub；2：薄膜处于 T-sub，每批新分子从 T-mol 冷却到 T-sub",
    ": film thinner than 5 Å": "：薄膜不足 5 Å",
    ": film too thin to leave out ": "：薄膜太薄，无法去掉每侧 ",
    ": no finished film, skipped": "：没有完成的薄膜，跳过",
    ": no scan.json (run dep-scan setup first)": "：没有 scan.json (请先运行 dep-scan setup)",
    ": surface potential slope ": "：表面电势斜率 ",
    "; run_seeds.sh / run_seeds.bat runs them one after another": "；run_seeds.sh / run_seeds.bat 依次运行它们",
    "CG itp of cg-bonded (or the _lj.itp of cg-lj)": "cg-bonded 的粗粒化 itp (或 cg-lj 的 _lj.itp)",
    "CG time per batch / ps (surface relaxation time; check that S_z no longer changes with it)":
        "每批分子的粗粒化时间 / ps (表面弛豫时间；请确认 S_z 不再随它变化)",
    "CG time-scale factor of cg-speedup (reported only)": "cg-speedup 的粗粒化时间标度因子 (只用于报告)",
    "GROMACS itp of the emitter": "发光体的 GROMACS itp",
    "GROMACS itp of the host(s); leave out for a neat film of the --guest molecule (e.g. a transport material)":
        "主体的 GROMACS itp；不填则为 --guest 分子的纯膜 (如传输材料)",
    "Gaussian TD output: Θ of the S1 transition dipole and Δn at --wavelength":
        "Gaussian TD 输出：S1 跃迁偶极的 Θ，以及 --wavelength 处的 Δn",
    "K·α ≥ 1 (polarization catastrophe): check the density": "K·α ≥ 1 (极化灾变)：请检查密度",
    "MD film (.gro, film-setup atom order): orientation of every molecule; with --thole also several films, a film "
    "directory or a seeds directory": "MD 薄膜 (.gro，film-setup 的原子顺序)：每个分子的取向；配合 --thole 时也可给多个薄膜、"
                                      "薄膜文件夹或种子文件夹",
    "Refractive indices n_o (in-plane) and n_e (film normal) of an amorphous film from the polarizability, density "
    "and orientation (Lorentz–Lorenz / Vuks, or per-molecule Thole with the tensor Clausius–Mossotti relation)":
        "由极化率、密度与取向计算无定形薄膜的折射率 n_o (面内) 与 n_e (法向) (Lorentz–Lorenz / Vuks，或逐分子 Thole "
        "加张量 Clausius–Mossotti 关系)",
    "Substrate-temperature scan of vapour-deposited films in one directory: coarse-grained deposition at the same "
    "T/Tg for several T_sub and seeds → back-mapping → S_z, Δn, Θ, surface potential (mean ± standard deviation) → "
    "rate model and one report figure": "蒸镀薄膜的基底温度扫描 (一个文件夹)：按相同 T/Tg 在多个基底温度、多个种子下做粗粒化沉积 → "
                                        "回映射 → S_z、Δn、Θ、表面电势 (均值 ± 标准差) → 速率模型与一页报告图",
    "Tg predicted from the all-atom Tg with ": "由全原子 Tg 预测 Tg，校准文件 ",
    "[note] rate model not fitted: ": "[注意] 速率模型未能拟合：",
    "[note] the molecular anisotropy differs by more than 15 %: --thole-fit full fits it as well":
        "[注意] 分子各向异性相差超过 15%：用 --thole-fit full 可同时拟合",
    "[note] the rate model needs S_z at three or more temperatures": "[注意] 速率模型需要至少三个温度的 S_z",
    "action: setup, run, scripts, status or report": "操作只能是 setup、run、scripts、status 或 report",
    "all-atom MD frames as conformer library for the back-mapping (recommended for flexible molecules)":
        "全原子 MD 帧作回映射的构象库 (柔性分子推荐给出)",
    "all-atom geometry in the itp atom order": "全原子结构 (原子顺序与 itp 相同)",
    "all-atom itp of the molecule (back-mapping, charges for the surface potential)":
        "分子的全原子 itp (回映射，以及表面电势用的电荷)",
    "all-atom topol.top with [ defaults ] / [ atomtypes ] when the itp has none":
        "itp 中没有 [ defaults ] / [ atomtypes ] 时，给出含这些段的全原子 topol.top",
    "columns per side for --insert grid (4: 4 × 4)": "--insert grid 每边的格子数 (4：4 × 4)",
    "cooling time of a new batch / ps (default: --cycle-ps)": "每批新分子的冷却时间 / ps (默认 --cycle-ps)",
    "cooling time of a new batch with --thermostats 2 / ps (default: --cycle-ps)":
        "--thermostats 2 时每批新分子的冷却时间 / ps (默认 --cycle-ps)",
    "dep-scan setup needs these inputs first": "dep-scan setup 需要先准备好这些输入",
    "electronic permittivity screening the surface potential": "屏蔽表面电势的电子介电常数",
    "film frames (.gro; default final_frames.gro of --film-dir); several films or a seeds directory of film-setup "
    "--seeds: mean ± standard deviation": "薄膜帧 (.gro；默认 --film-dir 中的 final_frames.gro)；可给多个薄膜或 film-setup "
                                          "--seeds 的种子文件夹：均值 ± 标准差",
    "film structure (.gro / .pdb, several frames allowed); several films or a seeds directory of film-setup --seeds: "
    "mean ± standard deviation over the seeds": "薄膜结构 (.gro / .pdb，可含多帧)；可给多个薄膜或 film-setup --seeds 的种子"
                                                "文件夹：各种子的均值 ± 标准差",
    "grid must be at least 1": "grid 至少为 1",
    "independent films per temperature": "每个温度的独立薄膜数",
    "inputs still missing (how to get them):": "还缺少的输入 (获取方法)：",
    "insert mode must be random or grid": "插入方式只能是 random 或 grid",
    "insertion grid (columns per side)": "插入格点 (每边格子数)",
    "insertion: each molecule above one of the least filled columns of a ":
        "插入方式：每个分子落到填充最少的格子上方，格点 ",
    "instead of --td: oscillator energy / eV for Δn at --wavelength": "代替 --td：极化率的振子能量 / eV，用于 --wavelength 处的 Δn",
    "instead of --tg-exp for a new molecule: all-atom Tg (K or tg-fit JSON), calibrated with --tg-calib":
        "新分子代替 --tg-exp：全原子 Tg (K 或 tg-fit JSON)，经 --tg-calib 校准",
    "lateral box / nm (one value: square)": "横向盒子 / nm (一个值：正方形)",
    "measured values: CSV with T_sub_K and any of S_z, dn, gsp_mV_nm, theta (source column optional)":
        "实测值：CSV，含 T_sub_K 及 S_z、dn、gsp_mV_nm、theta 中任意几列 (可加 source 列)",
    "molecules per batch": "每批分子数",
    "molecules per film": "每张膜的分子数",
    "no film structure found in ": "没有找到薄膜结构：",
    "nonbond_params.itp of cg-lj or cg-ibi": "cg-lj 或 cg-ibi 的 nonbond_params.itp",
    "number of independent films (seeds) with the same recipe, in seed_01 … under --outdir":
        "相同配方的独立薄膜 (种子) 数，写到 --outdir 下的 seed_01 …",
    "polarizability of every molecule in its own film conformation (atomic Thole model calibrated on the --polar "
    "result) and tensor Clausius–Mossotti relation; surface layers left out":
        "按每个分子在膜中的构象计算极化率 (原子 Thole 模型，按 --polar 结果校准)，用张量 Clausius–Mossotti 关系；去掉表面层",
    "relaxation of the finished film / ps": "沉积结束后的弛豫时间 / ps",
    "report: prefix of the report files (default DIR/depscan_report)": "report：报告文件前缀 (默认 DIR/depscan_report)",
    "rigid core for Θ (atom numbers, e.g. 1-24)": "Θ 叠合用的刚性核心 (原子编号，如 1-24)",
    "run: analyse a temperature before all its films are back-mapped": "run：部分薄膜回映射完成就先分析该温度",
    "run: one temperature or one film, e.g. T300 or T300/seed_01": "run：只运行一个温度或一张膜，如 T300 或 T300/seed_01",
    "run: redo the analysis": "run：重新分析",
    "run: stages, comma separated": "run：运行的步骤，逗号分隔",
    "setup: write the scan; run: everything still missing (resumable); scripts: cluster job scripts; status: "
    "progress; report: table, rate model and figure": "setup：生成扫描；run：运行尚未完成的部分 (可续算)；scripts：集群作业"
                                                      "脚本；status：进度；report：表格、速率模型与图",
    "several films or a film directory: use --thole": "多个薄膜或薄膜文件夹：请使用 --thole",
    "substrate-temperature scan of ": "基底温度扫描：",
    "surface layers left out at the bottom and top / nm": "去掉薄膜上下表面层的厚度 / nm",
    "temperature of new molecules / K (default 1.25 × Tg of the CG model)": "新分子的温度 / K (默认粗粒化模型 Tg 的 1.25 倍)",
    "thermostats must be 1 or 2": "热浴数只能是 1 或 2",
    "two thermostats: film at ": "双热浴：薄膜保持 ",
    "where new molecules are dropped: random x, y, or grid (above the least filled columns of the box, the film "
    "grows evenly)": "新分子落下的位置：random (随机 x、y) 或 grid (落到填充最少的格子上方，薄膜均匀生长)",
    "Δn: at most this many molecules per frame (0: all)": "Δn：每帧最多取这么多分子 (0：全部)",
    # dep-scan progress lines
    "missing inputs: ": "缺少输入：",
    " temperatures × ": " 个温度 × ",
    " seeds = ": " 个种子 = ",
    " coarse-grained films": " 张粗粒化薄膜",
    "  each film: ": "  每张膜：",
    "next: run_all.sh / run_all.bat (or dep-scan run ": "下一步：run_all.sh / run_all.bat (或 dep-scan run ",
    ": deposition at T_CG = ": "：粗粒化沉积，T_CG = ",
    ": back-mapping to atoms and relaxation": "：回映射到全原子并弛豫",
    " films back-mapped, analysis waits (--partial analyses the finished ones)":
        " 张薄膜已回映射，分析等待其余完成 (--partial 先分析已完成的)",
    ": analysis of ": "：分析 ",
    " films (seeds), mean ± standard deviation:": " 张薄膜 (种子)，均值 ± 标准差：",
    " independent films (seeds ": " 张独立薄膜 (种子 ",
    "Thole model calibrated on ": "Thole 模型按此校准：",
    ": atomic α × ": "：原子极化率 × ",
    ", damping a = ": "，阻尼 a = ",
    "  principal α / Å³: reference ": "  极化率主值 / Å³：参考 ",
    " interior molecules × ": " 个内部分子 × ",
    "Tensor Clausius–Mossotti at ": "张量 Clausius–Mossotti，",
    "long wavelength (static α; give --td or --e0 for a wavelength)": "长波极限 (静态 α；给 --td 或 --e0 可得到指定波长)",
    "  Δn < 0: molecules on average lying flat; > 0: standing": "  Δn < 0：分子平均平躺；> 0：直立",
    "rate model S(T): ": "速率模型 S(T)：",
    "  measured ": "  实测 ",
    "substrate-temperature scan, Tg ": "基底温度扫描，Tg ",
    "    T_sub/K  T/Tg   T_CG/K  deposited  back-mapped  molecules       analysed":
        "    T_sub/K  T/Tg   T_CG/K  已沉积     已回映射     分子数          已分析",
    "  missing: ": "  缺少：",
    "insertion: ": "插入方式：",
})
ZH_EN_V2.update({
    " (正值：分子平躺；负值：直立)": " (positive: lying flat; negative: standing)",
    " (负值：分子平躺)": " (negative: molecules lying flat)",
    " mV/nm，偶极取向序 ": " mV/nm, dipole order ",
    " 张薄膜：S_z = ": " films: S_z = ",
    " 张薄膜：表面电势斜率 ": " films: surface potential slope ",
    "--thole：每个分子按它在膜中的实际构象计算极化率 (原子 Thole 模型，按量化极化率校准)，张量 Clausius–Mossotti 关系给出 "
    "n_o、n_e 与 Δn，自动去掉上下表面层；可给多个薄膜或种子文件夹，结果为均值 ± 标准差":
        "--thole: the polarizability of every molecule in its own film conformation (atomic Thole model calibrated on "
        "the quantum-chemical polarizability), n_o, n_e and Δn from the tensor Clausius–Mossotti relation, surface "
        "layers left out; several films or seeds directories give mean ± standard deviation",
    "2：已沉积的薄膜保持基底温度，新分子从 T-mol 逐渐冷却到基底温度":
        "2: the deposited film stays at the substrate temperature, new molecules cool from T-mol to it",
    "GROMACS 命令或路径": "GROMACS command or path",
    "S (长轴)": "S (long axis)",
    "S1 的 TD 输出：Θ，以及 --wavelength 处的 Δn": "TD output of S1: Θ and Δn at --wavelength",
    "S_z (平面法线)": "S_z (plane normal)",
    "cg-bonded 或 cg-lj 写出的粗粒化 itp": "CG itp written by cg-bonded or cg-lj",
    "cg-lj (推荐) 或 cg-ibi 的 nonbond_params.itp": "nonbond_params.itp of cg-lj (recommended) or cg-ibi",
    "cg-map 映射": "cg-map mapping",
    "full：同时拟合三个主值 (分子各向异性)；iso：只拟合平均极化率":
        "full: also fit the three principal values (molecular anisotropy); iso: the mean polarizability only",
    "grid：每个新分子落到填充最少的格子上方，薄膜均匀生长":
        "grid: each new molecule lands above the least filled column, the film grows evenly",
    "itp 中没有 [ atomtypes ] 时给出带力场参数的 topol.top": "topol.top with the force-field parameters when the itp has no [ atomtypes ]",
    "setup 生成扫描 → run 运行 (可中断，再次运行接着算) → report 报告；status 查看进度，scripts 重写集群脚本":
        "setup writes the scan → run (interrupt any time, run again to continue) → report; status shows progress, "
        "scripts rewrites the cluster scripts",
    "tg-calib 写出的校准 JSON": "calibration JSON of tg-calib",
    "Δn 的波长 / nm (椭偏文献常用 620)": "wavelength of Δn / nm (ellipsometry papers often use 620)",
    "Θ 叠合用的刚性核心原子，如 1-24": "rigid core atoms for Θ, e.g. 1-24",
    "全原子 MD 帧": "all-atom MD frames",
    "全原子 MD 帧作构象库，柔性分子推荐给出": "all-atom MD frames as conformer library, recommended for flexible molecules",
    "全原子 itp": "all-atom itp",
    "全原子 itp：回映射，并提供表面电势用的电荷": "all-atom itp: back-mapping and charges for the surface potential",
    "全原子结构 (原子顺序与 itp 相同)": "all-atom structure (atom order as in the itp)",
    "内部分子数": "interior molecules",
    "去掉上下表面层的厚度 / nm": "surface layers left out at the bottom and top / nm",
    "去掉薄膜上下表面层的厚度 / nm": "film surface layers left out at the bottom and top / nm",
    "取向速率模型需要至少三个基底温度的 S_z": "the orientation rate model needs S_z at three or more substrate temperatures",
    "取向速率模型：S_f ": "orientation rate model: S_f ",
    "只运行一个温度或一张膜，如 T300 或 T300/seed_01 (集群作业用)": "run one temperature or one film only, e.g. T300 or "
                                                                   "T300/seed_01 (cluster jobs)",
    "可直接给多个薄膜或 film-setup --seeds 的文件夹，取向序参量给出均值 ± 标准差 (gsp 同样)":
        "takes several films or a film-setup --seeds directory: order parameters as mean ± standard deviation (gsp too)",
    "各种子的取向序参量": "order parameters of the seeds",
    "含极化率的 Gaussian 输出：用于 Δn": "Gaussian output with the polarizability: for Δn",
    "基底温度扫描 (均值 ± 标准差)": "substrate-temperature scan (mean ± standard deviation)",
    "基底温度扫描一键流程：粗粒化沉积按 T/Tg 换算温度，多个基底温度 × 多个随机种子，回映射到全原子后自动算分子取向 S_z、"
    "折射率各向异性 Δn、跃迁偶极取向 Θ 与表面电势斜率 (均值 ± 标准差)，拟合取向速率模型并给出一页报告图；可断点续算，自动写出"
    "每张膜的作业脚本和集群阵列提交脚本":
        "one-click substrate-temperature scan: coarse-grained deposition at the T/Tg of the experiment for several "
        "substrate temperatures × seeds, back-mapped to atoms, then the molecular order S_z, refractive-index "
        "anisotropy Δn, transition-dipole orientation Θ and surface-potential slope (mean ± standard deviation), the "
        "orientation rate model and a one-page report figure; resumable, with a job script per film and cluster array "
        "scripts",
    "基底温度扫描：沉积 → 回映射 → S_z、Δn、Θ、表面电势 (一键)": "Substrate-temperature scan: deposition → back-mapping → "
                                                             "S_z, Δn, Θ, surface potential (one click)",
    "实测 Tg (K，后缀 C 表示 °C)；新分子可改填 --tg-aa 与 --tg-calib": "measured Tg (K, suffix C for °C); for a new "
                                                                   "molecule use --tg-aa and --tg-calib instead",
    "实测值 CSV：T_sub_K 及 S_z、dn、gsp_mV_nm、theta 中任意几列 (可加 source)": "measured values, CSV: T_sub_K and any of "
                                                                         "S_z, dn, gsp_mV_nm, theta (source optional)",
    "实测对比 ": "measured ",
    "实验基底温度 / K，如 280,300,320；或 0.75Tg,0.85Tg；默认 0.75–0.95 Tg 五个点":
        "experimental substrate temperatures / K, e.g. 280,300,320, or 0.75Tg,0.85Tg; default five points 0.75–0.95 Tg",
    "扫描文件夹：每个基底温度一个子文件夹，内含各种子的薄膜": "scan folder: one subfolder per substrate temperature with "
                                                       "the films of its seeds",
    "按每个分子在膜中的构象计算极化率，张量 Clausius–Mossotti 关系；可给多个薄膜或种子文件夹":
        "polarizability of every molecule in its film conformation, tensor Clausius–Mossotti relation; several films "
        "or seeds directories allowed",
    "新分子的冷却时间 / ps，默认等于 --cycle-ps": "cooling time of new molecules / ps, default --cycle-ps",
    "新分子的初始温度 / K (默认粗粒化 Tg 的 1.25 倍)": "initial temperature of new molecules / K (default 1.25 × CG Tg)",
    "新分子：全原子 Tg (K 或 tg-fit JSON)，经 --tg-calib 换算为预测的实测 Tg":
        "new molecule: all-atom Tg (K or tg-fit JSON), converted to the predicted measured Tg with --tg-calib",
    "横向盒子 / nm": "lateral box / nm",
    "每个温度的独立薄膜数 (误差棒)，建议 3–5": "independent films per temperature (error bars), 3–5 recommended",
    "每张膜的 mdrun 线程数": "mdrun threads per film",
    "每张膜的分子数；Δn 与 S_z 需要去掉表面后仍有足够分子 (建议 ≥ 600)":
        "molecules per film; Δn and S_z need enough molecules after the surfaces are left out (≥ 600 recommended)",
    "每批分子的表面弛豫时间 (粗粒化 ps)；先确认 S_z 不再随它变化":
        "surface relaxation time per batch (CG ps); first check that S_z no longer changes with it",
    "沉积协议：最低填充格点插入 (--insert grid) 让薄膜均匀生长，双热浴 (--thermostats 2) 让新分子从高温逐渐冷却到基底温度，"
    "--seeds 一次生成多个独立薄膜": "deposition protocol: least-filled grid insertion (--insert grid) for an evenly "
                                    "growing film, two thermostats (--thermostats 2) cooling new molecules to the "
                                    "substrate temperature, --seeds for several independent films at once",
    "沉积结束后的弛豫时间 / ps": "relaxation after the deposition / ps",
    "没有 TD 输出时：极化率的振子能量 / eV": "without a TD output: oscillator energy of the polarizability / eV",
    "没有给 --td 或 --e0：结果是长波极限，与可见光椭偏数据比较时请给出 TD 输出":
        "no --td or --e0: long-wavelength result; give a TD output to compare with visible ellipsometry",
    "相同配方的独立薄膜数，写到 seed_01、seed_02 …": "independent films of the same recipe, in seed_01, seed_02 …",
    "粗粒化模型的 Tg (K 或 tg-fit JSON)": "Tg of the CG model (K or tg-fit JSON)",
    "薄膜帧；也可给多个文件或种子文件夹 (均值 ± 标准差)": "film frames; also several files or a seeds directory (mean ± "
                                                    "standard deviation)",
    "薄膜结构；也可给多个文件或 film-setup --seeds 的文件夹 (均值 ± 标准差)": "film structure; also several files or a "
                                                                        "film-setup --seeds directory (mean ± "
                                                                        "standard deviation)",
    "表面电势 / mV nm⁻¹": "surface potential / mV nm⁻¹",
    "表面电势用的电荷文件 (默认 --aa-itp)": "charges for the surface potential (default --aa-itp)",
    "运行哪些步骤：deposit、backmap、analyse，逗号分隔": "stages to run: deposit, backmap, analyse, comma separated",
    "逐分子 Thole 极化率 + 张量 Clausius–Mossotti": "per-molecule Thole polarizability + tensor Clausius–Mossotti",
    "部分种子完成就先分析": "analyse as soon as some seeds are finished",
    "重新分析 (覆盖已有结果)": "redo the analysis (overwrite the results)",
    "长波极限：": "long wavelength: ",
    "需配合 --td 或 --e0；结果给在这个波长 / nm": "with --td or --e0: result at this wavelength / nm",
    "非键参数 itp": "non-bonded parameters itp",
    "，S (长轴) = ": ", S (long axis) = ",
    "薄膜": "film",
    "，计算 ": ", calc. ",
    "，实测 ": ", exp. ",
    "，S_u ": ", S_u ",
    "，ΔU ": ", ΔU ",
    "：Δn = ": ": Δn = ",
    "，n_o = ": ", n_o = ",
    "，n_e = ": ", n_e = ",
})

# ---------------------------------------------------------------------------------------------- v2.11
ZH_EN_V2.update({
    "        Marcus 活化能估计 (λ(S1↔T1) = ": "        Marcus activation energies (λ(S1↔T1) = ",
    "        S1/T1 预平衡：衰减时间 ≈ ": "        S1/T1 pre-equilibrium: decay time ≈ ",
    "        倒置能隙诊断 (": "        inverted-gap diagnostics (",
    "        细致平衡：": "        detailed balance: ",
    "        能级顺序 (由低到高)：": "        level order (low to high): ",
    "  (能量法 |λ| ": "  (energy method |λ| ",
    "  SOC (各分量平方和开根号)：": "  SOC (root-sum-square of the components): ",
    "  [弱]": "  [weak]",
    "  [混合]": "  [mixed]",
    "  倒置能隙 (S1 < T1)：tadf 会按细致平衡计算 (RISC 放热，ISC 吸热)，并输出倒置能隙诊断":
        "  inverted gap (S1 < T1): tadf uses detailed balance (RISC exothermic, ISC endothermic) and prints the "
        "inverted-gap diagnostics",
    "  可直接用于 spectrum / tadf / tvcf 的 --s0/--s1/--t1 (与 fchk 等价)":
        "  usable directly as --s0/--s1/--t1 of spectrum / tadf / tvcf (equivalent to an fchk)",
    "  基态总能量 E0 = ": "  ground-state total energy E0 = ",
    "  未校正 TDA (按上面的态顺序)：S ": "  uncorrected TDA (same state order as above): S ",
    "  说明：": "  note: ",
    "  没有识别到激发态或 SOC": "  no excited states or SOC recognised",
    "  注意：有虚频，结构不是极小点 (光谱与速率会把虚频当作实频，并给出警告)":
        "  note: imaginary modes, not a minimum (spectra and rates take them as real, with a warning)",
    "  注意：没有能量；tadf / spectrum 需要用 --e-s1/--e-t1 或 --energies 给出绝热能量":
        "  note: no energy; give the adiabatic energies to tadf / spectrum with --e-s1/--e-t1 or --energies",
    "  激发能 (": "  excitation energies (",
    "  竖直 ΔE_ST = ": "  vertical ΔE_ST = ",
    "  该结构下 S1 ": "  at this geometry S1 ",
    " (吸热方向) = ": " (endothermic direction) = ",
    " cm⁻¹；表格可直接用于 tadf --soc-file": " cm⁻¹; the table can be used directly as tadf --soc-file",
    " eV (取自 ": " eV (from the ",
    " eV；能量 ": " eV; energy ",
    " meV (S1 < T1)，tadf 将按细致平衡计算并输出诊断": " meV (S1 < T1); tadf will use detailed balance and print "
                                                   "diagnostics",
    " meV)：结果对 ΔE_ST 很敏感": " meV): the results are very sensitive to ΔE_ST",
    " meV：电激发内量子产率 ": " meV: internal quantum yield under electrical excitation ",
    " s⁻¹ (关联函数直接积分 ": " s⁻¹ (direct integral of the correlation function ",
    " Å；基函数约定校准偏差 ": " Å; calibration deviation of the basis conventions ",
    " 三个结构上的值：": " geometries in brackets:",
    " 个 ORCA 输入 (TDA + DOSOC)、run_ht.sh / run_ht.bat 与 manifest.json 到 ":
        " ORCA inputs (TDA + DOSOC), run_ht.sh / run_ht.bat and manifest.json to ",
    " 个 ⟨S|H_SO|T⟩ (ORCA，分量 Z、X、Y 的实部与虚部；数值 = 平方和开根号)：":
        " ⟨S|H_SO|T⟩ (ORCA, real and imaginary parts of the Z, X, Y components; value = root-sum-square):",
    " 个作业缺少波函数文件，这些模的 λ 记为 0：": " job(s) without a wavefunction file, λ of these modes set to 0: ",
    " 个态为混合或弱重叠：按主导组态配对不可靠，见组成列": " state(s) mixed or weakly overlapping: pairing by the dominant "
                                                         "configuration is unreliable, see the composition column",
    " 个振动模，虚频 ": " vibrational modes, imaginary ",
    " 个模)：λ 带符号 (eV / √amu·a0)，与能量法 (等曲率假设) 的模长对比：":
        " modes): signed λ (eV / √amu·a0) compared with the magnitude of the energy method (equal curvatures):",
    " 个虚频未计入": " imaginary mode(s) left out",
    " 个，最低频率 ": ", lowest frequency ",
    " 可把 B 的 SOC 改为 A 的态标签)": " relabels the SOC of B with the states of A)",
    " 改为参考计算的标签：": " relabelled as the reference calculation: ",
    " 组随机符号的平均与范围": " random sign sets: mean and range",
    ")，括号内为 ": "), values at the ",
    ")：光激发延迟发光份额 ": "): delayed share under optical excitation ",
    ")；平衡 P(T1)/P(S1) = ": "); equilibrium P(T1)/P(S1) = ",
    "--overlap：用位移结构与参考结构的态重叠确定 T1–T2 振动耦合的符号，经 T2 的二阶自旋–振动耦合得到确定值 (不再是随机符号的范围)；"
    "ht-gen 可写 ORCA 作业 (--program orca --overlap)":
        "--overlap: the signs of the T1–T2 vibronic couplings from state overlaps of the displaced and reference "
        "geometries make the second-order spin-vibronic coupling via T2 a definite value (no longer a range over "
        "random signs); ht-gen writes ORCA jobs too (--program orca --overlap)",
    "A 的态": "state of A",
    "B 的态": "state of B",
    "B：S1、T1 两个结构中的最低值 (推荐)；A：各态取自己的极小点":
        "B: lowest value over the S1 and T1 geometries (recommended); A: each state at its own minimum",
    "ISC、RISC 均直接由关联函数计算 (--balance off)": "ISC and RISC both from the correlation functions (--balance off)",
    "ORCA 作为完整数据来源：检查 ORCA 输出 (TDA 激发态、双杂化 TDA 加 (D) 校正后的能量、基态总能量、自旋–轨道耦合) 与 .hess 文件 "
    "(振动模、虚频、零点能)；.hess 可直接用于 spectrum、tadf、tvcf":
        "ORCA as a complete data source: check ORCA outputs (TDA excited states, double-hybrid TDA energies with the "
        "(D) correction, ground-state energy, spin–orbit couplings) and .hess files (modes, imaginary modes, "
        "zero-point energy); .hess files work directly in spectrum, tadf and tvcf",
    "ORCA 结果与绝热能级": "ORCA results and adiabatic levels",
    "ORCA 结果检查 (激发态、(D) 校正、SOC、.hess)": "Check ORCA results (excited states, (D) correction, SOC, .hess)",
    "ORCA 自旋–轨道耦合 (DOSOC) 一步写成 tadf --soc-file 的表：数值取各分量平方和开根号，同时保留复数分量；可按态匹配结果改成参考结构的态标签":
        "ORCA spin–orbit couplings (DOSOC) in one step as the table of tadf --soc-file: the value is the "
        "root-sum-square of the components, the complex components are kept; states can be relabelled with a "
        "state-match result",
    "ORCA 自旋–轨道耦合 → SOC 表": "ORCA spin–orbit couplings → SOC table",
    "ORCA 输出": "ORCA output",
    "ORCA 输出 (.out) 或 .hess；可一次给多个": "ORCA output (.out) or .hess; several at once",
    "ORCA 输出 / .hess": "ORCA output / .hess",
    "ORCA：每种多重度的根数": "ORCA: roots of each multiplicity",
    "RISC 放热，取自关联函数；ISC 吸热，按细致平衡": "RISC exothermic, from the correlation function; ISC endothermic, "
                                               "from detailed balance",
    "RISC 远快于 S1 衰减：S1/T1 预平衡，衰减近似单指数，τ ≈ (1+K)/(k_S + K·k_T)，不能用两段指数提取 k_RISC":
        "RISC much faster than the S1 decay: S1/T1 pre-equilibrium, nearly single-exponential decay with "
        "τ ≈ (1+K)/(k_S + K·k_T); k_RISC cannot be extracted from two exponentials",
    "S0 的 Hessian (.hess / fchk / freq 输出)：算零点能": "Hessian of S0 (.hess / fchk / freq output): zero-point energy",
    "S0 结构上的单点：ORCA 双杂化 TDA 输出、Gaussian TD 输出，或表格 (E0、S1、T1 …)":
        "single point at the S0 geometry: ORCA double-hybrid TDA output, Gaussian TD output, or a table (E0, S1, "
        "T1 …)",
    "S1 结构 (杂化泛函优化) 上的同级别单点": "single point of the same level at the S1 geometry (hybrid optimization)",
    "S1、T1 近简并 (ΔE_ST = ": "S1 and T1 nearly degenerate (ΔE_ST = ",
    "SOC 文件只有模长 (无复数分量)：各模之间的相对符号已确定，与直接耦合的整体符号未知，tadf 给出两种符号的结果":
        "the SOC file has magnitudes only (no complex components): the relative signs between the modes are fixed, "
        "the overall sign relative to the direct coupling is not; tadf reports both signs",
    "T1 的 Hessian：E00(T1)；T2、T3 用 T1 的零点能": "Hessian of T1: E00(T1); T2, T3 use the zero-point energy of T1",
    "T1 结构上的同级别单点": "single point of the same level at the T1 geometry",
    "energies.json 写含零点能的 E00 (与 0–0 带比较用)；速率计算请保持默认的电子能量":
        "write E00 with zero-point energy to energies.json (for the 0–0 band); keep the default electronic energies "
        "for rates",
    "state-match 的 JSON：把这个结构上的态标签换成参考结构的标签":
        "state-match JSON: relabel the states at this geometry as those of the reference",
    "wf：波函数行列式重叠 (带符号，推荐)；tden：跃迁密度重叠；nto：主 NTO 对重叠 (无符号)":
        "wf: determinant overlap of the wavefunctions (signed, recommended); tden: transition-density overlap; nto: "
        "leading NTO pairs (unsigned)",
    "|ΔE_ST| < 2 k_BT：S1、T1 近简并，ISC 与 RISC 都接近无势垒，结果对 ΔE_ST 的误差很敏感 (建议给 --unc-gap)":
        "|ΔE_ST| < 2 k_BT: S1 and T1 nearly degenerate, ISC and RISC almost barrierless; the results are very "
        "sensitive to the error of ΔE_ST (give --unc-gap)",
    "|重叠| 低于此值的配对标为 [弱]": "pairs below this |overlap| are flagged [weak]",
    "⟨S1|H_SO|T2⟩ 与 ⟨S1|H_SO|T1⟩ 的相干因子 ": "coherence factor of ⟨S1|H_SO|T2⟩ and ⟨S1|H_SO|T1⟩ ",
    "三结构对照 / eV": "three geometries / eV",
    "不把 B 叠合到 A (两者已在同一坐标系)": "do not superimpose B on A (same frame already)",
    "位移作业的程序：orca 写 TDA + DOSOC 输入 (只用于 --kind soc)": "program of the displaced jobs: orca writes TDA + "
                                                              "DOSOC inputs (--kind soc only)",
    "保留波函数文件与更多组态系数，之后 ht-read --overlap 可确定二阶耦合的符号":
        "keep wavefunction files and more CI coefficients so that ht-read --overlap can fix the signs of the "
        "second-order coupling",
    "倒置能隙 (S1 < T1)：RISC 放热取自关联函数，ISC 吸热按细致平衡；三重态按能量排序；输出倒置能隙诊断 (光 / 电激发下的延迟发光、三重态收集、预平衡、Marcus 活化能)":
        "inverted gaps (S1 < T1): exothermic RISC from the correlation function, endothermic ISC from detailed "
        "balance; triplets ordered by energy; inverted-gap diagnostics (delayed emission under optical / electrical "
        "excitation, triplet harvesting, pre-equilibrium, Marcus activation energies)",
    "倒置能隙 ΔE_ST = ": "inverted gap ΔE_ST = ",
    "倒置能隙：RISC (T1→S1) 放热，ISC (S1→T1) 吸热；RISC 取自关联函数，ISC 按细致平衡":
        "inverted gap: RISC (T1→S1) exothermic, ISC (S1→T1) endothermic; RISC from the correlation function, ISC "
        "from detailed balance",
    "倒置能隙：ΔE_ST = ": "inverted gap: ΔE_ST = ",
    "倒置能隙": "inverted gap",
    "光激发时延迟荧光份额很小 (ISC 吸热)，瞬态 PL 几乎看不到延迟分量；三重态收集要在电致发光或三重态敏化实验中检验":
        "little delayed fluorescence under optical excitation (ISC endothermic), hardly any delayed component in "
        "transient PL; test triplet harvesting by electroluminescence or triplet sensitization",
    "全部态一一对应 (顺序不变)": "all states correspond one to one (same order)",
    "参考计算的波函数：Gaussian fchk，或 Molden (ORCA：orca_2mkl 名称 -molden)":
        "wavefunction of the reference: Gaussian fchk, or Molden (ORCA: orca_2mkl name -molden)",
    "参考计算的激发态输出 (Gaussian TD 或 ORCA TDA)": "excited-state output of the reference (Gaussian TD or ORCA TDA)",
    "双杂化 (D) 校正后": "double hybrid with (D)",
    "取自结构": "from geometry",
    "另一结构 / 程序的波函数 (同样的原子顺序)": "wavefunction of the other geometry / program (same atom order)",
    "另一计算的激发态输出": "excited-state output of the other calculation",
    "各模相对符号已确定，与直接耦合的整体相对符号未知 (只有 SOC 模长)：给出两种符号":
        "relative signs of the modes fixed, overall sign relative to the direct coupling unknown (SOC magnitudes "
        "only): both signs reported",
    "含 SOCME 表的 ORCA 输出 (%tddft dosoc true，TDA，三重态)": "ORCA output with the SOCME table (%tddft dosoc true, "
                                                         "TDA, triplets)",
    "已保留波函数 (fchk / Molden) 与更多组态系数：ht-read --overlap 会用态重叠确定 T1–T2 振动耦合的符号":
        "wavefunctions (fchk / Molden) and more CI coefficients kept: ht-read --overlap fixes the signs of the T1–T2 "
        "vibronic couplings from state overlaps",
    "常规": "normal",
    "弱": "weak",
    "态标签按 ": "state labels from ",
    "态的顺序在两个结构之间改变：": "state order changes between the two geometries: ",
    "态重叠方法：wf (行列式) 或 tden (跃迁密度)": "state overlap: wf (determinants) or tden (transition density)",
    "态重叠相位 (": "state-overlap phases (",
    "提示：[混合] 表示 A 的一个态分散在 B 的两个态上 (多共振 TADF 的三重态常见)，按主导组态配对不可靠；SOC 与能量应按上面的组成取加权，或在两结构之间加中间点逐步追踪":
        "hint: [mixed] means that a state of A is spread over two states of B (common for MR-TADF triplets), so "
        "pairing by the dominant configuration is unreliable; weight SOC and energies by the composition above, or "
        "add intermediate geometries and track step by step",
    "无变化": "no change",
    "标记": "flags",
    "波函数 (fchk / Molden)": "wavefunction (fchk / Molden)",
    "注意：energies.json 写入的是含 ZPE 的 E00；tadf 的关联函数自身已包含零点振动，速率计算请用默认的电子绝热能量":
        "note: energies.json holds E00 with ZPE; the correlation functions of tadf already contain the zero-point "
        "motion, use the default electronic adiabatic energies for rates",
    "混合": "mixed",
    "用态重叠确定 T1–T2 振动耦合的符号 → 二阶自旋–振动耦合为确定值":
        "signs of the T1–T2 vibronic couplings from state overlaps → definite second-order spin-vibronic coupling",
    "画 |重叠| 热图": "heat map of |overlap|",
    "相对符号已由波函数重叠确定，结果为确定值": "relative signs fixed by wavefunction overlaps: a definite value",
    "相对符号未知，取 ": "relative signs unknown, ",
    "组成": "composition",
    "细致平衡：auto 只在 S1 < T1 时用；on 总是用；off 两个方向都直接由关联函数积分":
        "detailed balance: auto only when S1 < T1; on always; off both directions from the correlation functions",
    "经 T2 的二阶自旋–振动耦合：": "second-order spin-vibronic coupling via T2: ",
    "绝热能级 (定义 ": "adiabatic levels (definition ",
    "绝热能级组合 (双杂化 (D)，三构型)": "Adiabatic levels from three geometries (double hybrid (D))",
    "绝热能级组合：S0、S1、T1 三个结构上的单点 (双杂化 (D) 或其他方法) → 取 S1、T1 结构中 [E0(g) − E0(S0)] + 激发能 的最低值 (定义 B)，"
    "可选零点能，同时列出三个结构上的对照值，写成 energies.json":
        "adiabatic levels from single points at the S0, S1 and T1 geometries (double hybrid with (D) or another "
        "method) → the lowest [E0(g) − E0(S0)] + excitation energy over the S1 and T1 geometries (definition B), "
        "optional zero-point energies, the values at all three geometries for comparison, written as energies.json",
    "绝热能量 (定义 ": "adiabatic energies (definition ",
    "绝热能量 / eV": "adiabatic energy / eV",
    "能量 A / B (eV)": "energy A / B (eV)",
    "自旋–轨道耦合 (平方和开根号)": "spin–orbit coupling (root-sum-square)",
    "负 ΔE_ST 需要包含双激发的方法 (双杂化 + (D)、ADC(2)、SCS-CC2 等)；杂化泛函 TDA/TD-DFT 给出的负值不可靠，建议用 dh-energies 组合绝热能量":
        "a negative ΔE_ST needs a method with double excitations (double hybrid + (D), ADC(2), SCS-CC2 …); negative "
        "values from hybrid TDA / TD-DFT are unreliable, combine adiabatic energies with dh-energies",
    "跨构型态匹配": "state matching between geometries",
    "跨构型激发态匹配 (波函数重叠)": "Match excited states between geometries (wavefunction overlap)",
    "跨构型自动匹配激发态：由波函数 (CIS 型行列式) 重叠、跃迁密度重叠或 NTO 重叠给出带符号的态对应关系，标出混合态；不再需要按主导组态手工配对":
        "automatic matching of excited states between geometries: signed correspondences from wavefunction "
        "(CIS-type determinant), transition-density or NTO overlaps, mixed states flagged; no more manual pairing by "
        "the dominant configuration",
    "输出到第几个三重态": "highest triplet to report",
    "近简并": "near-degenerate",
    "，三重态寿命 ": ", triplet lifetime ",
    "，三重态收集效率 ": ", triplet harvesting ",
    "，光激发延迟发光份额 ": ", delayed share under optical excitation ",
    "，含 ZPE ": ", with ZPE ",
    "：A 的态 ↔ B 的态  重叠 (带符号)  能量 A/B (eV)  组成": ": state of A ↔ state of B  overlap (signed)  energy A/B (eV)"
                                                     "  composition",
    "：S1、T1 两个结构中 [E0(g) − E0(S0)] + ω(g) 的最低值": ": lowest [E0(g) − E0(S0)] + ω(g) over the S1 and T1 "
                                                         "geometries",
    "：各态自己的极小点": ": each state at its own minimum",
    "：平行部分与直接耦合干涉，垂直部分单独相加 → 二阶耦合为确定值": ": the parallel part interferes with the direct "
                                                          "coupling, the perpendicular part adds → definite second-"
                                                          "order coupling",
    "；B 叠合到 A 后 RMSD ": "; RMSD of B superimposed on A ",
    "；RISC 处于 Marcus 反转区": "; RISC in the Marcus inverted region",
    "；S0 结构上竖直 ΔE_ST ": "; vertical ΔE_ST at the S0 geometry ",
    # longer message fragments of the same commands
    "== ": "== ",
    "  Hessian：": "  Hessian: ",
    " 个原子，": " atoms, ",
    "无": "none",
    "SOC (": "SOC (",
    "，同时保留": ", keeping",
})

EN_ZH_V2.update({
    "after the (D) correction the ": "(D) 校正后",
    " order differs from the TDA roots; states are relabelled by energy: ": "的顺序与 TDA 根不同，已按能量重新编号：",
    "singlet": "单重态", "triplet": "三重态",
    " = root ": " = 根 ",
    "(D) table and state list differ for ": "(D) 表与态列表不一致：",
    "(D) corrections are missing for some roots": "部分根没有 (D) 校正",
    "FINAL SINGLE POINT ENERGY is the energy of excited root ": "FINAL SINGLE POINT ENERGY 是激发态根 ",
    ": its excitation removed": " 的能量，已扣除其激发能",
    "; double hybrid: ground state = MP2 TOTAL ENERGY (with the scaled MP2 term)": "；双杂化：基态取 MP2 TOTAL ENERGY (含缩放的 MP2 项)",
    "double hybrid: ground state = MP2 TOTAL ENERGY": "双杂化：基态取 MP2 TOTAL ENERGY",
    "write the vertical energies of the first output as energies.json (tadf --energies; adiabatic energies: dh-energies)": "把第一个输出的竖直激发能写成 energies.json (tadf --energies；绝热能量用 dh-energies)",
    " basis functions (linearly dependent functions removed): use a basis without diffuse functions or tighter "
    "thresholds": " 个基函数 (线性相关的基函数已被删除)：请用不含弥散函数的基组或更严的阈值",
    "); basis conventions not understood": ")；无法识别基函数约定",
    ": basis differs from the reference calculation": "：基组与参考计算不同",
    ": basis not understood": "：无法识别基组",
    ": no SOC matrix elements found (run ORCA TDA with DOSOC)": "：没有找到自旋轨道耦合矩阵元（请用 ORCA TDA 并打开 DOSOC 计算）",
    ": no ground-state energy at the ": "：没有基态能量，结构 ",
    ": open-shell orbitals; state overlaps need a closed-shell ground state": "：开壳层轨道；态重叠需要闭壳层基态",
    ": open-shell reference; state overlaps need a closed-shell ground state": "：开壳层参考态；态重叠需要闭壳层基态",
    ": the analytic overlap does not reproduce the program's AO overlap (max deviation ":
        "：解析重叠与程序的 AO 重叠不一致 (最大偏差 ",
    ": unrestricted TD output; state overlaps need a closed-shell reference": "：非限制性 TD 输出；态重叠需要闭壳层参考态",
    "Adiabatic S1, T1, T2, T3 energies from single points at the S0, S1 and T1 geometries (double hybrid TDA with (D), "
    "or any excited-state method) → energies.json": "由 S0、S1、T1 三个结构上的单点 (双杂化 TDA 加 (D)，或其他激发态方法) "
                                                  "组合 S1、T1、T2、T3 绝热能量 → energies.json",
    "B: lowest value over the S1 and T1 geometries; A: each state at its own minimum":
        "B：S1、T1 两个结构中的最低值；A：各态取自己的极小点",
    "Check ORCA files: excited states (TDA, double hybrid with the (D) correction), ground-state energy, spin–orbit "
    "couplings, and .hess files for spectrum / tadf": "检查 ORCA 文件：激发态 (TDA、双杂化加 (D) 校正)、基态能量、"
                                                      "自旋–轨道耦合，以及供 spectrum / tadf 使用的 .hess",
    "Hessian of S0 (.hess, fchk or freq log) → zero-point energies": "S0 的 Hessian (.hess、fchk 或 freq 输出) → 零点能",
    "Hessian of S1": "S1 的 Hessian",
    "Hessian of T1": "T1 的 Hessian",
    "Match excited states between two calculations (other geometry, program or method) by wavefunction overlaps with "
    "signs: CIS-type determinant overlap, transition-density overlap or NTO overlap":
        "由带符号的波函数重叠匹配两个计算 (不同结构、程序或方法) 的激发态：CIS 型行列式重叠、跃迁密度重叠或 NTO 重叠",
    "ORCA DOSOC output → SOC table for tadf --soc-file (root-sum-square of the components, components kept)":
        "ORCA DOSOC 输出 → tadf --soc-file 用的 SOC 表 (各分量平方和开根号，保留分量)",
    "ORCA displaced jobs are written for --kind soc (dipole derivatives: Gaussian)":
        "ORCA 位移作业只用于 --kind soc (偶极导数请用 Gaussian)",
    "ORCA output containing SOC matrix elements (TDA with DOSOC)": "含自旋轨道耦合矩阵元的 ORCA 输出（TDA，打开 DOSOC）",
    "GROMACS command": "GROMACS 命令或完整路径",
    "ORCA outputs and/or .hess files": "ORCA 输出和/或 .hess 文件",
    "ORCA: roots of each multiplicity": "ORCA：每种多重度的根数",
    "S1 and T1 energies are needed at the S1 / T1 geometries": "需要 S1 / T1 结构上的 S1、T1 能量",
    "also keep what state-overlap phases need (Gaussian: more CI coefficients and fchk files; ORCA: amplitudes down to "
    "1e-4 and Molden files) → ht-read --overlap": "同时保留态重叠相位所需的文件 (Gaussian：更多组态系数与 fchk；ORCA："
                                                 "打印到 1e-4 的振幅与 Molden 文件) → ht-read --overlap",
    "balance: auto, on or off": "balance：auto、on 或 off",
    "detailed balance between ISC and RISC: the exothermic direction from the correlation function, the endothermic "
    "one from detailed balance (auto: only for an inverted gap S1 < T1; on: always; off: both from correlation "
    "functions)": "ISC 与 RISC 的细致平衡：放热方向取自关联函数，吸热方向按细致平衡 (auto：只在倒置能隙 S1 < T1 时；"
                  "on：总是；off：两个方向都由关联函数计算)",
    "heat map of |overlap|": "画 |重叠| 热图",
    "method: wf, tden or nto": "method：wf、tden 或 nto",
    "pairs below this |overlap| are flagged weak": "|重叠| 低于此值的配对标为弱",
    "program of the displaced jobs (orca: TDA with DOSOC, --kind soc)": "位移作业的程序 (orca：TDA + DOSOC，--kind soc)",
    "program: gaussian or orca": "program：gaussian 或 orca",
    "reference: Gaussian fchk or Molden file (ORCA: orca_2mkl name -molden)":
        "参考计算：Gaussian fchk 或 Molden 文件 (ORCA：orca_2mkl 名称 -molden)",
    "reference: Gaussian TD output or ORCA TDA output": "参考计算：Gaussian TD 输出或 ORCA TDA 输出",
    "second calculation: fchk or Molden file": "第二个计算：fchk 或 Molden 文件",
    "second calculation: TD / TDA output": "第二个计算：TD / TDA 输出",
    "signs of the T1–T2 vibronic couplings from wavefunction overlaps with the reference job (jobs of ht-gen "
    "--overlap) → spin-vibronic table with fixed signs": "由与参考作业的波函数重叠确定 T1–T2 振动耦合的符号 "
                                                         "(ht-gen --overlap 的作业) → 符号确定的自旋–振动耦合表",
    "single point at the S0 geometry (ORCA / Gaussian output, or a table 'E0 <Eh>', 'S1 <eV>', 'T1 <eV>')":
        "S0 结构上的单点 (ORCA / Gaussian 输出，或表格 'E0 <Eh>'、'S1 <eV>'、'T1 <eV>')",
    "single point at the S1 geometry": "S1 结构上的单点",
    "single point at the T1 geometry": "T1 结构上的单点",
    "state overlap used with --overlap": "--overlap 使用的态重叠方法",
    "state-match JSON: relabel the states of this calculation as those of the reference calculation":
        "state-match 的 JSON：把这个计算的态标签换成参考计算的标签",
    "table to write (default <output>_soc.csv)": "写出的表格 (默认 <output>_soc.csv)",
    "the single point at the S0 geometry (with its ground-state energy) is required": "需要 S0 结构上的单点 (含基态能量)",
    "the two calculations have different atoms or atom order": "两个计算的原子或原子顺序不同",
    "the two calculations have different numbers of occupied orbitals": "两个计算的占据轨道数不同",
    "triplets to report (T1 … Tn)": "输出的三重态数 (T1 … Tn)",
    "write E00 (with ZPE) as E_S1, E_T1 … (for comparison with the 0–0 band; the rates need the electronic energies)":
        "把含 ZPE 的 E00 写成 E_S1、E_T1 … (用于与 0–0 带比较；速率计算需要电子能量)",
    "do not superimpose B on A (same orientation)": "不把 B 叠合到 A (同一取向)",
    "wf: determinant overlap (signed); tden: transition-density overlap (signed); nto: leading NTO pairs (unsigned)":
        "wf：行列式重叠 (带符号)；tden：跃迁密度重叠 (带符号)；nto：主 NTO 对 (无符号)",
    "JSON to write (default state_match.json)": "写出的 JSON (默认 state_match.json)",
    # warnings printed after 注意：
    "no (D) correction found for ": "没有找到 (D) 校正：",
    " (TDA value kept)": " (保留 TDA 值)",
    "(D)-corrected energies taken from the second state list after the doubles header":
        "(D) 校正后的能量取自双激发校正标题之后第二次打印的态列表",
    "double-hybrid functional detected but no (D)-corrected energies were recognised: the TDA energies are used. "
    "Please check the output (or give the corrected energies as a table 'S1 2.84')":
        "检测到双杂化泛函，但没有识别出 (D) 校正后的能量：使用 TDA 能量。请检查输出 (或把校正后的能量写成表格 'S1 2.84')",
    "no double-hybrid (D) correction in this output: plain TDA / TD-DFT energies":
        "这个输出没有双杂化 (D) 校正：使用普通 TDA / TD-DFT 能量",
    "amplitudes without sign (RPA / TD-DFT prints weights only): use TDA (tda true) for signed state overlaps":
        "振幅没有符号 (RPA / TD-DFT 只打印权重)：带符号的态重叠请用 TDA (tda true)",
    "the ground state at the ": "基态在 ",
    " geometry lies ": " 结构上比 S0 极小点低 ",
    " meV below the S0 minimum: the geometries were optimized at another level (or the S0 single point is not at the "
    "S0 minimum)": " meV：结构是用另一级别优化的 (或 S0 单点不在 S0 极小点)",
    " lies below T1: the triplet manifold is ordered by energy (": " 低于 T1：三重态按能量排序 (",
    "state order differs: ": "态的顺序不同：",
    "some amplitudes are printed without sign (RPA); overlaps are only indicative — use TDA":
        "部分振幅没有符号 (RPA)；重叠只作参考 — 请用 TDA",
})

# ---- v2.12 calib (calibration centre)
EN_ZH_V2.update({
    "Calibration centre: map of every predicted property against measurement (commands, built-in measured values, "
    "error targets, missing data) and, for a project folder, the calibration status found in the outputs of "
    "crystal-bench, ml-calib, theta-calib, tg-calib, bench-ref, bench-run, risc-rank and exp-compare":
        "校准中心：每个预测性质与实验的对应地图 (预测命令、内置实测值、误差目标、缺少的数据)；给出项目文件夹时，从 "
        "crystal-bench、ml-calib、theta-calib、tg-calib、bench-ref、bench-run、risc-rank、exp-compare 的输出中汇总校准状态",
    "project folder to scan for calibration results (without it only the map is printed)":
        "要扫描校准结果的项目文件夹 (不给时只打印校准地图)",
    "print the calibration map also when a folder is scanned": "扫描文件夹时也打印校准地图",
    "only this area": "只看这一领域",
    "prefix of the JSON, CSV and Markdown report (default <folder>/calib_status)":
        "JSON、CSV 与 Markdown 报告的前缀 (默认 <folder>/calib_status)",
    "Calibration map of Mobilis ({n} properties)": "Mobilis 校准地图 ({n} 个性质)",
    "      predicted by: {c}": "      预测命令：{c}",
    "      compared / calibrated by: {c}": "      对比 / 校准命令：{c}",
    "      measured values built in: {n} materials ({s})": "      内置实测值：{n} 个材料 ({s})",
    "      measured values built in: none": "      内置实测值：无",
    "      error metric and target: {t} with at least {m} materials": "      误差指标与目标：{t}，至少 {m} 个材料",
    "      data: {d}": "      数据：{d}",
    "scanned {f}: {n} JSON files read, {e} calibration or comparison results recognised":
        "已扫描 {f}：读取 {n} 个 JSON 文件，识别出 {e} 条校准或对比结果",
    "\n{a} of {n} properties calibrated within target, {b} above target, {c} compared only, {d} ready to run, "
    "{e} waiting for measured data":
        "\n{n} 个性质中：{a} 个已校准且达到目标，{b} 个已校准但未达目标或数据太少，{c} 个只做了对比，{d} 个可以直接运行，"
        "{e} 个等待实测数据",
    "{a} of {n} properties calibrated within target, {b} above target, {c} compared only, {d} ready to run, "
    "{e} waiting for measured data":
        "{n} 个性质中：{a} 个已校准且达到目标，{b} 个已校准但未达目标或数据太少，{c} 个只做了对比，{d} 个可以直接运行，"
        "{e} 个等待实测数据",
    "\nnext steps (most useful first):": "\n下一步 (按价值排序)：",
    "\noutputs: {j}, {c}, {m}": "\n输出：{j}、{c}、{m}",
    "folder not found: {f}": "找不到文件夹：{f}",
    "Mobilis calibration status": "Mobilis 校准状态",
    "Next steps": "下一步",
    "property|status|error|target|n|refs": "性质|状态|误差|目标|n|内置实测",
    "area|property|status|error|target|n|built-in references": "领域|性质|状态|误差|目标|n|内置实测值",
    "command to run": "运行命令", "data to add": "需补充的数据",
    "built-in references": "内置实测值",
    "charge transport": "电荷输运", "film structure": "薄膜结构", "photophysics": "光物理", "device": "器件",
    "calibrated": "已校准", "calibrated, above target or too few data": "已校准，未达目标或数据太少",
    "compared with experiment, not calibrated": "已与实验对比，未校准",
    "reference data built in, not run yet": "已内置实测值，尚未运行", "measured data needed": "需要实测数据",
    "single-crystal mobility": "单晶迁移率", "amorphous-film mobility": "无定形薄膜迁移率",
    "energetic disorder σ": "能量无序 σ", "solid-state ionization energy": "固态电离能",
    "solid-state electron affinity": "固态电子亲和能", "glass transition temperature Tg": "玻璃化转变温度 Tg",
    "molecular orientation (S, Θ)": "分子取向 (S、Θ)", "birefringence Δn and n, k": "双折射 Δn 与 n、k",
    "spontaneous orientation polarization (GSP)": "自发取向极化 (GSP)",
    "excited-state levels S1, T1, ΔE_ST": "激发态能级 S1、T1、ΔE_ST",
    "photophysical rates k_r, k_ISC, k_RISC, k_IC": "光物理速率 k_r、k_ISC、k_RISC、k_IC",
    "absorption / PL peaks and widths": "吸收 / 荧光峰位与峰宽", "PLQY and lifetimes": "PLQY 与寿命",
    "outcoupling, EQE and roll-off": "出光、EQE 与效率滚降",
    "CIF files of the 13 calibration crystals (CCDC) and λ of each molecule":
        "13 个校准晶体的 CIF (CCDC) 与每个分子的 λ",
    "computed film mobilities of at least 6 materials with measured TOF / SCLC values":
        "至少 6 个有 TOF / SCLC 实测值的材料的薄膜迁移率计算结果",
    "σ from μ(T) or TSL of the same films; electron σ is hardly measured":
        "同一薄膜由 μ(T) 或 TSL 得到的 σ；电子 σ 很少有实测",
    "UPS / PESA of the same films": "同一薄膜的 UPS / PESA",
    "LEIPS / IPES electron affinities (none built in: CV reduction potentials are only a proxy)":
        "LEIPS / IPES 电子亲和能 (软件内没有；CV 还原电位只能作近似)",
    "Tg of the same force field for at least 5 materials": "同一力场下至少 5 个材料的 Tg",
    "angle-resolved PL Θ or VASE S of 4 or more emitters deposited on the same substrate temperature":
        "同一基底温度蒸镀的 4 个以上发光分子的角分辨 PL Θ 或椭偏 S",
    "VASE n_o, n_e of the films": "薄膜的椭偏 n_o、n_e",
    "Kelvin-probe slopes of 3 or more polar materials": "3 个以上极性材料的开尔文探针斜率",
    "77 K phosphorescence 0–0 (T1) and fluorescence onset (S1) of the same films":
        "同一薄膜的 77 K 磷光 0–0 (T1) 与荧光起峰 (S1)",
    "the jobs of the built-in rate benchmark; own TRPL(T) and PLQY of the films":
        "内置速率基准集的计算作业；自测薄膜的变温 TRPL 与 PLQY",
    "measured absorption and PL spectra of the films (own measurement plan)": "薄膜的实测吸收与荧光光谱 (自测计划)",
    "PLQY and TRPL of the films": "薄膜的 PLQY 与 TRPL",
    "device stacks with measured EQE (left for after the film calibration)": "有实测 EQE 的器件结构 (放在薄膜校准之后)",
    "crystal-bench CIF_FOLDER --lambda-dir LAMBDA_FOLDER (ml-calib follows automatically)":
        "crystal-bench CIF_FOLDER --lambda-dir LAMBDA_FOLDER (自动接着做 ml-calib)",
    "bench-ref --dataset exp4 --results MY_RESULTS.csv (columns log10_mu_h, log10_mu_e), then ml-calib":
        "bench-ref --dataset exp4 --results MY_RESULTS.csv (列 log10_mu_h、log10_mu_e)，再做 ml-calib",
    "bench-ref --dataset mondal2021 --results MY_RESULTS.csv (column sigma_h)":
        "bench-ref --dataset mondal2021 --results MY_RESULTS.csv (列 sigma_h)",
    "bench-ref --dataset mondal2021 --results MY_RESULTS.csv (column IE_solid)":
        "bench-ref --dataset mondal2021 --results MY_RESULTS.csv (列 IE_solid)",
    "tg-calib with the tg-fit results of 5 or more materials with DSC Tg":
        "tg-calib：用 5 个以上有 DSC Tg 的材料的 tg-fit 结果",
    "theta-calib --ref MOL_theta.json=MEASURED ... (4 or more emitters with angle-resolved PL)":
        "theta-calib --ref MOL_theta.json=MEASURED ... (4 个以上有角分辨 PL 的发光分子)",
    "bench-ref --dataset scherer2024 --results MY_RESULTS.csv (column dn); exp-compare --nk for spectra":
        "bench-ref --dataset scherer2024 --results MY_RESULTS.csv (列 dn)；光谱用 exp-compare --nk",
    "bench-ref --dataset exp4 --results MY_RESULTS.csv (column gsp)":
        "bench-ref --dataset exp4 --results MY_RESULTS.csv (列 gsp)",
    "bench-ref --dataset exp4 --results MY_RESULTS.csv (columns T1, dEST)":
        "bench-ref --dataset exp4 --results MY_RESULTS.csv (列 T1、dEST)",
    "bench-gen BENCH_FOLDER, run the jobs, then bench-run BENCH_FOLDER --out bench":
        "bench-gen BENCH_FOLDER，运行作业后 bench-run BENCH_FOLDER --out bench",
    "RMS of log10(calc/exp)": "log10(计算/实验) 的均方根",
    "largest |calc − exp|": "最大 |计算 − 实验|",
    "k_RISC ranking: Spearman ": "k_RISC 排序：Spearman ",
})
ZH_EN_V2.update({
    "校准中心": "Calibration centre",
    "校准中心：全部性质的校准地图与校准状态": "Calibration centre: calibration map and status of all properties",
    "校准中心：14 个可预测性质 (单晶 / 薄膜迁移率、σ、IE/EA、Tg、取向、Δn、GSP、S1/T1/ΔE_ST、速率、光谱、PLQY、器件) 各由哪些命令预测、用哪些命令校准、软件内已有多少实测值、误差目标与还缺什么数据；扫描项目文件夹，自动汇总 crystal-bench、ml-calib、theta-calib、tg-calib、bench-ref、bench-run、risc-rank、exp-compare 的结果，给出每个性质的校准状态和下一步命令":
        "Calibration centre: for 14 predicted properties (crystal / film mobility, σ, IE/EA, Tg, orientation, Δn, GSP, "
        "S1/T1/ΔE_ST, rates, spectra, PLQY, devices) the commands that predict and calibrate them, the measured "
        "values already built in, the error target and the data still missing; a project folder is scanned and the "
        "results of crystal-bench, ml-calib, theta-calib, tg-calib, bench-ref, bench-run, risc-rank and exp-compare "
        "are collected into the calibration status of every property with the next command",
    "项目文件夹：扫描其中所有 JSON 结果；留空只显示校准地图":
        "Project folder: all JSON results in it are scanned; leave empty to show only the calibration map",
    "只看一个领域：transport 输运、film 薄膜、optics 光物理、device 器件":
        "Only one area: transport, film, optics (photophysics), device",
    "扫描文件夹时同时打印完整校准地图 (预测命令、校准命令、内置实测值、缺少的数据)":
        "Also print the full calibration map when a folder is scanned (prediction and calibration commands, built-in "
        "measured values, missing data)",
    "领域": "Area", "性质": "Property", "状态": "Status", "误差": "Error", "目标": "Target", "材料数": "Materials",
    "内置实测": "Built-in refs", "各性质的校准状态": "Calibration status of every property",
    " 个性质：已校准达标 ": " properties: calibrated within target ",
    "，未达标 ": ", above target ", "，只对比 ": ", compared only ", "，可直接运行 ": ", ready to run ",
    "，缺实测数据 ": ", measured data missing ",
})

# ---------------------------------------------------------------------------------------------- v2.12 film TADF / photo-bench
ZH_EN_V2.update({
    "\n物理基线：由实测 ΔE_ST 的 Marcus k_RISC (SOC ": "\nphysics baseline: Marcus k_RISC from the measured ΔE_ST (SOC ",
    " meV，所有分子相同)：半经验基线，用于在还没有计算结果时检验校准流程；正式使用请给 --calc (tadf / tadf-ens 的 k_RISC)":
        " meV, the same for all emitters): a semi-empirical baseline to test the calibration before calculations "
        "exist; for real use give --calc (k_RISC of tadf / tadf-ens)",
    "\n计算对实验 (": "\ncomputed vs measured (",
    "          SOC 逐位点变化 (变异系数 ": "          SOC varies from site to site (coefficient of variation ",
    "，平均 ⟨V²⟩ 保持为单分子值)": ", mean ⟨V²⟩ kept at the single-molecule value)",
    "          延迟部分拉伸指数：β = ": "          stretched exponential of the delayed part: β = ",
    " μs (可与实测 TRPL 的拉伸指数拟合直接比较；tadf-ens --exp-trpl 给出逐点对比)":
        " μs (directly comparable with a stretched-exponential fit of measured TRPL; tadf-ens --exp-trpl compares point "
        "by point)",
    "  k_RISC：按平均 ΔE_ST 代入 ": "  k_RISC: at the mean ΔE_ST ",
    "；各分子平均 ": "; mean over the molecules ",
    " (中位数 ": " (median ",
    "，几何平均 ": ", geometric mean ",
    ") s⁻¹；平均速率 / 代入值 = ": ") s⁻¹; mean rate / rate at the mean gap = ",
    "  共同时间窗 (": "  common time window (",
    " 点)：rms log10(实测/计算) = ": " points): rms log10(measured/computed) = ",
    "  各分子 k_RISC 68% 区间 ": "  k_RISC of the molecules, 68% range ",
    "，95% 区间 ": ", 95% range ",
    "  同一分子取多帧：帧间 (ps–ns) 的快涨落在一次 RISC (μs) 内被平均，分子之间的差别才是静态无序":
        "  several frames of the same molecule: fluctuations between frames (ps–ns) average out within one RISC event "
        "(μs); only the differences between molecules are static disorder",
    "  嵌入：半径 ": "  embedding: radius ",
    " Å 内主体与客体分子的中性 ESP 电荷作点电荷 (与 site-conf --embed 相同)":
        " Å, neutral ESP charges of the host and guest molecules as point charges (as site-conf --embed)",
    "；另写气相作业，用于分开构象与环境的贡献": "; gas-phase jobs as well, to separate the conformational and environment parts",
    "  延迟部分拉伸指数：β = ": "  stretched exponential of the delayed part: β = ",
    "  按实验方法从瞬态提取：k_RISC ": "  extracted from the transient as in experiments: k_RISC ",
    "  瞬态 PL (": "  transient PL (",
    "光激发": "optical excitation",
    "电激发 25/75": "electrical excitation 25/75",
    ")：τ_瞬时 ": "): τ_prompt ",
    " ns，τ_延迟 ": " ns, τ_delayed ",
    " μs (平均参数的单一分子 ": " μs (single molecule with the mean parameters ",
    " (延迟 ": " (delayed ",
    "  经 T2 的 RISC 占 ": "  RISC via T2: ",
    "  预测 ": "  prediction ",
    "：物理 ": ": physics ",
    " → 校准 ": " → calibrated ",
    " 区间)": " interval)",
    "  高斯分布解析值 ⟨k_RISC⟩ = ": "  analytic value for a Gaussian distribution ⟨k_RISC⟩ = ",
    " s⁻¹ (无序相当于在 4λk_BT 之外再加 2σ² 的展宽)": " s⁻¹ (disorder acts as an extra broadening 2σ² next to 4λk_BT)",
    " / 动态 ": " / dynamic ",
    "，静态 ": ", static ",
    " cm⁻¹ (变异系数 ": " cm⁻¹ (coefficient of variation ",
    " meV) 上平均的速率": " meV)",
    "ΔE_ST 分布 (": "rates averaged over the ΔE_ST distribution (",
    " meV；构象部分即气相的 σ": " meV; the conformational part is the gas-phase σ",
    " 个快照作业 (": " snapshot jobs (",
    " 个构型的 ⟨S1|H_SO|T1⟩ 打印为 0 (ORCA 只打印两位小数)：这些构型的直接 RISC 按 0 计，真实值小于 0.01 cm⁻¹；MR 分子的 "
    "RISC 主要经 T2，请保留 T2 列": " configurations have ⟨S1|H_SO|T1⟩ printed as 0 (ORCA prints two decimals): their "
                                   "direct RISC counts as 0, the true value is below 0.01 cm⁻¹; RISC of MR emitters "
                                   "goes mainly via T2, keep the T2 columns",
    " 或 run_snapshots.bat (可续算)；算完后：tadf-snap --read ": " or run_snapshots.bat (resumable); afterwards: "
                                                              "tadf-snap --read ",
    " 帧；": " frames; ",
    " 平均偏差 ": " mean deviation ",
    "，平均偏差 ": ", mean deviation ",
    " 条 (": " rows (",
    " 条)；各量条数：k_RISC ": "); rows per quantity: k_RISC ",
    " 条实测值，描述符 ": " measured values, descriptors ",
    " 条实测值，留一法)": " measured values, leave-one-out)",
    " 条，倒置能隙 ": ", inverted gap ",
    " 篇文献；A 级 ": " articles; grade A ",
    "、延迟寿命 ": ", delayed lifetime ",
    " 级 来源": " grade source",
    ")，3 倍以内 ": "), within ×3 ",
    "，3 倍以内 ": ", within ×3 ",
    "--disorder 的表格可带逐位点 SOC 列 (tadf-snap 的结果)；系综瞬态的延迟部分给出拉伸指数 β，并写出瞬态曲线":
        "the --disorder table may carry a SOC column per site (from tadf-snap); the delayed part of the ensemble "
        "transient gets a stretched exponent β, and the transient curve is written",
    "3 倍以内 / 区间": "within ×3 / interval",
    ": 不是 tadf 的结果 JSON (需要 dE_ST_eV 与 k_RISC)": ": not a tadf result JSON (needs dE_ST_eV and k_RISC)",
    ": 需要 S1、T1 列 (eV) 或 dEST 列": ": needs S1, T1 columns (eV) or a dEST column",
    "MR-TADF / 倒置能隙实验参考集与 k_RISC 校准": "MR-TADF / inverted-gap reference set and k_RISC calibration",
    "MR-TADF 与倒置能隙分子的实验参考集：峰位、FWHM、ΔE_ST、k_r、k_RISC、延迟寿命，每条注明文献、主体、浓度、温度与可信等级；"
    "计算对实验误差统计，用留一交叉验证学习 k_RISC 的系统偏差，新分子给出带区间的预测":
        "reference set of MR-TADF and inverted-gap emitters: peak, FWHM, ΔE_ST, k_r, k_RISC and delayed lifetime, each "
        "with article, host, concentration, temperature and grade; error statistics of computed vs measured values, "
        "systematic error of k_RISC learned with leave-one-out validation, predictions with intervals for new "
        "emitters",
    "MR：多重共振；INVEST：倒置能隙": "MR: multi-resonance; INVEST: inverted gap",
    "Marcus 半经验基线的 SOC / cm⁻¹": "SOC of the semi-empirical Marcus baseline / cm⁻¹",
    "Marcus 半经验基线的 λ / eV": "λ of the semi-empirical Marcus baseline / eV",
    "ORCA 方法行，默认 wB97X-D3 def2-SVP；SOC 用 TDA + DOSOC": "ORCA method line, default wB97X-D3 def2-SVP; SOC by TDA "
                                                          "+ DOSOC",
    "S1 辐射速率 / s⁻¹ (表格有 fosc 时按 f·E² 逐分子缩放)": "S1 radiative rate / s⁻¹ (scaled per molecule by f·E² when the "
                                                     "table has fosc)",
    "S1↔T1 重组能 / eV (默认取 --nominal 的值，否则 0.15)": "S1↔T1 reorganization energy / eV (default: from --nominal, "
                                                      "else 0.15)",
    "k_RISC：各分子平均": "k_RISC: mean over the molecules",
    "k_RISC：按实验方法从瞬态提取": "k_RISC: extracted from the transient as in experiments",
    "k_RISC：按平均 ΔE_ST 代入": "k_RISC: at the mean ΔE_ST",
    "optical：光激发 (S1)；electrical：电激发 (25% 单重态 + 75% 三重态)": "optical: optical excitation (S1); electrical: "
                                                                "electrical excitation (25% singlets + 75% triplets)",
    "tadf-snap 的表格、带 dEST (+ soc) 列的任意表格、film-sites JSON，或 sigma:mean=0.12,gap=0.03,soc=0.5":
        "table of tadf-snap, any table with dEST (+ soc) columns, a film-sites JSON, or sigma:mean=0.12,gap=0.03,soc=0.5",
    "ΔE_ST 分布平均速率与延迟荧光衰减": "rates averaged over the ΔE_ST distribution, delayed-fluorescence decay",
    "τ_延迟 (平均参数的单一分子)": "τ_delayed (single molecule with the mean parameters)",
    "τ_延迟 (系综)": "τ_delayed (ensemble)",
    "⟨τ⟩ (拉伸指数)": "⟨τ⟩ (stretched exponential)",
    "作业文件夹 (snap_xxxx/emb.inp、gas.inp、点电荷 .pc 与运行脚本)": "job folder (snap_xxxx/emb.inp, gas.inp, point "
                                                              "charges .pc and run scripts)",
    "光物理参考集：": "photophysics reference set: ",
    "分子 [主体]": "emitter [host]",
    "列出内置实验值、来源与可信等级": "list the built-in measured values, sources and grades",
    "发光分子 (客体) 的残基名": "residue name of the emitter (guest)",
    "另写同一几何的气相作业：环境部分 = 嵌入 − 气相": "also gas-phase jobs at the same geometry: environment part = "
                                               "embedded − gas",
    "只用最后 N 帧 (0：全部)": "use only the last N frames (0: all)",
    "同一分子 tadf 的结果 JSON：逐构型按 SOC² 与 Marcus 因子缩放它的速率 (保留完整振动计算)":
        "tadf result JSON of the same emitter: its rates scaled per configuration by SOC² and the Marcus factor (keeps "
        "the full vibronic calculation)",
    "学习 k_RISC 的系统偏差 (留一交叉验证)；没有 --calc 时用由实测 ΔE_ST 的 Marcus 半经验基线":
        "learn the systematic error of k_RISC (leave-one-out); without --calc a semi-empirical Marcus baseline from the "
        "measured ΔE_ST",
    "实测瞬态 PL (时间、计数)：拉伸指数与逐点 log 误差": "measured transient PL (time, counts): stretched exponent and "
                                                 "point-by-point log error",
    "峰/nm": "peak/nm",
    "嵌入 (点电荷环境)": "embedded (point-charge environment)",
    "平均速率是按平均 ΔE_ST 代入值的 ": "the mean rate is, relative to the rate at the mean ΔE_ST, ×",
    "快照上的激发态 (嵌入)": "excited states on the snapshots (embedded)",
    "快照表 / film-sites JSON": "snapshot table / film-sites JSON",
    "把平均 ΔE_ST 换成更准确的值 (如 dh-energies 的绝热值)，只保留分布的宽度":
        "replace the mean ΔE_ST by a more accurate value (e.g. the adiabatic value of dh-energies), keep only the width",
    "拉伸指数 β": "stretched exponent β",
    "掺杂薄膜的 MD 帧 (多帧 .gro)；同一分子取多帧才能分开快涨落与静态无序":
        "MD frames of the doped film (multi-frame .gro); several frames per molecule separate fast fluctuations from "
        "static disorder",
    "新分子：name,k_risc (计算值) 或 dEST_eV，medium，host_heavy": "new emitters: name,k_risc (computed) or dEST_eV, "
                                                             "medium, host_heavy",
    "构型数": "configurations",
    "标准差": "std. dev.",
    "模型 / 新分子": "model / new emitter",
    "每个分子只有一帧：全部涨落按静态处理 (非单指数程度的上限)；同一分子取多帧可以把快涨落平均掉":
        "one frame per molecule: all fluctuations treated as static (upper bound of the non-exponentiality); several "
        "frames per molecule average out the fast fluctuations",
    "每种残基：残基名=作业文件夹 (与 site-disorder 相同，需要中性 ESP 电荷)": "every residue: name=job folder (as "
                                                                     "site-disorder, needs neutral ESP charges)",
    "气相 (同一几何)": "gas phase (same geometry)",
    "点电荷环境的半径 / Å (0：只算气相)": "radius of the point-charge environment / Å (0: gas phase only)",
    "环境部分 (嵌入 − 气相，同一几何)：平均 ": "environment part (embedded − gas, same geometry): mean ",
    "生成作业需要 --gro、--species 与 --res (或用 --read 读取结果)": "writing jobs needs --gro, --species and --res (or "
                                                              "--read to read results)",
    "瞬态 PL": "transient PL",
    "类": "class",
    "考虑无序后再求平均的速率：k_RISC 随 ΔE_ST 指数变化，按平均 ΔE_ST 算出的速率不等于各分子速率的平均；同一分子的帧间快涨落先平均，"
    "分子之间作为静态系综，给出系综瞬态 PL、拉伸指数 β 与按实验方法提取的速率，并与实测 TRPL 逐点比较":
        "rates averaged after disorder: k_RISC depends exponentially on ΔE_ST, so the rate at the mean ΔE_ST is not the "
        "mean of the rates of the molecules; fast fluctuations between frames of one molecule are averaged first, "
        "the molecules form a static ensemble; ensemble transient PL, stretched exponent β and the rates extracted as "
        "in experiments, compared point by point with measured TRPL",
    "薄膜快照上的激发态：从主客体薄膜的 MD 帧取出每个发光分子，连同周围主体与客体分子的点电荷写成 ORCA TDA + 自旋–轨道耦合作业 "
    "(可另写同一几何的气相作业，把构象与环境的贡献分开)；算完后一步读出每个分子每一帧的 S1、T1、T2 与 SOC":
        "excited states on film snapshots: every emitter molecule of the MD frames of a host–guest film, with the point "
        "charges of the surrounding host and guest molecules, as ORCA TDA + spin–orbit coupling jobs (optionally also "
        "gas-phase jobs at the same geometry, to separate the conformational and environment parts); afterwards S1, "
        "T1, T2 and SOC of every molecule and frame in one step",
    "薄膜快照激发态 (嵌入 TDA + SOC)": "excited states on film snapshots (embedded TDA + SOC)",
    "薄膜无序与延迟荧光": "Film disorder and delayed fluorescence",
    "表中没有 SOC 列：所有构型用同一个 SOC (--soc)，只考虑 ΔE_ST 的分布": "no SOC column: one SOC (--soc) for all "
                                                                "configurations, only the ΔE_ST distribution counts",
    "表格没有 SOC 列时所有构型用的 SOC / cm⁻¹": "SOC for all configurations when the table has no SOC column / cm⁻¹",
    "覆盖率": "coverage",
    "计算值表：name[,host],k_risc,k_r,tau_d_us,peak_nm,fwhm_nm,dEST_eV": "computed values: "
                                                                    "name[,host],k_risc,k_r,tau_d_us,peak_nm,fwhm_nm,dEST_eV",
    "读取已算完的作业文件夹 → snapshots_states.csv (给 tadf-ens)": "read the finished job folder → snapshots_states.csv "
                                                             "(for tadf-ens)",
    "输出前缀 (JSON、瞬态曲线 CSV、图)": "prefix of the outputs (JSON, transient CSV, figure)",
    "输出前缀 (校准 JSON 与对角图)": "prefix of the outputs (calibration JSON and parity plot)",
    "速率按 tadf 结果缩放": "rates scaled from the tadf result",
    "量": "quantity",
    "值": "value",
    "平均": "mean",
    "随机取的发光分子数 (每一帧都是同一批分子；0：全部)": "number of emitter molecules drawn at random (the same in every "
                                                 "frame; 0: all)",
    "预测": "prediction",
    "，ΔE_ST 与 SOC 相关系数 ": ", correlation of ΔE_ST and SOC ",
    "，无 SOC": ", no SOC",
    "，没有 SOC": ", no SOC",
    "；SOC 均方根 ": "; SOC rms ",
    "；β < 0.9：明显非单指数，实验上用双指数拟合得到的 k_RISC 取决于拟合窗口":
        "; β < 0.9: clearly non-exponential, a k_RISC from a bi-exponential fit depends on the fit window",
    "；延迟荧光非单指数 (β = ": "; non-exponential delayed fluorescence (β = ",
    "；物理基线为由实测 ΔE_ST 的半经验 Marcus 速率": "; physics baseline: semi-empirical Marcus rate from the measured ΔE_ST",
    "；留一法 (log10 k_RISC)：": "; leave-one-out (log10 k_RISC):",
})
EN_ZH_V2.update({
    "Excited states of the emitters on MD snapshots of a host–guest film: embedded TDA + SOC jobs (point charges of the "
    "environment) per molecule and frame, then the table of S1, T1, T2, SOC for tadf-ens":
        "主客体薄膜 MD 快照上发光分子的激发态：每个分子每一帧的嵌入 TDA + SOC 作业 (环境点电荷)，再得到 S1、T1、T2、SOC 表供 "
        "tadf-ens 使用",
    "MD frames (multi-frame .gro) of the doped film": "掺杂薄膜的 MD 帧 (多帧 .gro)",
    "Measured photophysics of MR-TADF and inverted-gap emitters (peak, FWHM, k_r, k_RISC, delayed lifetime with "
    "article, host, temperature and grade); computed vs measured, and k_RISC calibration with intervals for new "
    "emitters": "MR-TADF 与倒置能隙发光分子的实测光物理 (峰位、FWHM、k_r、k_RISC、延迟寿命，附文献、主体、温度与等级)；"
                "计算对实验，以及 k_RISC 校准与新分子的预测区间",
    "RES=folder for every residue (as site-disorder: geometry and neutral ESP charges)":
        "每种残基 RES=文件夹 (与 site-disorder 相同：几何与中性 ESP 电荷)",
    "Rates of an emitter in a disordered film: k_RISC averaged over the distribution of ΔE_ST and SOC (not the rate at "
    "the mean gap), ensemble transient PL, stretched exponential of the delayed fluorescence, comparison with measured "
    "TRPL": "无序薄膜中发光分子的速率：在 ΔE_ST 与 SOC 分布上平均的 k_RISC (不是平均能隙处的速率)、系综瞬态 PL、延迟荧光的"
            "拉伸指数、与实测 TRPL 对比",
    "S1 radiative rate / s⁻¹ (scaled per molecule by f·E² when the table has fosc)":
        "S1 辐射速率 / s⁻¹ (表格有 fosc 时按 f·E² 逐分子缩放)",
    "S1–T1 SOC / cm⁻¹ for tables without a SOC column": "表格没有 SOC 列时的 S1–T1 SOC / cm⁻¹",
    "S1↔T1 reorganization energy / eV (default: from --nominal, else 0.15)": "S1↔T1 重组能 / eV (默认取 --nominal，否则 0.15)",
    "also the same geometry without point charges (conformational part vs environment part)":
        "另写同一几何、不带点电荷的作业 (区分构象部分与环境部分)",
    "auto: frames of one molecule are averaged (fast exchange), molecules form the static ensemble; static: every row is "
    "its own molecule; dynamic: everything averaged": "auto：同一分子的各帧先平均 (快交换)，分子之间构成静态系综；static："
                                                      "每行都是独立分子；dynamic：全部平均",
    "film periodicity in z, as site-disorder": "薄膜 z 方向周期，与 site-disorder 相同",
    "folder of the jobs (default tadf_snap)": "作业文件夹 (默认 tadf_snap)",
    "grades to use (A, AB)": "使用的等级 (A、AB)",
    "learn the systematic error of k_RISC (leave-one-out, intervals); without --calc a Marcus baseline from the measured "
    "ΔE_ST is used": "学习 k_RISC 的系统偏差 (留一法，预测区间)；没有 --calc 时用由实测 ΔE_ST 的 Marcus 基线",
    "list the reference values with their sources": "列出参考值及来源",
    "method line of the jobs": "作业的方法行",
    "molecules drawn for sigma:": "sigma: 抽取的分子数",
    "nominal coverage of the intervals": "预测区间的名义覆盖率",
    "number of emitter molecules (random, the same in every frame; 0: all)": "发光分子数 (随机，各帧相同；0：全部)",
    "prefix of the outputs (default photo_bench)": "输出前缀 (默认 photo_bench)",
    "prefix of the outputs (default tadf_ens)": "输出前缀 (默认 tadf_ens)",
    "processors per job": "每个作业的处理器数",
    "program of the jobs (orca: TDA with DOSOC; gaussian: energies only)": "作业程序 (orca：TDA + DOSOC；gaussian：只有能量)",
    "radius of the point-charge environment / Å (0: gas phase only)": "点电荷环境半径 / Å (0：只算气相)",
    "read the finished jobs of this folder → table": "读取该文件夹中已完成的作业 → 表格",
    "replace the mean ΔE_ST by this value / eV (e.g. the adiabatic value of dh-energies) and keep the spread":
        "把平均 ΔE_ST 换成此值 / eV (如 dh-energies 的绝热值)，保留分布宽度",
    "residue of the emitter in a film-sites JSON": "film-sites JSON 中发光分子的残基名",
    "table of tadf-snap (site, frame, S1, T1, T2, soc_s1t1, soc_s1t2, fosc), any table with dEST (+ soc) columns, a "
    "film-sites JSON, or sigma:mean=0.12,gap=0.03,soc=0.5,soc_rel=0.3":
        "tadf-snap 的表格 (site、frame、S1、T1、T2、soc_s1t1、soc_s1t2、fosc)、带 dEST (+ soc) 列的任意表格、film-sites "
        "JSON，或 sigma:mean=0.12,gap=0.03,soc=0.5,soc_rel=0.3",
    "table to write with --read (default <folder>/snapshots_states.csv)": "--read 写出的表格 (默认 <文件夹>/snapshots_states.csv)",
    "tadf JSON of the same emitter: its rates are scaled per configuration (keeps the full vibronic calculation); "
    "otherwise Marcus rates": "同一分子的 tadf JSON：逐构型缩放它的速率 (保留完整振动计算)；否则用 Marcus 速率",
    "temperature of the Marcus baseline when the row has none / K": "行中没有温度时 Marcus 基线的温度 / K",
    "time unit of --exp-trpl when the header does not say (ns, us, ms)": "--exp-trpl 表头未注明时的时间单位 (ns、us、ms)",
    "use the last N frames (0: all)": "使用最后 N 帧 (0：全部)",
    "write the reference set as CSV": "把参考集写成 CSV",
    "computed values: CSV name[,host],k_risc,k_r,tau_d_us,peak_nm,fwhm_nm,dEST_eV":
        "计算值：CSV name[,host],k_risc,k_r,tau_d_us,peak_nm,fwhm_nm,dEST_eV",
    "new emitters: CSV name,k_risc (computed) or dEST_eV, medium, host_heavy":
        "新分子：CSV name,k_risc (计算值) 或 dEST_eV、medium、host_heavy",
    "descriptors (default dEST_eV,film,host_heavy)": "描述符 (默认 dEST_eV,film,host_heavy)",
    "SOC of the Marcus baseline / cm⁻¹": "Marcus 基线的 SOC / cm⁻¹",
    "λ of the Marcus baseline / eV": "Marcus 基线的 λ / eV",
    "emitter class": "发光分子类别",
    "ORCA memory per core / MB": "ORCA 每核内存 / MB",
    "Gaussian memory": "Gaussian 内存",
    "singlet and triplet roots": "单重态与三重态根数",
    "statistics as JSON (with --read)": "统计结果写成 JSON (与 --read 一起)",
    "optical (S1) or electrical (25 %% S1, 75 %% T1)": "optical (S1) 或 electrical (25%% S1、75%% T1)",
    "measured transient PL (time, counts) to compare with": "用于对比的实测瞬态 PL (时间、计数)",
    "temperature / K": "温度 / K",
    "every n-th frame": "每隔 n 帧",
    "residue name of the emitter": "发光分子的残基名",
    "S1 non-radiative rate / s⁻¹": "S1 非辐射速率 / s⁻¹",
    "T1 decay to S0 (phosphorescence + non-radiative) / s⁻¹": "T1 到 S0 的衰减 (磷光 + 非辐射) / s⁻¹",
    "scale every SOC (e.g. a level-of-theory correction)": "所有 SOC 乘以此因子 (如理论级别校正)",
    "no rows match reference emitters (name column; same spelling as photo-bench --list)":
        "没有与参考分子匹配的行 (name 列；拼写与 photo-bench --list 相同)",
    "no molecule of residue {res} in the frames": "帧中没有残基 {res} 的分子",
    "{d}: no finished snapshot jobs (snap_*/emb.out or gas.out)": "{d}：没有已完成的快照作业 (snap_*/emb.out 或 gas.out)",
    "the --disorder table": "--disorder 表格",
})

# ---- v2.13.1 command tiers and merges
EN_ZH_V2.update({
    "angle-resolved table {t}: {d}D (columns {c})": "角分辨迁移率表格 {t}：{d} 维 (列 {c})",
    "note: '{old}' is superseded by '{new}'. It still runs and stays available, but new work should use the new "
    "command.": "注意：'{old}' 已被 '{new}' 取代。旧命令照常运行并会一直保留，新的计算请使用新命令。",
    "--table: need the columns d, theta (2D) or x, y, z (3D) besides Ve / Vh":
        "--table：除 Ve / Vh 外还需要 d、theta 列 (二维) 或 x、y、z 列 (三维)",
    "temperature / K (default 298.15; 300 with --table)": "温度 / K (默认 298.15；--table 时 300)",
    "angle-resolved mobility from a CSV table: columns name, d, theta, Ve, Vh → 2D; name, x, y, z, Ve, Vh, count → 3D "
    "(replaces mobility2d / mobility3d)":
        "由 CSV 表格计算角分辨迁移率：列 name、d、theta、Ve、Vh → 二维；name、x、y、z、Ve、Vh、count → 三维 "
        "(取代 mobility2d / mobility3d)",
    "--table: electron reorganization energy / eV": "--table：电子重组能 / eV",
    "--table: hole reorganization energy / eV": "--table：空穴重组能 / eV",
    "--table: tensor (random-walk tensor, default) or wen (published formula, for comparison)":
        "--table：tensor (无规行走张量，默认) 或 wen (文献公式，仅供对比)",
    "--table: figure file (2D polar plot or 3D surface with an .html of the same name)":
        "--table：图的文件名 (二维极坐标图，或三维曲面并写出同名 .html)",
})
ZH_EN_V2.update({
    "已被取代的旧命令": "Superseded commands",
    "显示已被取代的旧命令": "Show superseded commands",
    "迁移率：二维角分辨 (旧命令，已并入 mobility --table)": "Mobility: 2D angle-resolved (old command, now mobility --table)",
    "迁移率：三维各向异性 (旧命令，已并入 mobility --table)": "Mobility: 3D anisotropic (old command, now mobility --table)",
    "MD 形貌 → 位点能 → KMC (旧流程，已被薄膜迁移率流程取代)":
        "MD morphology → site energies → KMC (old workflow, replaced by the film mobility workflow)",
    "命令整合：角分辨迁移率并入 mobility --table (表中有 d、theta 列为二维，有 x、y、z 列为三维，自动判断)，mobility2d / mobility3d 保留为旧命令；菜单与模块总览中 ★ 标出主线命令，已被取代的旧命令默认隐藏 (视图 → 显示已被取代的旧命令)":
        "Command consolidation: angle-resolved mobility merged into mobility --table (columns d, theta → 2D, x, y, z → "
        "3D, detected automatically), mobility2d / mobility3d kept as old commands; main-path commands marked ★ in the "
        "menus and the module overview, superseded commands hidden by default (View → Show superseded commands)",
    "角分辨迁移率表格：name、d、theta、Ve、Vh → 二维；name、x、y、z、Ve、Vh、count → 三维 (取代 mobility2d / mobility3d)":
        "Angle-resolved mobility table: name, d, theta, Ve, Vh → 2D; name, x, y, z, Ve, Vh, count → 3D (replaces "
        "mobility2d / mobility3d)",
    "--table：电子重组能 (eV)": "--table: electron reorganization energy (eV)",
    "--table：空穴重组能 (eV)": "--table: hole reorganization energy (eV)",
    "--table：tensor 无规行走张量 (默认)；wen 文献公式 (仅供对比)":
        "--table: tensor = random-walk tensor (default); wen = published formula (for comparison only)",
    "--table：图的文件名 (二维极坐标图；三维时同时写出同名 .html)":
        "--table: figure file (2D polar plot; for 3D also an .html of the same name)",
})
# ---- v2.14 cif-audit, eht-scale-fit, crystal-bench --frontier/--disorder, ml-calib --cv group
ZH_EN_V2.update({
    "晶体结构体检：无序系综、孤对与近简并轨道、有效维数":
        "Crystal structure check: disorder ensemble, lone-pair and near-degenerate orbitals, effective dimensionality",
    "自适应 EHT 耦合缩放：按元素与接触距离拟合 DFT 二聚体":
        "Adaptive EHT coupling scale: fitted to DFT dimers by element and contact distance",
    "晶体结构体检：含无序的 CIF (噻吩翻转、氰基位置、环 N 半占据等) 不再只取主组分，而是按占有率把每种分子变体组合成二聚体系综，给出 ⟨J⟩、√⟨J²⟩ 和静态涨落；检查前线轨道是否为杂原子孤对 σ 轨道 (自动换成 π 轨道) 和近简并 π 轨道 (用有效耦合)；给出有效输运维数 D_eff 与建议；可导出最强二聚体的 Gaussian 校准作业":
        "Crystal structure check: disordered CIFs (thiophene flips, cyano positions, half-occupied ring N …) are no "
        "longer reduced to the main component; the molecular variants are combined by occupancy into a dimer ensemble "
        "with ⟨J⟩, √⟨J²⟩ and the static spread; the frontier orbitals are checked for heteroatom lone-pair σ orbitals "
        "(replaced by the π orbital) and near-degenerate π orbitals (effective coupling); effective transport "
        "dimensionality D_eff and advice; Gaussian calibration jobs of the strongest dimers can be exported",
    "默认启用前线轨道体检 (--frontier auto) 与无序系综 (--disorder auto)：跳跃用 √⟨J²⟩，瞬态局域化在热涨落上叠加静态涨落；结果表新增 D_eff 与骨架家族 (group) 列，机器学习校准默认按家族留一交叉验证 (--cv group)":
        "Frontier orbital check (--frontier auto) and disorder ensemble (--disorder auto) on by default: hopping uses "
        "√⟨J²⟩, transient localization adds the static spread to the thermal one; new table columns D_eff and core "
        "family (group); the ml-calib step leaves one family out by default (--cv group)",
    "--cv group：按骨架家族整组留出 (例如 5 个 BQQDI 衍生物一起留出) 评估和选择模型，避免同系物使误差偏乐观；--monotone 'D_eff:+' 约束岭回归系数的符号，使描述符只能按物理上合理的方向起作用":
        "--cv group: models judged and selected by leaving whole core families out (e.g. five BQQDI derivatives "
        "together), so that close relatives do not make the error look too small; --monotone 'D_eff:+' fixes the "
        "sign of ridge coefficients so that a descriptor only acts in the physically expected direction",
    "自适应 EHT 耦合缩放：ln(J_DFT/J_EHT) = a0 + Σ a_E ρ_E + b (d_min − 3.6 Å)，ρ_E 为前线 π 轨道在 S、N、O、F、Si 等元素上的权重，d_min 为最短重原子接触距离；按晶体整组留出交叉验证并与单一常数比较；拟合结果可直接用于 --eht-scale (也可用 --eht-scale adaptive)":
        "Adaptive EHT coupling scale: ln(J_DFT/J_EHT) = a0 + Σ a_E ρ_E + b (d_min − 3.6 Å), ρ_E the weight of S, N, O, "
        "F, Si … in the frontier π orbital, d_min the shortest heavy-atom contact; cross-validated by leaving whole "
        "crystals out and compared with one constant; the model is used directly with --eht-scale (or --eht-scale "
        "adaptive)",
    "一个 CIF 文件，或放有多个 CIF 的文件夹": "One CIF file, or a folder of CIF files",
    "耦合缩放：bench (默认)、adaptive 或 eht-scale-fit 写出的 JSON":
        "Coupling scale: bench (default), adaptive or the JSON written by eht-scale-fit",
    "次要无序组分的占有率至少为多少才计入系综 (默认 0.10)":
        "Smallest occupancy of a minor disorder component that enters the ensemble (default 0.10)",
    "为每个晶体耦合最强的几个二聚体写出 Gaussian 投影法作业 (含 calib.json)，算完后交给 eht-scale-fit":
        "Gaussian projection jobs of the strongest dimers of each crystal (with calib.json); when finished, give the "
        "folder to eht-scale-fit",
    "每个晶体导出的二聚体个数": "Dimers exported per crystal",
    "校准作业的泛函": "Functional of the calibration jobs",
    "校准作业的基组": "Basis set of the calibration jobs",
    "输出前缀 (CSV 与 JSON)": "Output prefix (CSV and JSON)",
    "cif-audit --export-calib 写出的文件夹，Gaussian 作业已算完 (有 fchk)":
        "Folder written by cif-audit --export-calib, Gaussian jobs finished (fchk files present)",
    "CSV：name、xyz (二聚体，A 在前)、n_a、J_hole、J_electron (DFT，meV)":
        "CSV: name, xyz (dimer, A first), n_a, J_hole, J_electron (DFT, meV)",
    "加入软件内置的四个稠环芳烃 B3LYP 基准二聚体": "Add the built-in B3LYP benchmark dimers of four fused hydrocarbons",
    "不拟合接触距离项 (b = 0)": "No contact-distance term (b = 0)",
    "元素系数向 0 收缩的强度 (数据少时保持碳氢值)":
        "Strength of the pull of the element coefficients towards 0 (keeps the hydrocarbon value when data are few)",
    "模型 JSON 文件名，可用于 crystal-bench / cif-audit / tlt / kmc 的 --eht-scale":
        "Model JSON file, usable as --eht-scale of crystal-bench / cif-audit / tlt / kmc",
    "auto：孤对 σ 轨道换成 π 轨道、近简并 π 轨道用有效耦合 (默认)；plain：与 2.13 及以前相同":
        "auto: lone-pair σ orbitals replaced by π orbitals, near-degenerate π orbitals give an effective coupling "
        "(default); plain: as in 2.13 and earlier",
    "auto：含无序的 CIF 按变体组成二聚体系综 (默认)；major：只取主组分":
        "auto: disordered CIFs give a dimer ensemble of the variants (default); major: main component only",
    "机器学习校准的交叉验证：group 按骨架家族整组留出 (默认)；loo 逐个留出":
        "Cross-validation of the ml-calib step: group = leave whole core families out (default); loo = one at a time",
    "loo 逐个留出；group 按 group / family 列整组留出 (同系物一起留出)":
        "loo = one at a time; group = leave whole groups of the group / family column out (relatives together)",
    "岭回归系数的符号约束，如 D_eff:+,sigma_over_J:-": "Sign constraints of the ridge coefficients, e.g. D_eff:+,sigma_over_J:-",
    "无序变体": "Disorder variants", "跳跃耦合变化": "Hopping coupling change", "所用轨道": "Orbital used",
    "轨道数": "Orbitals", " (孤对)": " (lone pair)", "晶体结构体检": "Crystal structure check",
    "条建议 (见输出中的 advice 行)：含无序、孤对轨道或准一维输运的晶体请用 crystal-bench 的默认设置":
        " advice item(s) (see the advice lines of the output): crystals with disorder, lone-pair orbitals or quasi-"
        "one-dimensional transport should be run with the default settings of crystal-bench",
    "共有 ": "",
    "未发现需要特别处理的无序、孤对轨道或近简并轨道": "No disorder, lone-pair or near-degenerate orbitals that need special care",
    "二聚体数": "Dimers", "k (碳氢)": "k (hydrocarbons)", "元素系数": "Element coefficients", "距离系数": "Distance coefficient",
    "自适应误差倍数": "Adaptive error factor", "常数误差倍数": "Constant error factor",
    "自适应 EHT 耦合缩放 (按晶体留出交叉验证)": "Adaptive EHT coupling scale (leave-one-crystal-out cross-validation)",
    "自适应缩放的交叉验证误差不小于单一常数：数据还不够，继续使用 bench":
        "The cross-validated error of the adaptive scale is not below that of one constant: not enough data yet, keep "
        "bench",
    "可用 --eht-scale <模型 JSON> 用于 crystal-bench、cif-audit、tlt、kmc":
        "Use --eht-scale <model JSON> in crystal-bench, cif-audit, tlt, kmc",
    "按家族留出 RMSE": "Leave-family-out RMSE",
    "留一交叉验证与按家族留出交叉验证": "Leave-one-out and leave-one-family-out cross-validation",
    "* 含无序的晶体：耦合按无序变体系综平均 (跳跃用 √⟨J²⟩，瞬态局域化叠加静态涨落)":
        "* disordered crystal: couplings averaged over the disorder variants (hopping √⟨J²⟩, transient localization "
        "with the static spread added)",
})
EN_ZH_V2.update({
    "disorder ensemble ({v}): hopping Σ⟨J²⟩ / ΣJ²(main) = {r:.2f}, largest static spread σ_st/J = {s:.2f}":
        "无序系综 ({v})：跳跃 Σ⟨J²⟩ / ΣJ²(主组分) = {r:.2f}，最大静态涨落 σ_st/J = {s:.2f}",
    "      D_eff {d}  family {g}  disorder {dis}  frontier {fr}": "      D_eff {d}  家族 {g}  无序 {dis}  前线轨道 {fr}",
    "\nleave-one-family-out cross-validation ({n} families; used for the model choice):":
        "\n按家族留出交叉验证 ({n} 个家族；用于选择模型)：",
    "  {m:<7s} MAE {mae:6.3f}  RMSE {rmse:6.3f}  within ×3 {w3:5.0%}  (RMSE {d:+.3f} vs leave-one-out)":
        "  {m:<7s} MAE {mae:6.3f}  RMSE {rmse:6.3f}  3 倍以内 {w3:5.0%}  (RMSE 比留一法 {d:+.3f})",
    "--cv group: {n} families ({g})": "--cv group：{n} 个家族 ({g})",
    "--cv group needs a column group (or family / scaffold) with at least two families: leave-one-out used":
        "--cv group 需要至少含两个家族的 group (或 family / scaffold) 列：改用留一法",
    "\n{f}: {sg}, Z = {z}, {n} atoms per molecule": "\n{f}：{sg}，Z = {z}，每个分子 {n} 个原子",
    "  disorder: none (or minor components below {m:.0%})": "  无序：无 (或次要组分低于 {m:.0%})",
    "  disorder: {k} variant(s) per molecule — {v}": "  无序：每个分子 {k} 种变体 — {v}",
    "  {c}: hopping Σ⟨J²⟩/ΣJ²(main) = {r:.2f}; largest σ_st/√⟨J²⟩ = {s:.2f}":
        "  {c}：跳跃 Σ⟨J²⟩/ΣJ²(主组分) = {r:.2f}；最大 σ_st/√⟨J²⟩ = {s:.2f}",
    " (lone pair)": " (孤对)",
    "  D_eff (effective number of coupled neighbours, scaled couplings): hole {h}, electron {e}":
        "  D_eff (有效耦合近邻数，缩放后的耦合)：空穴 {h}，电子 {e}",
    "  advice: {a}": "  建议：{a}",
    "  calibration dimers: {n} written to {d} (run the Gaussian jobs, then eht-scale-fit {root})":
        "  校准二聚体：{n} 个已写入 {d} (运行 Gaussian 作业后执行 eht-scale-fit {root})",
    "{n} dimers with DFT couplings ({m} crystals / molecules)": "{n} 个有 DFT 耦合的二聚体 ({m} 个晶体 / 分子)",
    "  {d}: no DFT result ({e})": "  {d}：没有 DFT 结果 ({e})",
    "           leave-one-crystal-out error factor: adaptive {f1}  vs one constant {f0}":
        "           按晶体留出的误差倍数：自适应 {f1}  对比单一常数 {f0}",
    "model written: {p} (use --eht-scale {p} in crystal-bench, cif-audit, tlt, kmc)":
        "模型已写入 {p} (在 crystal-bench、cif-audit、tlt、kmc 中用 --eht-scale {p})",
    "fchk missing": "缺少 fchk",
    "no heteroatom terms": "无杂原子项",
})
EN_ZH_V2.update({
    "CIF file or folder of CIF files": "CIF 文件或放有多个 CIF 的文件夹",
    "smallest occupancy of a minor disorder component that enters the ensemble":
        "次要无序组分进入系综所需的最小占有率",
    "folder for Gaussian dimer-projection jobs of the strongest dimers (one subfolder per crystal with calib.json) — "
    "input of eht-scale-fit": "耦合最强的二聚体的 Gaussian 投影法作业所在文件夹 (每个晶体一个子文件夹，含 calib.json)，"
                              "作为 eht-scale-fit 的输入",
    "with --export-calib: dimers per crystal": "配合 --export-calib：每个晶体导出的二聚体个数",
    "with --export-calib: DFT functional": "配合 --export-calib：DFT 泛函",
    "with --export-calib: basis set": "配合 --export-calib：基组",
    "prefix of the outputs (default <name>_audit or cif_audit)": "输出前缀 (默认 <名称>_audit 或 cif_audit)",
    "folder of cif-audit --export-calib jobs with finished Gaussian fchk files":
        "cif-audit --export-calib 的作业文件夹，Gaussian 已算完 (有 fchk 文件)",
    "CSV: name, xyz (dimer, A first), n_a, J_hole, J_electron (DFT, meV)":
        "CSV：name、xyz (二聚体，A 在前)、n_a、J_hole、J_electron (DFT，meV)",
    "add the four-hydrocarbon benchmark of the program paper": "加入软件论文中的四个稠环芳烃基准",
    "ridge pull of the element coefficients towards 0": "元素系数向 0 收缩的岭回归强度",
    "no contact-distance term (b = 0)": "不拟合接触距离项 (b = 0)",
    "name stored in the model": "写入模型的名称",
    "model JSON (default eht_scale_model.json)": "模型 JSON (默认 eht_scale_model.json)",
    "frontier orbitals: auto = check every molecule (a lone-pair σ HOMO/LUMO is replaced by the π orbital, "
    "near-degenerate π orbitals give an effective coupling), pi = π orbitals only, plain = HOMO/LUMO as before v2.14":
        "前线轨道：auto = 逐个分子检查 (孤对 σ 的 HOMO/LUMO 换成 π 轨道，近简并 π 轨道用有效耦合)；pi = 只用 π 轨道；"
        "plain = 与 v2.14 以前相同，直接用 HOMO/LUMO",
    "disordered CIFs: auto = ensemble of the disorder variants (hopping ⟨J²⟩, static spread added to the TLT "
    "disorder), major = main component only (as before v2.14)":
        "含无序的 CIF：auto = 无序变体系综 (跳跃用 ⟨J²⟩，静态涨落叠加到瞬态局域化的无序中)；major = 只取主组分 "
        "(与 v2.14 以前相同)",
    "smallest occupancy of a minor disorder component that enters the ensemble (default 0.10)":
        "次要无序组分进入系综所需的最小占有率 (默认 0.10)",
    "cross-validation of the ml-calib step: group = leave one family (BQQDI, ADT, BTBT …) out (default), loo = leave "
    "one crystal out": "机器学习校准的交叉验证：group = 按家族 (BQQDI、ADT、BTBT …) 整组留出 (默认)；loo = 逐个晶体留出",
    "sign constraints of the ml-calib ridge model, e.g. 'D_eff:+'": "机器学习校准岭回归的符号约束，如 'D_eff:+'",
    "cross-validation for the model choice: loo (leave one material out) or group (leave one family out; column group "
    "/ family / scaffold)": "选择模型用的交叉验证：loo (逐个材料留出) 或 group (按家族整组留出；group / family / "
                            "scaffold 列)",
    "sign constraints of ridge coefficients, e.g. 'D_eff:+,sigma_over_J:-' (a descriptor may only act in the given "
    "direction)": "岭回归系数的符号约束，如 'D_eff:+,sigma_over_J:-' (描述符只能按给定方向起作用)",
    "Crystal structure check before a mobility calculation: disorder variants as a dimer ensemble (⟨J⟩, √⟨J²⟩, static "
    "spread), frontier orbitals (lone-pair σ HOMO/LUMO, near-degenerate π orbitals, element weights), effective number "
    "of coupled neighbours D_eff, advice; optional Gaussian jobs of the strongest dimers for eht-scale-fit":
        "迁移率计算前的晶体结构体检：无序变体组成的二聚体系综 (⟨J⟩、√⟨J²⟩、静态涨落)，前线轨道 (孤对 σ 的 HOMO/LUMO、"
        "近简并 π 轨道、元素权重)，有效耦合近邻数 D_eff 与建议；可为 eht-scale-fit 写出最强二聚体的 Gaussian 作业",
    "Fit the adaptive EHT scale ln(J_DFT/J_EHT) = a0 + Σ a_E ρ_E + b (d_min − 3.6 Å) to DFT dimer couplings (element "
    "weights ρ_E of the frontier π orbital, shortest contact d_min), leave-one-crystal-out error against one constant "
    "factor": "按 DFT 二聚体耦合拟合自适应 EHT 缩放 ln(J_DFT/J_EHT) = a0 + Σ a_E ρ_E + b (d_min − 3.6 Å) (ρ_E：前线 π "
              "轨道的元素权重，d_min：最短接触距离)，给出按晶体留出的误差并与单一常数比较",
    ", adaptive (element- and distance-aware factor per dimer) or a model JSON of eht-scale-fit":
        "、adaptive (按元素与接触距离逐个二聚体给出因子) 或 eht-scale-fit 的模型 JSON",
})
EN_ZH_V2.update({
    "linear model has slope {a:.2f} ≤ 0 (it would invert the ranking of the physics model): not selected; check "
    "outliers (e.g. thin-film values in a single-crystal set) and the measured values":
        "线性模型斜率 {a:.2f} ≤ 0 (会把物理模型的排序颠倒)：不选用；请检查离群点 (例如单晶集合中混入的薄膜值) 与实测值",
})
EN_ZH_V2.update({
    "--eht-scale: not an eht-scale-fit model (JSON with kind = mobilis-eht-scale)":
        "--eht-scale：不是 eht-scale-fit 的模型 (需要 kind = mobilis-eht-scale 的 JSON)",
    "eht-scale-fit: no dimers with DFT couplings (give a folder of cif-audit --export-calib jobs, --table or --builtin)":
        "eht-scale-fit：没有带 DFT 耦合的二聚体 (请给出 cif-audit --export-calib 的作业文件夹、--table 或 --builtin)",
})

# ---- v2.14.1 diagnose --eht-scale, new default EHT scale (19 crystals)
ZH_EN_V2.update({
    "EHT 耦合缩放": "EHT coupling scale",
    "bench = 19 个晶体 B3LYP 校准 (k_h 2.27, k_e 2.67)；hc4 = 2.14.0 及以前 (2.87 / 2.14)；也可填 'k_h,k_e' 或模型 JSON 路径":
        "bench = 19-crystal B3LYP calibration (k_h 2.27, k_e 2.67); hc4 = 2.14.0 and earlier (2.87 / 2.14); or "
        "'k_h,k_e' or the path of a model JSON",
    "耦合缩放：bench (默认，k_h 2.27、k_e 2.67，19 个晶体 B3LYP 校准)、hc4 (2.14.0 及以前的 2.87 / 2.14)、adaptive、'k_h,k_e' 或 eht-scale-fit 写出的 JSON":
        "Coupling scale: bench (default, k_h 2.27, k_e 2.67, 19-crystal B3LYP calibration), hc4 (2.87 / 2.14 of 2.14.0 "
        "and earlier), adaptive, 'k_h,k_e' or the JSON written by eht-scale-fit",
    "耦合缩放：bench (默认，k_h 2.27、k_e 2.67，19 个晶体 B3LYP 校准)、hc4 (2.14.0 及以前的 2.87 / 2.14)、自己校准的 'k_h,k_e' 或 eht-scale-fit 写出的 JSON；推荐命令与 --uq 误差模型随之调整":
        "Coupling scale: bench (default, k_h 2.27, k_e 2.67, 19-crystal B3LYP calibration), hc4 (2.87 / 2.14 of 2.14.0 "
        "and earlier), your own 'k_h,k_e' or the JSON written by eht-scale-fit; the recommended commands and the --uq "
        "error model follow it",
    "EHT 耦合缩放改用 19 个晶体 (45 个校准二聚体 + 4 个稠环芳烃) 的 B3LYP 校准：空穴 k_h 2.27、电子 k_e 2.67 (以前 2.87 / 2.14，含硫分子空穴偏高、电子普遍偏低约 0.64 倍)；新选项 --eht-scale (bench / hc4 / 自己校准的 k_h,k_e / 模型 JSON)，推荐的 kmc、tlt 命令带上同一缩放，--uq 误差模型随之平移；诊断窗口可直接选择":
        "EHT coupling scale from the B3LYP calibration of 19 crystals (45 calibration dimers + 4 fused hydrocarbons): "
        "k_h 2.27, k_e 2.67 (before 2.87 / 2.14: holes of sulfur-containing molecules too high, electrons about 0.64× "
        "too low); new option --eht-scale (bench / hc4 / your own k_h,k_e / model JSON); the recommended kmc and tlt "
        "commands carry the same scale and the --uq error model is shifted with it; selectable in the diagnosis window",
    "内置自适应模型 (--eht-scale adaptive) 改为 19 个晶体的拟合；crystal-bench、cif-audit 的 bench 随默认常数更新，hc4 复现 2.14.0 的结果":
        "Built-in adaptive model (--eht-scale adaptive) refitted on 19 crystals; bench in crystal-bench and cif-audit "
        "follows the new default factors, hc4 reproduces the results of 2.14.0",
})
EN_ZH_V2.update({
    "scale of the built-in EHT couplings: 1 (default, unscaled), bench (k_h = 2.27, k_e = 2.67 from the 19-crystal "
    "B3LYP calibration, as in diagnose), hc4 (2.87 / 2.14, the four-hydrocarbon factors before v2.14.1), one number "
    "or 'k_h,k_e' from your own DFT calibration":
        "内置 EHT 耦合的比例因子：1 (默认，不缩放)、bench (k_h = 2.27、k_e = 2.67，来自 19 个晶体的 B3LYP 校准，与 "
        "diagnose 相同)、hc4 (2.87 / 2.14，v2.14.1 以前的四个稠环芳烃因子)、一个数，或自己 DFT 校准得到的 'k_h,k_e'",
    "scale of the built-in EHT couplings: bench (default: k_h = 2.27, k_e = 2.67 from the 19-crystal B3LYP "
    "calibration), hc4 (2.87 / 2.14, as before v2.14.1), one number or 'k_h,k_e' from your own DFT calibration, or an "
    "eht-scale-fit model JSON / adaptive (its hydrocarbon factor exp(a0) is used); the --uq error model is shifted by "
    "ln(k / k_bench)":
        "内置 EHT 耦合的比例因子：bench (默认：k_h = 2.27、k_e = 2.67，来自 19 个晶体的 B3LYP 校准)、hc4 (2.87 / 2.14，"
        "与 v2.14.1 以前相同)、一个数，或自己 DFT 校准得到的 'k_h,k_e'，或 eht-scale-fit 的模型 JSON / adaptive (使用其碳氢"
        "因子 exp(a0))；--uq 的误差模型按 ln(k / k_bench) 平移",
    ": use 1, bench, hc4, adaptive, one number, 'k_h,k_e' or a model JSON":
        "：可用 1、bench、hc4、adaptive、一个数、'k_h,k_e' 或模型 JSON",
    " (default, 19-crystal B3LYP calibration)": " (默认，19 个晶体 B3LYP 校准)",
    " (four-hydrocarbon factors before v2.14.1)": " (v2.14.1 以前的四个稠环芳烃因子)",
    ", default)": "，默认)",
    "eht-scale model: diagnose uses its hydrocarbon factor exp(a0) for every pair":
        "eht-scale 模型：diagnose 对所有二聚体使用其碳氢因子 exp(a0)",
    "  J and σ above are EHT × k; tlt, kmc and ceds use the unscaled EHT couplings unless --eht-scale is given "
    "(bench = the default k here). The σ_J/|J| in the commands does not depend on k.":
        "  以上 J 与 σ 为 EHT × k；tlt、kmc、ceds 不给 --eht-scale 时用未缩放的 EHT 耦合 (bench = 这里的默认 k)。"
        "命令中的 σ_J/|J| 与 k 无关。",
})

ZH_EN_V2.update({
    "科学计算质量检查与结果追踪": "Scientific quality checks and run records",
    "迁移率配置或结果 JSON 文件": "Mobility configuration or result JSON file",
    "发现复核项时也返回非零退出码": "Exit with a nonzero status for review findings too",
    "质控报告前缀（生成 .qc.json 和 .qc.html）": "QC output prefix (.qc.json and .qc.html)",
    "KMC 随机种子": "KMC random seed",
    "KMC 结果 JSON 文件": "KMC result JSON file",
    "计算前检查": "Preflight",
    "导出质控报告…": "Export QC report…",
    "检查已有结果…": "Check existing results…",
    "请先检查输入或运行计算": "Check inputs or run a calculation first",
})
EN_ZH_V2.update({"QC output collision": "质控报告与输入或结果文件重名"})
QC_ZH = {
    "Disconnected network or dropped pairs. Review cutoffs and the largest connected component.": "网络不连通或部分分子对已丢弃。请检查截断距离与最大连通分量。",
    "Weighted path probabilities do not sum to one. Verify multiplicities and rates.": "加权路径概率之和偏离 1。请检查等价近邻数和速率。",
    "Negative field mobility estimate. Check field direction and repeat with more trajectories.": "场迁移率估算为负。请核对电场方向并增加轨迹数复算。",
    "pass": "检查通过", "review": "建议复核", "error": "存在错误",
    "Scientific quality checks": "科学计算质量检查", "Measured and derived values": "检查指标",
    "Review thresholds": "复核阈值", "Run record": "计算记录",
    'Unsupported or incomplete record. Check the file type and required fields.': '记录不完整或格式不支持。请检查文件类型和必填字段。',
    'Invalid parameter. Check the value, units and numeric range.': '参数无效。请检查数值、单位和取值范围。',
    'No active coupling. Check the energy units and selected orbitals.': '没有非零耦合。请检查能量单位和轨道选择。',
    'Path vectors span fewer directions than requested. Check the dimension and neighbours.': '路径向量张成的空间低于指定维数。请检查维数和近邻范围。',
    'Transport crossover. Compare hopping and TLT and verify dominant couplings.': '输运处于过渡区。请核对主导耦合，并比较跳跃模型与 TLT。',
    'Strong coupling. Check dynamic disorder and compare TLT before using hopping results.': '强耦合区。使用跳跃模型结果前请检查动态无序并对照 TLT。',
    'Several directions contribute. Verify secondary couplings and compare hopping with TLT.': '多个方向同时贡献耦合。请复核次强路径，并比较跳跃与瞬态局域化模型。',
    'J exceeds twice the thermal energy. Check the localization assumption.': '最大耦合超过两倍热能。请检查载流子局域化假设。',
    'Nonfinite or unphysical result. Inspect the source calculation before use.': '结果非有限或超出物理范围。请检查原始计算。',
    'Mobility tensor failed symmetry or positivity checks. Inspect units and paths.': '迁移率张量未通过对称性或半正定性检查。请检查单位和路径。',
    'Incomplete crystal graph. Recompute all reference molecules and check the cutoff.': '晶体网络不完整。请检查截断距离并补算所有参考分子。',
    'Simulation incomplete. Inspect the event limit and site energy distribution.': '模拟未完成。请检查事件数上限和位点能分布。',
    'No sampling error estimate. Repeat with independent seeds.': '无法估计相对采样误差。请更换随机种子重复计算。',
    'Large relative standard error. Increase walkers and repeat with independent seeds.': '相对标准误较大。请增加轨迹数并用独立随机种子复算。',
    'Few effectively occupied sites. Compare larger cells and the extrapolation range.': '有效占据位点偏少。请扩大模拟体系并检查外推范围。',
    'The last MSD drops to zero. Inspect the sampling endpoint and repeat the run.': '末端均方位移突然归零。请检查采样终点并复算。',
    'The zero-field estimate differs from the network solution by over three reported standard errors.': '零场估算值与网络解相差超过三个报告标准误。请增加采样并复核。',
    'Failed quantum chemistry step. Check optimization and termination before reuse.': '量化计算步骤失败或缺失。请核对优化结果和正常终止标志。',
    'Review warnings from the original calculation.': '请复核原始计算警告。',
    'Quantum yield outside [0,1]. Check rate signs, loss channels and units.': '量子产率超出 [0,1]。请核对速率符号、损失通道和单位。',
    'Emission components do not sum to the total yield. Check normalization.': '各发光分量之和与总产率不符。请核对归一化。',
    'Nonfinite or nonpositive lifetime. Check for a non-decaying state.': '寿命非有限或非正。请检查是否存在不衰减态。',
    'Checks cover supplied data only. They do not validate experimental accuracy.': '检查范围限于所提供的数据，无法据此确认与实验的一致性。',
}

ZH_EN_V2.update({
    "基准验证与不确定性量化":"Benchmark validation and uncertainty quantification",
    "实验与模型迁移率 CSV 表":"CSV of measured and predicted mobilities",
    "用于参数传播的迁移率配置 JSON":"Mobility JSON for input propagation",
    "同时计算 Marcus-LZ 的有效频率（cm⁻¹）":"Effective frequency for additional Marcus-LZ calculation (cm⁻¹)",
    "耦合的相对标准差（默认 0.1）":"Relative SD of coupling (default 0.1)",
    "重组能的相对标准差（默认 0.1）":"Relative SD of reorganization energy (default 0.1)",
    "温度的相对标准差（默认 0）":"Relative SD of temperature (default 0)",
    "每项重采样或传播次数":"Draws per bootstrap or propagation",
    "验证随机种子":"Validation random seed",
    "验证报告输出前缀":"Output prefix for validation",
})
EN_ZH_V2.update({"CSV: no comparable rows":"CSV 无可对比数据", "duplicate name / carrier":"材料与载流子组合重复"})
VALIDATION_ZH = {
    "Mobility benchmark and uncertainty":"迁移率基准验证与不确定性量化",
    "Matched":"纳入材料记录","Families":"骨架组","Excluded":"排除记录","Reference":"参考数据",
    "Crystal catalog":"内置晶体实验参考库","Common observations":"同一组样本的模型表现",
    "Observations":"逐项对照","Paired differences (A minus B)":"配对误差差值（A 减 B）",
    "Input propagation":"参数传播与局部敏感性","Run record":"复现记录",
    "Raw log errors use log10(model/experiment). Factor is 10 raised to mean absolute log error. LOFO fits only a log offset outside each held-out family. Input models may already be fitted.":
    "原始对数误差为 log₁₀(模型值/实验值)。factor 为 10 的平均绝对对数误差次方。LOFO 每次留出一个骨架组，仅用其余组估计对数偏移。输入模型本身可能已经拟合过这些材料。",
    "95% percentile intervals resample whole families. Fewer than three families suppress intervals. Small panels are exploratory. Experimental spreads are descriptive only.":
    "95% 置信区间按骨架组整体重采样，取百分位数。少于 3 组时不报告区间。小样本结果仅供探索。实验离散度仅作描述。",
    "Independent mean-one lognormal multipliers scale all couplings together, reorganization energy and temperature. Shared draws across models. S is local log elasticity. The central 95% range excludes model discrepancy.":
    "耦合、重组能、温度分别使用均值为 1 的独立对数正态乘子。所有路径共享耦合乘子，模型使用相同抽样。S 为局部对数弹性。中间 95% 传播区间未计入模型偏差。",
    "name":"材料","model":"模型","carrier":"载流子","source":"来源","method":"测量方法","direction":"方向","group":"骨架组","eligible":"默认纳入","nominal":"标称值","median":"中位数","reason":"原因","line":"行号","within3":"三倍内比例","factor":"误差倍数",
    "Predicted versus measured":"计算值与实验值对照","Measured":"实验值","Predicted":"计算值",
    "Check the carrier, temperature and direction against the original measurement before interpreting agreement.":"解读吻合程度前，请对照原始测量核查载流子、温度与方向。",
}

ZH_EN_V2.update({
    "K 标志，先核实主耦合并比较两模型":"Flag K: verify the dominant coupling and compare models",
    "多方向网络需复核，比较跳跃与 TLT":"Review the network and compare hopping with TLT",
    "无额外提示":"No additional flag","网络诊断不可用":"Network unavailable",
    "过渡区":"Intermediate window","高比值区":"Upper window","导出网络报告":"Export network report",
    "请先运行新版诊断":"Run a new diagnosis first",
})
EN_ZH_V2.update({
    ": check fragment sizes":"：请检查片段大小",
    ": composition, duplicate group or coupling error":"：元素组成、重复组或耦合值错误",
    ": expected one contact fingerprint match, found ":"：应有唯一接触指纹匹配，实际匹配数 ",
    "CSV: name,carrier,lam (eV)":"CSV 字段为 name、carrier、lam (eV)",
    "Check crystal name and carrier: ":"请检查晶体名称和载流子：",
    "Check name and carrier on line ":"请检查名称和载流子，行号 ",
    "Expected relative XYZ below the coupling table":"请使用耦合表目录内 XYZ 的相对路径",
    "Flag K outside hopping range on line ":"K 标志超出跳跃区间，行号 ",
    "Invalid ratio or flag on line ":"比值或标志无效，行号 ",
    "No dimers within cutoff":"截断距离内没有二聚体",
    "Wrong number of fields at line ":"字段数错误，行号 ",
    "duplicate edge, on-site term or non-finite coupling":"重复路径、原位项或耦合非有限值",
    "empty periodic graph":"周期图为空",
    "incomplete or inconsistent reciprocal neighbours":"反向邻居缺失或不一致",
    "invalid collective uncertainty parameters":"网络不确定性参数无效",
    "invalid periodic edge or missing coupling":"周期路径无效或缺少耦合",
    "invalid uncertainty inputs":"不确定性输入无效",
    "positive finite T, cutoff and reorganization energies required":"温度、截断距离和重组能应为有限正数",
    "positive lambda, temperature and site count required":"重组能、温度和位点数应为正",
    "check the assumption of confinement to one molecule between thermal fluctuations":"请复核热涨落之间载流子局限于单个分子的假设",
    "Several paths span a periodic network. Verify secondary couplings and compare hopping with TLT.":"多条路径形成周期网络。请复核次强耦合并比较跳跃与 TLT。",
    "Periodic rank depends on the retained edges. Check weaker paths.":"周期维数对阈值敏感，请检查较弱路径。",
    "Screening only. Shared-scale sensitivity is not a probability of delocalization.":"仅供筛查。共同缩放下的敏感性不能解释为离域概率。",
})
EN_ZH_V2["compare with tlt "] = "对照 tlt "

EN_ZH_V2.update({'Zero-field mobility uncertainty and evidence grade': '零场迁移率不确定性', 'Independent morphology convergence': '独立形貌统计收敛', 'Outer reorganization energy from equilibrium contacts': '外重组能与来源', 'Carrier': '载流子', 'Output prefix': '输出前缀', 'film-network JSON': '网络结果', 'GDM sensitivity ± meV': '无序扰动幅度', 'film-setup seeds.json': '独立形貌清单', 'Relative network JSON in each folder': '各目录中的网络文件名', 'Fractional tolerance': '相对容差', 'Site energies CSV': '位点能', 'Neighbour pairs CSV': '近邻对', 'Minimum contact frames': '最少接触帧数', 'Declared site geometry': '声明位点几何来源', 'Use equilibrium rigid QM sites to estimate outer lambda from contacts. Requires --lam': '确认平衡刚性位点并自动计算外重组能'})

# v2.24.2
EN_ZH_V2.update({
    "Temperature of the equilibrium MD used by --outer-auto / K, independent of the transport temperature":"--outer-auto 所用平衡 MD 的温度 (K)，与输运温度无关",
    "[note] site energies use MD coordinates (flexible molecule): lambda_out also counts intramolecular vibrations, an upper bound":"注意：位点能使用 MD 坐标 (柔性分子)，λ_out 含分子内振动，只能作上限",
    "lambda_out from an MD ensemble at":"λ_out 取自平衡 MD，温度",
    "K (--outer-temperature)":"K (--outer-temperature)",
    "MOBILIS_MD_THREADS must be a positive integer":"MOBILIS_MD_THREADS 应为正整数",
})

EN_ZH_V2.update({                                             # v2.25: multi-resonance TADF tools
    "several molecules and functionals at once: a CSV (columns molecule, method, s0, s1, t1, optional basis, dest_calc / eV (tabulated ΔE_ST in place of outputs), dest_exp / eV, k_exp / s⁻¹, soc, series) or a folder of outputs named molecule_S1geom_method; gives ΔE_ST per method, differences between methods, errors against experiment and gaps that are inverted with some methods only":
        "一次比较多个分子和多个泛函：CSV 表 (列 molecule、method、s0、s1、t1，可选 basis、dest_calc / eV (直接给出的 ΔE_ST，代替输出)、dest_exp / eV、k_exp / s⁻¹、soc、series)，或装有 分子_S1geom_方法 这类命名的输出的文件夹；给出每种方法的 ΔE_ST、方法间差值、相对实验的误差，以及只在部分方法下倒置的能隙",
    "with --methods: name of the high-level method in the table; the vertical energies of the others are compared with it":
        "与 --methods 合用：表中高精度方法的名称，其他方法的竖直激发能与它比较",
    "with --methods: figures of calculated against measured ΔE_ST and of the levels at the S1 and T1 geometries (first method solid, second dashed)":
        "与 --methods 合用：画计算与实测 ΔE_ST 对比图，以及 S1、T1 构型上的能级图 (第一种方法实线，第二种虚线)",
    "write the triplets followed by their character from the S1 to the T1 geometry as E_T1, E_T2 … (default: by energy order at each geometry)":
        "把按电子态性质从 S1 构型追踪到 T1 构型的三重态写成 E_T1、E_T2 … (默认按各构型上的能量顺序)",
    "wavefunction (fchk or Molden file) of the single point at the S1 geometry: triplets are followed by wavefunction overlaps instead of configurations":
        "S1 构型单点的波函数 (fchk 或 Molden 文件)：用波函数重叠代替组态来追踪三重态",
    "wavefunction of the single point at the T1 geometry":
        "T1 构型单点的波函数",
    "energies.json to write; with --methods the prefix of the outputs (default dh_methods)":
        "写出的 energies.json；与 --methods 合用时是输出文件的前缀 (默认 dh_methods)",
    "Double-hybrid (D) correction split into v(ext), v(int), v(3) and u for singlets and triplets, with the singlet − triplet difference: where an inverted gap comes from":
        "把双杂化 (D) 校正拆成 v(ext)、v(int)、v(3)、u 四项，单重态、三重态及两者之差分别给出：看倒置能隙来自哪一项",
    "ORCA double-hybrid TDA outputs with triplets, NAME=file or file; or the CSV table / the folder of dh-energies --methods":
        "含三重态的 ORCA 双杂化 TDA 输出，名称=文件 或 文件；也可给 dh-energies --methods 用的 CSV 表或文件夹",
    "with a table or folder: geometry of the outputs to split":
        "给表或文件夹时，拆分哪个构型上的输出",
    "triplet compared with S1: the lowest one, or the one with the largest HOMO→LUMO weight":
        "与 S1 比较的三重态：最低的，或 HOMO→LUMO 权重最大的",
    "states listed per multiplicity":
        "每种多重度列出的态数",
    "prefix of the JSON, CSV and figure (PNG and PDF)":
        "JSON、CSV 和图 (PNG 与 PDF) 的前缀",
    "Check double-hybrid excited-state inputs before submission: functional names, electrons and multiplicity, size of the (ia|jb) file against the free disk, time estimate, doubled extensions, lock and scratch files of earlier runs":
        "提交前检查双杂化激发态输入：泛函名拼写、电子数与多重度、(ia|jb) 文件大小与剩余磁盘、用时估计、重复扩展名、上次运行留下的锁文件和临时文件",
    "ORCA input files (.inp) or folders":
        "ORCA 输入文件 (.inp) 或文件夹",
    "folder where the scratch files are written (default: folder of the input)":
        "写临时文件的文件夹 (默认与输入相同)",
    "finished ORCA double-hybrid output of this computer, used to scale the time estimate":
        "本机已完成的 ORCA 双杂化输出，用来标定用时估计",
    "JSON file with the result of the check":
        "JSON 报告",
    "Compare two triplet minima (UKS optimization of T1 and TD optimization of a triplet root): RMSD, character at every step, and the lower one from single points of one method":
        "比较两个三重态极小点 (T1 的 UKS 优化与三重态根的 TD 优化)：RMSD、逐步的电子态性质，并用同一方法的单点判断哪个更低",
    "table file (CSV) with the columns molecule, uks, td, sp_uks, sp_td: all molecules at once, instead of --mol":
        "表格文件 (CSV)，列 molecule、uks、td、sp_uks、sp_td：一次给出全部分子，代替 --mol",
    "NAME UKS_OPT TD_OPT [SP_AT_UKS SP_AT_TD]: the two optimization outputs and, for the energy decision, single points of one method at both geometries; repeat for each molecule":
        "名称 UKS优化输出 TD优化输出 [UKS构型单点 TD构型单点]：两个优化输出；要判断能量高低，再给两个构型上同一方法的单点；每个分子写一次",
    "Share of the unpaired electron of an anion or cation on the core and on each substituent (Löwdin and Mulliken spin populations): is the ion localized on one side?":
        "阴离子或阳离子的未成对电子在母核和各取代基上的占比 (Löwdin 与 Mulliken 自旋布居)：离子是否局域在一侧",
    "fchk or output of the ion, LABEL=file or file":
        "离子的 fchk 或输出，标签=文件 或 文件",
    "fragments NAME=atoms, e.g. core=1-30 left=31-60 right=61-90 (default: ring core and substituents found automatically)":
        "片段 名称=原子号，如 core=1-30 left=31-60 right=61-90 (默认自动识别环状母核和取代基)",
    "Four-panel figure of the carrier properties of a series: reorganization energies, IP and EA, one-sidedness of the ions, polarizability":
        "系列分子载流子性质四联图：重组能、IP 与 EA、离子的单侧局域性、极化率",
    "CSV with one row per molecule (columns: see --template)":
        "每行一个分子的 CSV (列见 --template)",
    "write an empty table with all columns to this file":
        "把含全部列名的空表写到这个文件",
    "figure (PNG; a PDF is written next to it)":
        "图 (PNG，同时写一份 PDF)",
    "JSON of dh-energies --methods instead of --mol: every functional is ranked, triplets by character, SOC assigned to them by the overlap of the configurations":
        "dh-energies --methods 写出的 JSON，代替 --mol：每种泛函各排一次序，三重态按性质追踪，SOC 按组态重叠对应",
    "with --methods: SOC outputs NAME=file (default: column soc of the table)":
        "与 --methods 合用：SOC 输出 名称=文件 (默认取表中 soc 列)",
    "with --methods: only the molecules of this series (column series)":
        "与 --methods 合用：只取这个系列的分子 (series 列)",
    "molecules shown but not counted in ρ, NAME=reason":
        "显示但不计入 ρ 的分子，名称=原因",
    "shift E(S1) of all molecules from MIN to MAX in steps (default 0 0.3 0.05) and follow ρ":
        "把所有分子的 E(S1) 从 MIN 到 MAX 逐步平移 (默认 0 0.3 0.05)，看 ρ 如何变化",
    "random error of E(S1) / eV, independent for every molecule: distribution of ρ (Monte Carlo)":
        "E(S1) 的随机误差 / eV，各分子相互独立：给出 ρ 的分布 (Monte Carlo)",
    "figures: ρ against the shift, measured k_RISC against ΔE_ST, shares of the T1, T2, T3 channels":
        "画图：ρ 随平移的变化、实测 k_RISC 对 ΔE_ST、T1、T2、T3 通道占比",
    "loss waterfall of every emitter: 100%% × γ × χ × Φ_PL × η_out":
        "每个发光体的损失瀑布图：100%% × γ × χ × Φ_PL × η_out",
    "second figure: energy of every state at every step coloured by its overlap with the reference state (--ref, else the root followed at the first step)":
        "第二张图：每一步每个态的能量，按与参考态 (--ref，否则为第一步所跟踪的根) 的重叠着色",
})

EN_ZH_V2["with --figure: line of text under the figure of calculated against measured ΔE_ST, e.g. the source of the numbers"] = "与 --figure 合用：写在计算–实测 ΔE_ST 图下方的一行说明，如数据来源"

# v2.26.3 job packages
EN_ZH_V2.update({
    "Pack calculations that run for hours on another computer into one folder: MD (bulk-setup / film-setup folders), Gaussian inputs or any Mobilis command, with checks, speed test and continuation":
        "把要在另一台电脑上运行几小时以上的计算打成一个文件夹：MD (bulk-setup / film-setup 的文件夹)、Gaussian 输入或任意 Mobilis 命令，带体检、测速和续算",
    "folders of bulk-setup or film-setup, run one after another": "bulk-setup 或 film-setup 的文件夹，依次运行",
    "folders with Gaussian inputs (.gjf / .com)": "放有 Gaussian 输入 (.gjf / .com) 的文件夹",
    "a Mobilis command in quotes with --out, e.g. \"site-disorder --gro film.gro --species NPB=NPB --out npb\"; may be given several times":
        "引号中的一条 Mobilis 命令，要有 --out，例如 \"site-disorder --gro film.gro --species NPB=NPB --out npb\"；可以给多次",
    "output folder of the package": "作业包的输出文件夹",
    "name of the package (default: the folder name)": "作业包名称 (默认用文件夹名)",
    "frames taken from the end of the production run of every bulk-setup folder (0: none)": "从每个 bulk-setup 文件夹的生产段末尾取的帧数 (0：不取)",
    "distance of these frames / ps": "这些帧的间隔 / ps",
    "threads for mdrun; auto: chosen by the speed test": "mdrun 线程数；auto：由测速决定",
    "stop when one step would take longer than this many hours (0: no limit)": "某一步预计超过这个小时数就停止 (0：不限)",
    "also write the package as a zip file": "同时把作业包写成 zip",
    "Check, speed-test and run a job package; finished steps are skipped, the result package is written only when every step passed its check":
        "对作业包体检、测速并运行；已完成的步骤会跳过，所有步骤都通过检查才写出结果包",
    "folder written by job-pack": "job-pack 写出的文件夹",
    "only check the inputs and programs and test the MD speed": "只检查输入和程序，并给 MD 测速",
    "threads for mdrun or auto (default: as packed)": "mdrun 线程数或 auto (默认按打包时的设置)",
    "limit for one step / hours, 0: none (default: as packed)": "一个步骤的时间上限 / 小时，0：不限 (默认按打包时的设置)",
    "GROMACS executable (default: the variable GMX, then gmx)": "GROMACS 命令路径 (默认先看环境变量 GMX，再用 gmx)",
    "folder of g16 (default: the variable G16DIR, then the usual places)": "g16 所在文件夹 (默认先看环境变量 G16DIR，再找常见位置)",
    "only these steps (numbers such as 01 or names, comma-separated)": "只运行这些步骤 (编号如 01 或名称，逗号分隔)",
    "start MD without the speed test": "MD 不测速直接运行",
    "threads for mdrun; auto: a speed test of about 40 s chooses the count (at most 64 on Windows)": "mdrun 线程数；auto：测速约 40 秒后自动选择 (Windows 上最多 64)",
    "stop after the speed test when the rest of the run would take longer than this many hours (0: no limit)": "测速后预计剩余时间超过这个小时数就停止 (0：不限)",
    "start without the speed test (needs a number in --nt); the slow-down guard is off as well": "不测速直接运行 (--nt 要填数字)，同时关闭降速保护",
    'CSV of DFT couplings (name, xyz or group, J_hole, J_electron in meV; the table read by eht-scale-fit) that replace the EHT couplings of these dimers; the others stay scaled EHT values': 'DFT 耦合表 (CSV：name、xyz 或 group、J_hole、J_electron，meV；与 eht-scale-fit 读取的表相同)，替换这些二聚体的快速耦合；其余二聚体仍用缩放后的快速耦合',
    '      DFT couplings: {n} group(s) replaced, coverage of ΣJ²r² {c:.0%}; largest change {g}: {a:.1f} → {b:.1f} meV': '      DFT 耦合：替换 {n} 组，占 ΣJ²r² 的 {c:.0%}；变化最大的是 {g}：{a:.1f} → {b:.1f} meV',
    '  note: {p} has no couplings for {n} ({car}): EHT couplings kept': '  提示：{p} 中没有 {n} ({car}) 的耦合，仍用快速耦合',
})
