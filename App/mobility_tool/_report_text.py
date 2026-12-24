"""English text of the offline HTML reports and of the 3D transport windows (v2.27.0). page() translates one report.

The reports are written with Chinese text; page() is applied before the file is saved. It uses this table only, so
that names supplied by the user are not touched by the large interface tables."""
import re

REPORT_EN = {
    # network audit
    "输运网络审计": "Transport network audit",
    "晶体输运网络审计": "Crystal transport network audit",
    "对照 v2.17.0 和现行选层规则。点击最后一列查看每条键、结构备注和复算结果。":
        "The layer choice of v2.17.0 against the present rule. Click the last column for every bond, structure notes and the "
        "recalculated values.",
    " 个位点": " sites",
    " 个样本 · 种子 ": " samples · seed ",
    " 具有相同几何指纹。": " has the same geometry fingerprint.",
    "与记录 #": "Record #",
    "旧版随机重标记后改变 ": "Under random relabelling the old rule changed ",
    " 次。现版通过 ": " times. The present rule passes the dimension checks of ",
    " 次重标记和 6 次轴排列的维度检查。": " relabellings and 6 axis permutations.",
    "各位点的全网维度 ": "Dimension of the full network at each site ",
    "，选层后 ": ", after the layer choice ",
    "按峰值的 35% / 50% / 70% 筛选，各位点的维度分别为 ":
        "Dimension at each site when only bonds above 35% / 50% / 70% of the peak are kept: ",
    "存档与复算 · ": "Archived and recalculated · ",
    "排除权重为选层时排除的 ΣJ² 占全网的比例，筛查阈值 ":
        "Excluded weight is the share of ΣJ² of the full network that the layer choice leaves out, screening threshold ",
    "。此比例不等于迁移率误差。": ". This share is not the error of the mobility.",
    "维度列显示完整网络与 |J| ≥ 50% 峰值子网的最大周期秩。红色项需优先复核。历史记录与 CIF 静态筛查分开计数。":
        "The dimension column gives the largest periodic rank of the full network and of the subnetwork with |J| ≥ 50% of the "
        "peak. Check red items first. Past records and static CIF screening are counted separately.",
    "搜索晶体": "Search crystals", "输入晶体名称": "Crystal name", "筛选": "Filter", "全部记录": "All records",
    "优先复核": "Check first", "排除权重上升": "Excluded weight increased", "键集合变化": "Bond set changed",
    "历史复算": "Past runs recalculated", "CIF 静态筛查": "Static CIF screening", "重复几何指纹": "Duplicate geometry",
    "载流子记录": "Carrier records", "载流子": "Carrier", "两类载流子": "Both carriers", "空穴": "Hole", "电子": "Electron",
    "晶体": "Crystal", "平面": "Plane", "保留键 / 总键": "Kept / all bonds", "旧排除权重": "Old excluded weight",
    "现排除权重": "Present excluded weight", "维度": "Dimension", "复核与明细": "Check and details",
    "边号": "Bond", "键组": "Bond group", "位点": "Site", "原标签": "Original label", "约化标签": "Reduced label",
    "旧版": "Old rule", "现版": "Present rule", "+' 条'": "+' records'",
    "主值偏差": "Principal value differs", "几何指纹": "Geometry fingerprint",
    "优先核对新增排除键的几何与耦合，检查跨层连接，再比较候选平面。":
        "First check the geometry and coupling of the newly excluded bonds and the links between layers, then compare the "
        "candidate planes.",
    "核对结构、温度、位点顺序、能量和无序样本。历史文件保持不变。":
        "Check structure, temperature, order of the sites, energies and disorder samples. Past files are left unchanged.",
    "失败或异常": "Failed or abnormal", "层内降维": "Lower dimension in the layer", "平面变化": "Plane changed",
    "有限分量": "Finite component", "未触发筛查": "Nothing flagged", "结构备注": "Structure notes",
    "超过筛查阈值": "Above the screening threshold", "输入网络": "Input networks", "部分位点未纳入": "Some sites left out",
    "零耦合": "Zero coupling", "保留": "Kept", "排除": "Excluded",
    # sampling audit
    "构象抽样审计": "Conformer sampling audit", " 个分子 · ": " molecules · ", " 帧 · ": " frames · ",
    " 次无放回抽样": " draws without replacement",
    "校正后的代理量展宽（样本 / 总体）": "Corrected width of the proxy (sample / population)",
    "随机参照百分位 ": "Percentile in the random reference ",
    "中间 95% 的随机子样本落在 ": "The middle 95% of random subsamples fall in ",
    " meV。橙色对应百分位两端各 2.5%。": " meV. Orange marks the outer 2.5% at each end.",
    "标记反映所选能量列的代表性。请单独验证 DFT 结果。unresolved 表示校正后方差非正，物理展宽未分辨。":
        "The mark shows how representative the sample is for the chosen energy column. Verify DFT results separately. "
        "unresolved: the corrected variance is not positive, so the physical width is not resolved.",
    " · 详见同目录 audit.json": " · details in audit.json in the same folder",
    # disorder decomposition
    "Mobilis · 无序分解": "Mobilis · disorder decomposition",
    "非晶空穴输运 · 能量无序分解": "Hole transport in the amorphous film · parts of the energetic disorder",
    "汇总数据复核 · 仅按提供的数值计算，未重建分子形貌。":
        "Check of tabulated data · calculated from the values supplied, no morphology rebuilt.",
    "单组分 · 固定形貌配对计算 · 面内零场迁移率":
        "One component · paired runs on the same morphology · in-plane mobility at zero field",
    "同一形貌的四组对照": "Four cases on the same morphology",
    "A 点电荷　B 点电荷＋构象　C 多极矩　D 多极矩＋构象。迁移率单位 cm² V⁻¹ s⁻¹。":
        "A point charges　B point charges + conformation　C multipoles　D multipoles + conformation. Mobility in cm² V⁻¹ s⁻¹.",
    "主要响应表示模型敏感性，单一形貌结果不能证明分子类别的普适规律。":
        "The main response shows the sensitivity of the model. One morphology does not prove a rule for a class of molecules.",
    "low_neff 表示有效位点少于 20。": "low_neff: fewer than 20 effective sites. ",
    "static_unresolved 表示扣除帧数贡献后未分辨出静态方差。":
        "static_unresolved: no static variance left after the contribution of the finite number of frames is removed. ",
    "η 为两种背景下构象响应绝对值均值占两类响应绝对值均值之和的比例。响应取 log₁₀ μ 差。只比较同一行，空缺不作零值处理。":
        "η is the mean absolute response to conformation in the two backgrounds divided by the sum of the mean absolute "
        "responses to conformation and electrostatics. A response is a difference of log₁₀ μ. Compare within one row only; "
        "gaps are not treated as zero.",
    "交互项 log₁₀(AD/BC) = ": "Interaction log₁₀(AD/BC) = ",
    "。符号为负表示两项同时开启时的迁移率低于独立乘积估计。":
        ". A negative sign means that the mobility with both terms is below the product of the separate effects.",
    "待验证的设计假设 · ": "Design hypothesis to be tested · ",
    "建议比较保持骨架近似不变的取代异构体，检查局域静电场、四极矩张量与堆积方向。":
        "Compare substitution isomers with nearly the same backbone; check the local field, quadrupole tensor and packing "
        "direction.",
    "建议比较关键扭转键受限前后的电离能波动，并复核堆积与耦合。":
        "Compare the spread of the ionization energy with and without the key torsion restrained; check packing and couplings.",
    "建议同时改变扭转约束和静电环境，核查修正顺序及交互项。":
        "Vary the torsional restraint and the electrostatic surroundings together; check the order of the corrections and the "
        "interaction.",
    "当前两项响应均小，优先排查耦合、重组能与能级抽样。":
        "Both responses are small. Check couplings, reorganization energy and the sampling of the levels first.",
    "按跃迁边距离统计的能量相关": "Energy correlation against hop distance",
    "结构描述符 ": "Structure descriptors ", "未提供结构文件": "no structure file",
    "电离能波动复核": "Spread of the ionization energy",
    "分子数及构象数见下表。按表内分子均值和标准差合并，单位 meV。":
        "Numbers of molecules and conformers are in the table. Pooled from the means and standard deviations of the molecules, "
        "in meV.",
    "按各分子平均采样帧数校正。嵌入值包含环境能量贡献，两者之差不能直接用作额外静态无序。":
        "Corrected for the mean number of frames per molecule. The embedded values contain the energy of the surroundings, so "
        "the difference is not an additional static disorder.",
    " · D 方案尺寸检查": " · size check of case D", "未确认平台": "no plateau confirmed", "达到平台判据": "plateau reached",
    "缺少对照": "cases missing", "无响应": "no response", "混合或顺序敏感": "mixed or order dependent", "静电模型": "electrostatics",
    "构象项": "conformation", "主要响应": "Main response", "缺项": "Missing", "材料": "Material", "重复": "Replicate",
    "静态/meV": "Static / meV", "动态/meV": "Dynamic / meV", "校正静态/meV": "Corrected static / meV",
    "边相关": "Edge correlation", "最小有效位点": "Smallest effective sites", "有效位点": "Effective sites",
    "距离下限/Å": "Distance from / Å", "边数": "Edges", "方案": "Case",
    "分子均值间标准差": "SD between molecules", "帧内动态": "Dynamic within molecules", "校正后静态": "Corrected static",
    "环境": "Surroundings", "分子数": "Molecules", "分子": "Molecules", "构象": "Conformers", "形貌数": "Morphologies",
    "几何均值": "Geometric mean", "log标准误": "log SE", "相邻变化筛查量": "Change to the previous size",
    # periodic transport
    "三维周期输运与网络维度": "Periodic 3D transport and network dimension", "Mobilis · 三维周期输运": "Mobilis · periodic 3D transport",
    "查找晶体或模型": "Find a crystal or model", "全部载流子": "All carriers", "计算选择": "Network used",
    "全部选择": "All networks", "保留全网": "Full network", "可用层内": "Layer is enough", "未计算": "Not calculated",
    "按 |Δμ₁| 降序排列。点击晶体名查看张量与方向。迁移率单位为 cm² V⁻¹ s⁻¹。":
        "Sorted by |Δμ₁|, largest first. Click a crystal for tensor and directions. Mobility in cm² V⁻¹ s⁻¹.",
    "结构": "Structure", "全秩 / 强键秩": "Rank / strong-bond rank", "候选层": "Layer", "排除权重": "Excluded weight",
    "全网 μ₁": "Full μ₁", "层内 μ₁": "Layer μ₁", "张量差": "Tensor difference", "选择": "Choice",
    "静态表的 Δμ₁ 和张量差均为百分数。请在浏览器中启用 JavaScript 查看方向图和错误详情。":
        "In the static table Δμ₁ and the tensor difference are in percent. Enable JavaScript for the polar plot and the errors.",
    "方向迁移率": "Mobility against direction", "笛卡尔截面": "Cartesian plane", "全网": "Full", "层内": "Layer",
    "读图说明": "How to read this page",
    "周期秩表示闭合路径可跨越的独立晶格方向数。强键秩取均方根耦合达到峰值 50% 的子网。排除权重按 J² + σ² 计算。":
        "The periodic rank is the number of independent lattice directions that closed paths can cross. The strong-bond rank uses "
        "the subnetwork with rms coupling of at least 50% of the peak. The excluded weight uses J² + σ².",
    "Δμ₁ = 100 × (层内 μ₁ / 全网 μ₁ − 1) %。张量差采用相对 Frobenius 范数。两个网络共享超胞和无序样本。空白项以横线表示。"
    "选择由拓扑和数值阈值共同决定。":
        "Δμ₁ = 100 × (layer μ₁ / full μ₁ − 1) %. The tensor difference is a relative Frobenius norm. Both networks share the "
        "supercell and the disorder samples. A dash marks an empty item. The choice follows from topology and a numerical "
        "threshold.",
    "CIF_EHT 使用静态结构与假设无序。CEDS_MD 使用导出的耦合统计量，覆盖范围受输入键集限制。数值用于模型筛查，绝对值需检查超胞与"
    "采样收敛。主轴为笛卡尔单位向量，简并时方向不唯一。":
        "CIF_EHT uses the static structure and an assumed disorder. CEDS_MD uses exported coupling statistics and covers only "
        "the bonds supplied. The values serve to screen models; check supercell and sampling convergence before using absolute "
        "values. Principal axes are Cartesian unit vectors and are not unique when degenerate.",
    "径向值 uᵀμu，外圈 = ": "Radial value uᵀμu, outer circle = ", "无匹配记录": "No matching record",
    "探针 ": "probes ", "迹 SE（张量） ": "trace SE (tensor) ", "积分截断 ": "integration cutoff ", "保留 ": "kept ",
    " 键'": " bonds'", "35/50/70% 秩 ": "35/50/70% rank ", " 晶胞": " cells", " 样本": " samples", "种子 ": "seed ",
    "位点 σ ": "site σ ", "配对差标准误 ": "SE of the paired difference ", " 主值": " principal values",
    "主轴（每行一条）": "Principal axes (one per line)", "张量": "Tensor", " 组  /  全网 ": " rows  /  full ",
    "  /  层内 ": "  /  layer ", " ≥ 10% 共 ": " ≥ 10%: ", "批次错误 ": "batch errors ",
    # size scan
    "Mobilis · 有限尺寸": "Mobilis · finite size", "三维输运有限尺寸检查": "finite-size check of 3D transport",
    " 组　": " rows　", " 个错误　容差 ": " errors　tolerance ", "引擎 ": "Engine ", "　稀疏模式探针 ": "　probes of the sparse engine ",
    "　积分截断 ": "　integration cutoff ", "每个尺寸 ": "Each size ", " 个种子 × ": " seeds × ", " 个构型": " realizations",
    "　静态相对无序 ": "　static relative disorder ", "　位点 σ = ": "　site σ = ",
    "曲线为全网络 μ₁，竖线为 ±2 SE。迁移率单位 cm² V⁻¹ s⁻¹。平台检查同时考虑最大主值与张量，经验外推只针对 μ₁。"
    "外推区间反映模型和抽样敏感性。":
        "The curve is μ₁ of the full network, bars are ±2 SE. Mobility in cm² V⁻¹ s⁻¹. The plateau check uses the largest "
        "principal value and the tensor; the empirical extrapolation covers μ₁ only. Its range reflects the sensitivity to "
        "model and sampling.",
    "静态 CIF_EHT 用于筛查。CEDS_MD 使用输入统计量。结果受键集、采样与尺寸范围限制。":
        "Static CIF_EHT is for screening. CEDS_MD uses the statistics supplied. Results are limited by the bonds, the sampling "
        "and the range of sizes.",
    "不同超胞边长对应的最大主迁移率，误差棒为两倍标准误":
        "Largest principal mobility against supercell length, error bars are twice the standard error",
    "μ₁ 外推 ": "Extrapolated μ₁ ", "　范围 ": "　range ", "暂不采纳外推值 · ": "Extrapolation not accepted · ",
    " K　周期秩 ": " K　periodic rank ", "引擎": "Engine", "迹 SE（张量）": "Trace SE (tensor)",
    "主值变化上界*": "Bound on μ₁ change*", "张量变化上界*": "Bound on tensor change*",
    "* 相邻尺寸差加两倍合成标准误，再除以后一个尺寸的值或张量范数。该筛查量并非严格统计上界。":
        "* Difference to the previous size plus twice the combined standard error, divided by the value or tensor norm of the "
        "larger size. A screening quantity, not a strict statistical bound.",
    "查看候选模型诊断（含被拒绝的拟合）": "Candidate models (rejected fits included)",
    "　截距 ": "　intercept ", "　留出偏差 ": "　hold-out error ", "　窗口偏差 ": "　window shift ",
    "外推距离过大": "extrapolation too far", "尺寸或种子不足": "too few sizes or seeds", "拟合窗口敏感": "depends on the fit window",
    "最大尺寸预测偏差大": "largest size predicted poorly", "极限非正": "limit not positive", "模型分歧": "models disagree",
    "残差大": "large residual", "采样误差大": "large sampling error", "随机迹误差过大": "large error of the random trace",
}
_ORDER = None


def page(text):
    """The report in the interface language: unchanged in Chinese, translated with REPORT_EN in English."""
    from . import i18n
    if i18n.report_lang() != "en":
        return text
    global _ORDER
    if _ORDER is None:
        _ORDER = sorted(REPORT_EN, key=len, reverse=True)
    pattern = re.compile("|".join(map(re.escape, _ORDER)))
    return pattern.sub(lambda m: REPORT_EN[m.group()], text).replace('lang="zh"', 'lang="en"').replace("，", ", ")
