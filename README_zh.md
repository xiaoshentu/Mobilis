# Mobilis · 迁跃

**开发者：Yarui Shi（安阳师范学院 Anyang Normal University）**

源代码：https://github.com/xiaoshentu/Mobilis · DOI：[10.5281/zenodo.23593488](https://doi.org/10.5281/zenodo.23593488) · 许可证 GPL-3.0

**有机半导体电荷输运与光物理计算平台** — 重组能、IP/EA、黄昆因子、激发态、转移积分 (Gaussian / ADF / EHT / ZINDO)、
Marcus / KMC / 瞬态局域化 (TLT) 迁移率。

名字来源：Mobilis 取自拉丁文“可移动的”，也是 mobility（迁移率）的词根；中文“迁跃”取“迁移”与“跃迁 / 跳跃”，
对应电荷在分子间的跳跃输运与激发态跃迁两条主线。Python 包名仍为 `mobility_tool`，命令行用法不变。

基于 Marcus 跳跃理论的完整流程，图形界面和命令行都能用：

晶体/分子结构 → 重组能（四点法，7 个能量）→ IP/EA/HEP/EEP 与 HOMO/LUMO
→ 重组能分解（黄昆因子、Duschinsky 矩阵、内坐标、原子；内置或 Gaussian FCHT 两条路线）
→ 转移积分（Gaussian 二聚体投影法 或 ADF 片段法）→ 迁移率（标量公式、迁移率张量、角分布、温度扫描）

## 安装与启动

```bash
pip install mobilis-1.64.1-py3-none-any.whl   # 或在源码文件夹中 pip install . (pip install ".[fast]" 同时安装 numba)
conda env create -f environment.yml           # conda 环境；packaging/conda/meta.yaml 是 conda-build 配方
mobilis --version                             # 命令行 (等同 python -m mobility_tool)
mobilis-gui                                   # 图形界面 (等同 python run_gui.py；Windows 下也可双击 Mobilis.bat)
```

分步教程 (含演示文件) 见 [docs/tutorials](docs/tutorials/README.md)。

界面按计算流程组织：主窗口显示结构 (文件 → 打开结构)，模型在“构建”菜单中处理，计算从 **Gaussian → 运行 Gaussian…**、
**ADF → 运行 ADF…** 和“迁移率”菜单 (软件内计算) 开始，任务在“任务 → 任务管理器”中排队运行，结果在“分析”菜单中读取。
多步计算可用 **任务 → 新建流程…** (流程图) 串成一个任务：例如 优化 → 重组能 → 近邻二聚体 → 晶体转移积分 → 迁移率。

界面使用 Python 自带的 tkinter。Windows/macOS 官方 Python 已包含；Linux 需要 `sudo apt install python3-tk`。
直接读取 ADF 的二进制结果文件需要 PLAMS（用 AMS 自带的 `$AMSBIN/amspython run_gui.py` 启动即可，
或 `pip install plams`）。

## v1.64.1
- **局域振动的分界默认改为 `npj`** (ħω_split = max(J_max, 2k_BT))；`--split-cm kT` 恢复 1.63–1.64.0 的做法。
  npj 下红荧烯 (300 K) 与 DNTT (250 K) 的 TLT 空穴迁移率由 88、17.3 降到 16.2、9.1 cm²/Vs，并五苯保持 6.6 cm²/Vs；
  用 kT 时 DNTT 慢模 σ_E ≈ 0，μ 不变。
- 修复：有局域振动但没有耦合曲面 (μ = 0) 时 `ceds` / `tlt` 报 ZeroDivisionError；现在给出提示，不打印比值。
  测试 test_v102、test_v103。

## v1.64.0
- **局域振动：`--split-cm npj` 与 `--min-cm`** (`tlt`、`ceds run / md / traj`)。`--split-cm` 可取数值 (cm⁻¹)、`kT` (1.64.0 的默认，
  k_BT/hc) 或 `npj`：ħω_split = max(J_max, 2k_BT)，即 npj Comput. Mater. (2022), doi:10.1038/s41524-022-00915-3 的判据，J_max 为该载流子耦合网络中
  最大的 |⟨J⟩|。`--min-cm` 剔除低于给定频率的软模 (默认 0：全部保留) 并报告它们携带的 λ；用于几十 cm⁻¹ 的气相扭转模 (如红荧烯
  的苯基扭转)，它们在晶体中受阻，在谐振模型中却主导 σ_E。模式文件中的虚频仍被忽略，现在会给出警告。不用新选项时默认值和结果不变。
  测试 test_v103。

## v1.63.0
- **瞬态局域化理论中的分子内局域振动** (`localmodes.py`；`tlt --local-modes`、`ceds run / md / traj --local-modes-hole /
  --local-modes-electron`、`--split-cm`)。由 reorg-decomp 中性态与带电态的模式文件 (g_m² = 两个文件 S_m/2 之和，
  Σ 2g²ħω = λ)，在 ω_split (1.64.1 起默认 max(J_max, 2k_BT)，即 `--split-cm npj`) 处分开：快模把所有转移积分 (平均值与涨落) 乘以极化子窄化因子
  f = exp[−Σ g_m² coth(ħω_m/2k_BT)]；慢模给出各分子独立的静态位点能无序 σ_E² = Σ g_m² (ħω_m)² coth(ħω_m/2k_BT)
  (经典极限 λ_慢 k_BT)。TLT 同时给出含与不含它们的结果 (逐帧 TLT：新增 `frames_local`，其他几种不变)。未包含分子间静电引起的
  位点能涨落。
- **外源陷阱与接触电阻 (`film-kmc` 的分析选项)**：`--trap-fraction` 生成陷阱格点 (杂质，能量 ⟨ε⟩ − `--trap-depth`，宽度
  `--trap-width`) 并连同网络一起求解；`--trap-conc` (cm⁻³) 把稀陷阱当作与网络平衡 (多重俘获：由计算的位点能得
  μ_eff = μ Z_主体/(Z_主体 + Z_陷阱))，并把陷阱电荷加入 SCLC 器件的泊松方程 (V = 0 时对陷阱浓度做延拓；给出 Lampert V_TFL 供参考)；
  `--rc` (Ω cm²) 加入串联接触电阻，并按 V + J·R_c 重做 Mott–Gurney / Murgatroyd 提取。有序网络上一个显式陷阱格点与稀陷阱公式在
  深度 0.1–0.2 eV 时相差不到 1%。测试 test_v102 (逐帧 TLT 见 test_v40)。

## v1.62.1
- **`bulk-run` 给出力场的玻璃化转变温度**：对降温过程的 ρ(T) 做连续两段直线拟合，在 bulk.json 写出 `Tg_K`、去掉端点时的范围
  `Tg_range_K` 和两段斜率，并提示 `film-setup --T-sub 0.85 Tg --T-final T`。对已完成的目录再次运行 bulk-run 只重做分析。TAPC
  (GAFF，100 K/ns)：ρ(300 K) = 1.009 g/cm³，Tg = 458 K (453–466 K)。
- **`film-setup --T-final` (以及 `--cool-ps`，默认 1000 ps)**：在 `--T-sub` 下沉积，结束后线性降温到 `--T-final`，再在该温度弛豫
  `--final-ps`；final_frames.gro 只含降温后的帧。300 K 下沉积 (每 100 ps 4 个分子) 的 100 分子 TAPC 膜只有体相密度的 0.66；
  由于 MD 中每个分子的时间很短，MD 蒸镀通常在力场 Tg 的 0.85 倍附近进行。
- film-density：帧与空洞两行的措辞。测试 test_v101。

## v1.62.0
- **无定形体相参照 `bulk-setup` / `bulk-run`**：n 个分子 (可多种) 随机放入 0.3 g/cm³ 的周期盒子，依次 EM → T_melt (600 K) NVT →
  1000 bar NPT 压缩 → 1 bar NPT 熔体 → 线性降温到 T (3 ns) → T 下 NPT (2 ns)；C-rescale 控压，DispCorr = EnerPres。bulk-run 可中断
  续算 (某阶段的 .gro 存在即视为完成)，在 bulk.json 写出 T 下的密度 (prod 后一半，5 段块平均给误差) 与降温过程的 ρ(T)。沉积膜的密度
  与同一力场的这个玻璃态比较。
- **`film-density`**：衬底以上的密度剖面、膜内 (离衬底和膜面各 1.5 nm) 密度，以及膜内离最近原子超过 0.4 / 0.6 nm 的体积比例；
  给 `--bulk bulk.json` 时给出膜/体相密度比。
- **找不到域分解时自动减少 rank 数** (film-run、bulk-run)：小盒子配多线程 ("There is no domain decomposition for N ranks …")
  或控压中盒子缩小时，以 -ntmpi 减半重跑直到 1 (有检查点就从检查点续算)，之后沿用能用的 rank 数。
- `film-setup --box 5` 等同 `--box 5,5`。测试 test_v100。

## v1.61.1
- **`film-run` 重新正确读取 GROMACS .gro 的速度。** GROMACS 写速度的字段宽度与坐标相同 (%8.3f / %8.4f)，1.58–1.61 按多一个字符
  判断，所有速度都读成 0：每批沉积开始时整张膜从静止重新开始，尚未落下的分子悬停在半空、只靠热运动漂移，最后的弛豫从 0 K 开始，
  向上运动 (弹走) 的分子也从未被识别。1.58–1.61 做的膜需要重新沉积 (TAPC 400 个分子、8 × 8 nm：密度 0.66 g/cm³，膜内 14% 的体积
  离最近原子超过 0.6 nm)。测试 test_v99。

## v1.61.0
- **非绝热–绝热统一跳跃速率 `--rate marcus-lz`** (`mobility`、`kmc`；`mobility.lz_rate`、`compute_mobility(rate=...)`、
  `mobility_3d`、`angular_mobility_2d`、`run_kmc(method="marcus-lz")`)。k = κ_el ν_n exp(−ΔE‡/kT)，Landau–Zener 透射系数
  κ_el = 2P/(1+P)，P = 1 − exp(−2πγ)，2πγ = π^(3/2) J²/(hν_n√(λkT)) (Brunschwig、Logan、Newton、Sutin 1980；Oberhofer、
  Blumberger 2012)；势垒取二态模型绝热面的精确势垒 (ΔG = 0 时 (λ − 2J)²/4λ，ΔG ≠ 0 数值求解)。J → 0 时即 Marcus 速率；
  2J/λ → 1 时 κ_el → 1，速率不再按 J² 增长。文献式 E²/4λ − Δ 假定势垒顶在交叉点，2J/λ ≈ 0.8 时已把势垒降为 0 (精确值 λ/20)，
  ΔG ≠ 0 时一阶降低也偏大 (取 J，精确为 J√(1 − ΔG²/λ²))。ν_n 用 `--omega-eff` (cm⁻¹) 给出，或由 reorg-decomp 模式文件
  (`--modes`) 取 λ 加权均方根频率。上坡速率满足细致平衡。输出逐路径列出 2J/λ、κ_el、势垒、k/k_Marcus，并给出 Marcus 迁移率
  作对比；没有势垒 (电荷离域) 的路径会标出，应改用 `tlt` / `frame-tlt`。测试 test_v98。

## v1.60.0
- **`film-run` 的膜面只按已落到膜上的分子确定。** 1.58/1.59 取所有分子中最高的原子作膜面，正在下落或刚从衬底弹起的分子
  会把下一批的插入高度和盒子一起抬高 (TAPC 实测：膜面 10.6 → 2.6 → 10.9 nm 跳动)，下一批 100 ps 内落不到膜上，又在下一批开始时
  被当作“弹走”删掉 (前 32 个分子删了 4 个)；盒子只增不减，PME 网格变大、几乎全是真空。现在：分子质心从衬底往上排序，遇到 > 1.5 nm
  的空隙即为膜面以上；膜面以上仍在下落的分子保留，向上运动 (弹走) 或高出膜面 6 nm 以上的才删，删掉的分子补到沉积序列末尾，最终膜
  仍有 `--n` 个分子 (补插总数不超过 1.5 倍)；盒子高度随膜面增减。屏幕输出改为膜内分子数、膜厚 (相对衬底) 与膜面以上的分子数。
  1.58/1.59 建立的目录可直接续算，纯膜会把之前删掉的分子补回。测试 test_v97。
- `film-run --mdrun-args "..."`：把其他选项原样传给 mdrun (沉积与最后的弛豫)，例如一台机器上同时跑几张膜时
  `--mdrun-args "-pin on -pinoffset 0"`、`"-pin on -pinoffset 32"`，避免线程互相挤占 (实测不绑核时同一体系每批耗时相差 30 倍)。

## v1.59.0
- **修复 `film-run` 第 2 批 grompp 报错 “No such moleculetype MOL”。** Mobilis 按残基名识别薄膜里的分子，而 mdrun 输出的 gro
  使用 itp `[ atoms ]` 中的残基名 (Sobtop 默认写 MOL)，于是第 2 批起 `[ molecules ]` 写成了 MOL。现在 `film-setup` 把薄膜目录中
  itp 副本的残基名改为分子名 (moleculetype 名的前 5 个字符，用户自己的 itp 不改)，并提示分子名与 theta 的 `--resname`；
  `film-run` 在每批 mdrun 之后沿用输入的残基名，并自动修复 1.58 建立的目录 (itp 副本与已沉积的分子，按原子名识别)，可直接续算。
  测试 test_v96。

## v1.58.0
- `film-setup` 不给 `--host-itp` / `--host-geom` 时，生成 `--guest-itp` 分子的纯膜 (NPB、TAPC、TPBi 等传输材料)，此时 `--wt` 不起作用。测试 test_v95。

## v1.57.0
- **直线结构的内坐标。** 近直线单元 (C–C≡N、炔) 现在有两个线性弯曲分量；此前这些弯曲被略去，B 矩阵每个单元少两个内部运动，
  导致按内坐标的重组能拆分失真 (CNBN S1→S0：内坐标求和 89 meV 而简正模式为 42 meV，并出现虚假的二面角份额)，曲线坐标
  (`--curvilinear`) 光谱也失真 (CNBN 荧光 FWHM 129 → 48 meV)。不含直线单元的分子结果不变。`reorg-decomp` 给出 B 矩阵的秩，
  两种求和相差 5% 以上时警告。
- `spectrum` 对每个发射谱带给出谱带形状：主峰宽度 (碰到肩峰的一侧用另一侧半宽镜像)、0.55 / 0.45 高度处的宽度、两侧第一个肩峰，
  FWHM 取决于半高线与肩峰交点时给出提示；另给出 200 cm⁻¹ 以下模式的 λ、它们对每条振动峰的展宽、S > 0.5 的软模。
- `inline-geom`：把读 chk 的输入 (%oldchk + geom=check、guess=read、opt=readfc) 改写成直接写出结构的输入，结构取自 %oldchk 所指作业的
  输出或 fchk；保留换行格式与电荷 / 多重度；`--calcfc` 把 readfc 改为 calcfc。改写后作业不需要拷 chk，可以在任何机器上算
  (不同 Gaussian 版本之间 unfchk 可能失败)。
- 修复：`film-setup`、`rolloff`、`outcouple` 加 `-h` 时报错 (帮助中 % 未转义)。新增测试逐个打开所有命令的中英文帮助。

## v1.56.0
- `film-lambda` 比较简谐 (简正模式) λ 与四点法 λ：给出比值、中性与离子结构的 RMSD 和最大位移、贡献最大的三个模式；相差 1.5 倍以上
  提示偏差较大，2 倍以上提示不可信 (大幅度扭转或构象变化，超出简谐近似：NPB 空穴 0.88 对 0.26 eV，TAPC 电子 13 对 0.24 eV)。λ 用四点法，
  来自简谐模式的 MLJ 量子 / 经典拆分只作参考。
- 重组能分解在投影前对离子结构中拓扑等价的原子 (甲基 H、翻转的环) 重新配对 (RMSD 降低且键连关系不变时才采用)。
- `risc-rank`：每个 Spearman ρ 给出单侧置换检验 p 值 (8 个分子以内精确计算；4 个分子时即使 ρ = 1，p 也只有 1/24)；SOC 来自另一个
  计算、两边三重态按编号对不上 (低于 S1 的个数、T2/T3 间隔) 时警告；`--dest-exp` 把实测 ΔE_ST 作为又一个描述符排序。
- `batch1-gen --transport`：输运流程需要的 11 个输入 (01；04/05 离子从 S0 极小点起算；08–11 四点法；12 极化率；17/20/21 CHELPG)，
  后续作业通过 %oldchk 读结构；`--newline lf` 用于 Linux 集群；起始结构对称时加 nosymm。

## v1.55.0
- `reopt-gen`：为有虚频的 Gaussian opt+freq 输出生成重优化输入：最终结构沿虚频模式扰动 (最大原子位移 `--amp`，默认 0.1 Å)，
  `opt=(readfc,tight)` (旧 chk 不在时 `--calcfc`)，其余 route、电荷、多重度、核数、内存保持不变，Windows 输出写 CRLF。
  对称鞍点 (优化保持了被虚频模式破坏的点群对称性，例如晶体中位于反演中心的分子) 自动加 `nosymm`，并提示依赖该结构的作业要重算；
  平坦模式 (C1) 只需重优化这一个结构。
- `batch1-gen` 检查起始结构的对称性 (过质心的反演、C2、镜面)，有对称性时所有输入加 `nosymm` (`--keep-symmetry` 保留)。

## v1.54.0
- `risc-rank`：计算的能级与 S1–Tn SOC 能否给出一个系列实测 k_RISC 的正确排序？每个三重态通道用 Marcus 速率 (三重态预平衡)，
  扫描 λ，给出各通道份额、与实验的 Spearman ρ，并与简单描述符 (−ΔE_ST、−|E(T2) − E(S1)|、SOC(S1–T2)) 比较；文献值可作为
  参考组 (`--ref`)，可设假设值 (`--set`)。能级读 Gaussian TD(50-50)、ORCA TDDFT / STEOM 或表格。
- 程序版本：`status` 显示每个作业的 Gaussian 版本与平台 (从 log 读取) 或 ORCA 版本 (job_status.csv 新增 `version` 列)，
  同一分子混用 Gaussian 版本时提示；`emitter-report` 列出所用每个结果的版本，S0/S1/T1 版本不同时提示。

## v1.53.0
- `film-kmc --temperatures`：冻结薄膜的 μ(T) (每个温度求零场精确解；位点能、⟨J²⟩、λ_out 取 MD 温度的值)，并像实验数据那样
  拟合：GDM σ、相关无序 σ、Arrhenius E_a、三参数 (极化子 + 无序) 拟合，与计算的态密度宽度并列。有效占据位点数 < 20 的低温点
  (少数深位点决定，有限尺寸) 不参与拟合。图 `<前缀>_muT.png`。
- `--rate mlj0`：文献中常见的 T = 0 Jortner 形式 (不满足细致平衡)，仅作对照。
- `site-disorder --jobs N`：多进程并行 (所有帧的分子分给各进程，结果与单进程相同；2 核上 2 个进程快 2.1 倍)。
  `film-workflow --jobs N` 传给 site-disorder。

## v1.52.0
- `film-workflow`：为一个薄膜写出 `run_film.bat` (GBK、CRLF)，依次运行 site-disorder → film-couplings → film-lambda → film-kmc
  (可选 TOF、SCLC)；已完成的步骤自动跳过，写日志。
- 图形界面：“薄膜与器件”下新增“薄膜输运”一组 (film-workflow、site-disorder、film-couplings、film-lambda、film-kmc)。
- 教程 11：无定形薄膜迁移率全流程 (从蒸镀膜到 TOF 与 SCLC)。
- 修正文档示例：film-couplings 要用单独的 `--out` 前缀；与 site-disorder 同名时，它写的 `<前缀>.json` 会覆盖 SCLC 读晶胞用的
  site-disorder JSON (film-kmc 现在会提示)。

## v1.51.0
- **垂直膜面输运**：site-disorder 与 film-couplings 增加 `--z-period none|box|auto|<Å>` 与 `--trim-z` (三维周期 MD 盒子，或去掉
  粗糙表面后沿 z 叠层；报告叠层交界处的最短接触距离)；film-kmc 自动识别 z 周期并给出 μ_zz。
- **TOF** (`film-kmc --tof-thickness ... --tof-fields ...`)：周期单元沿 z 重复到器件厚度，底部注入、顶部收集；精确的首达时间矩
  (平均渡越时间、弥散 σ_t/t̄) 与拉普拉斯反演 (固定 Talbot) 的瞬态光电流；按实验方法取渡越时间 (t½、双对数渐近线交点)；多个电场
  给出 Poole–Frenkel γ；出图。检验：厚器件的 μ_TOF 等于稳态漂移迁移率 (1%)。
- **SCLC** (`film-kmc --sclc-thickness ...`)：含占据排斥的平均场主方程得到 μ(F, n) (格子上严格为 (1 − n/N)；无序时随密度升高)；
  单载流子器件的漂移–扩散 + 泊松方程 (牛顿法、Scharfetter–Gummel、由同一组位点能得到的广义爱因斯坦关系)，欧姆接触；按实验方法
  做 Mott–Gurney 与 Murgatroyd 拟合，并给出其已知偏差 (注入载流子的扩散使常数 μ 时 Mott–Gurney 偏高 10–30%)。ε_r 与接触势垒为
  输入假设 (默认 3.0、0.2 eV)。
- 稳态主方程按连通分量分别求解 (孤立的分子柱)，按平衡占据加权。

## v1.50.0
- **薄膜输运的重组能** (`film-lambda`)：每种分子的内重组能取自批处理文件夹 (有 08–11 单点用四点法，否则用 01 与 04 / 05 的
  简正模式)，拆成 MLJ 的一个有效量子模式 (> 1000 cm⁻¹，ħω_eff = Σλω/Σλ) 与经典部分；同一组能量给出气相绝热 IP / EA。外重组能
  取自近邻分子能隙在各帧间的涨落，λ_out = ⟨δΔE²⟩/2kT (线性响应，平衡 MD 帧)。`film-kmc --lambda-json` 读入全部参数 (每种
  分子的量子 / 经典 λ、λ_out、气相能级)，命令行给的值优先。
- `site-disorder --geometry qm`：位点能用叠合到每个分子上的参考结构计算 (不含力场振动，算 λ_out 用)。
- **含极化位点能提速**：稀疏求解，偶极–偶极相互作用在 `--r-dd` 截断 (电荷场仍完整；site-disorder 默认 10 Å，film-sites 默认
  稠密)；可选两区模型 `--r-pol` (区内自洽，区外用 Clausius–Mossotti 屏蔽的一阶诱导)。密实薄膜上的基准 (10 个位点，参照为
  稠密 R = 25 Å，σ 17 / 9 meV)：稠密 R = 20 Å 每个位点 10.2 s，逐位点偏差 2.5 / 3.3 meV (空穴 / 电子)；r_dd = 10 Å 1.05 s，
  2.8 / 3.2 meV；r_dd = 10 Å 配 R = 25 Å 3.2 s，1.6 / 1.4 meV；r_pol = 15 Å 2.0 s，2.5 / 2.6 meV。截断只使同一电荷的全部位点
  整体平移 (绝对固态能级，至多约 0.1 eV)，不影响决定 σ 和跳跃的能量差。

## v1.49.0
- **薄膜转移积分** (`film-couplings`)：逐帧计算全部近邻对 (最短重原子距离 < 截断，x、y 周期)，主客体一起算；EHT 可用叠合
  的参考结构 (`qm`，只反映堆积) 或 MD 坐标 (`md`，含分子内运动)。给出 log|J| 分布与按对类型 (主–主、主–客) 的 ⟨J²⟩、ln|J| 随
  距离的衰减、非对角无序 std(ln J²) 与 GDM Σ、配位数；多帧时跟踪同一对，给出动态无序 σ_J/|⟨J⟩| 与 ⟨J⟩²/⟨J²⟩。可为代表性
  二聚体写出 Gaussian 输入 (`--export-dimers`)，算完读回拟合 J_DFT ≈ k·J_EHT (`--calibrate`，配合 `--pairs` 不必重算)。
  输出近邻对 CSV，分子序号与 site-disorder 一致，供用计算能量与耦合的 KMC 使用。前线轨道近简并 (苯类主体) 时给出提示。
- **由计算的能量与耦合得到薄膜迁移率** (`film-kmc`)：读入 `_sites.csv` 与 `_pairs.csv`；每种分子的 λ_int、λ_out，主客体
  的气相 IP / EA 差；能量按分子、J² 按对做帧平均 (或逐帧)。速率 MLJ / Marcus / Miller–Abrahams。周期网络的零场迁移率张量
  用精确解 (可逆随机行走的均匀化；已与 Derrida 一维环、稳态主方程核对)，没有 KMC 噪声，也不受陷阱中平衡慢的影响；电场依赖
  用精确稳态主方程；KMC 作为可选检查。对照：无能量无序、同种分子内打乱能量 (同 σ、无空间相关)。给出各种分子上的平衡占据
  (客体陷阱)、平衡能量与 −σ²/kT 的比较、有效占据位点数 (有限尺寸提示)。
- **有限温度的 MLJ 速率** (`kmc --method jortner` 与跳跃模型同样修正)：量子模式既可放出也可吸收声子 (Bose 占据)，满足细致
  平衡。原来的 T = 0 形式缺少吸收热振动量子的上坡通道，ΔE ≫ λ_out 时上坡速率小几个数量级 (下坡与低温不变；无能量无序时
  结果变化 < 0.1%)。

## v1.48.0
- **薄膜能量无序** (`site-disorder`)：用电荷 + Thole 诱导计算薄膜中全部分子 (或指定残基) 的位点能 (`--mode static` 只算永久
  电荷，快)，态为阳离子 / 阴离子 (也可 S1 / T1)。多帧时把 σ 分成静态部分 (各分子帧平均能量的 σ，跳跃载流子感受到的无序)
  与动态部分，并给出静电项、诱导项各自的宽度。空间相关 C(r) = ⟨δE_i δE_j⟩/σ² (x、y 最小镜像)、第一壳层的相关值、相关
  长度，以及近邻位点能量差的宽度 (无相关时为 √2σ)。输出带坐标的各位点能量 CSV (供相关无序 KMC 使用)、JSON 与图。

## v1.47.0
- **Duschinsky 旋转可选** (`--duschinsky full|none`，`emitter-report --vib-model full|mr`)：none 按最大重叠配对模式、不混合；
  软芳基扭转的 MR-TADF 发光体用 `mr` (曲线坐标位移 + 无旋转)，PTZBN1/2/3 FWHM 217 / 230 / 144 meV (实验 212 / 218 / 170)。
- 坐标指示：宽窗口下三个箭头等长；沿视线的轴画成 ⊙ / ⊗，标签放在原点旁 (b、c 标签不再重叠)。
- 结构标题栏的化学式用下标 (C₇₈H₆₉B₂N₅、CH₂Cl₂)；表面分区改名“表面与出图”，按钮紧凑排列。

## v1.46.0
- 菜单改为三级 (参照 MedeA 的 Tools 菜单)：“电荷传输”“光物理”“薄膜与器件”下先列分组 (如能级与重组能、转移积分、迁移率
  模型、无序与形貌)，每个分组是一个子菜单，内含交互页面与命令；菜单栏用短名。
- **每个命令打开单独的计算窗口**：标签–输入框逐行排列，必填参数在前，可选参数可折叠；运行 / 复制命令行 / 关闭；
  下方显示输出与最新的图；窗口顶部有所属领域的色带。包含全部命令的命令面板仍在“窗口”菜单中。
- 工具栏不再重复领域菜单 (小屏幕上会被截断)，保留“模块总览”。

## v1.43.0
- **界面按性质领域组织** (参照 MedeA 的性质模块与 AMS 的任务面板)：菜单“电荷传输 (迁移率)”“光物理 (发光 / TADF)”
  “薄膜与器件”“计算”，各自列出交互页面与按分组排列的命令；工具栏带领域色的下拉按钮；**模块总览** (每个领域一张卡片，
  首次启动时显示，之后从工具栏打开)；命令面板可按领域筛选并显示每个命令所属领域；功能窗口顶部有所属领域的色带。
- **环境束缚的低频模** (tadf / spectrum / emitter-report 的 `--env-cage`、`--env-modes`；`lowmode-env`)：沿 S0 低频模
  加谐振束缚，中心为 S0 极小点、各态相同——受束缚的模变硬、态间位移变小 (λ、FWHM、Stokes 位移随之减小)；
  逐模束缚由分子在薄膜中的 MD 得到 (均分定理)，并以同一力场下自由分子的 MD 为参考，抵消力场误差。

## v1.42.0
- **`status`**：作业文件夹中每个 Gaussian / ORCA 作业的状态——完成、有虚频、出错并给出原因 (内存、临时盘、SCF、优化步数、
  内坐标、输入格式、缺 chk、MPI 等)、运行中、中断、未开始；缺少的 fchk；下一步 (formchk、batch2-gen、重新提交)；
  `--merge-from` 把另一台计算机上同一文件夹中已完成的输出 (连同 fchk) 合并过来；表格 `job_status.csv`。
- **`emitter-report`**：单个发光分子从作业文件夹到汇总——用现有最佳能级 (STEOM 校正的 TD-DFT；否则以实验 S1/T1 暂代；
  否则 TD-DFT) 运行 tadf (TVCF 速率、多态动力学、蒙特卡罗区间) 与 spectrum；f(S1) 取 STEOM，SOC 取 ORCA 作业 15，
  NAC 取作业 13；与实验 k_r、k_ISC、k_RISC、τ_p、τ_d、PLQY、峰位、FWHM 对比的表格；log10(计算/实验) 及 68% 区间的图。
- **薄膜中的静态无序** (`tadf --disorder`、`emitter-report --disorder`)：逐位点的 S1、T1、T2 位移 (film-sites JSON、
  表格如 MD 快照的 TD 能量，或带 S1–T1 相关系数的 `sigma:`)；每个位点各自的能隙；系综瞬态按实验方法分析 (瞬时、延迟
  分窗口单指数拟合，按时间分割产率) → 实验提取方式的 k_ISC、k_RISC，并给出延迟衰减非单指数性带来的范围；光谱加上非均匀展宽。
- 用真实输出 (cclib 测试数据) 检验 ORCA 6 的读取：STEOM / EOM / ADC(2) / TDDFT 能量 (先识别 ORCA 再识别 Gaussian)、
  ORCA 6 表格中的振子强度 (STEOM 取左右矩)；tadf 的不确定度增加实验提取方式的 k_ISC 与 τ_瞬时；没有态衰减到 S0 时不再报错。

## v1.41.0
- **ω 调节** (`omega-gen`、`omega-read`)：在一组 ω 上计算中性、阳离子、阴离子单点 (IOp 3/107、3/108)，
  J(ω) = sqrt[(ε_HOMO(N) + IP)² + (ε_HOMO(N+1) + EA)²]，抛物线插值求 ω*，并给出后续批次的 `--method`；ω 沿用到
  batch2-gen 与 ORCA 输入 (`RangeSepMu`)。
- **溶剂** (`batch1-gen --solvent`、`hl-gen --solvent`)：Gaussian PCM，第二批沿用，ORCA 用 CPCM。
- **ORCA SOC 输入** 15 / 16 (TDDFT `dosoc`，S1 与 T1 构型)，由 batch2-gen 生成。
- **变温对比** (`tadf --exp-temp`)：在实验温度下计算速率，计算与实验的 Arrhenius 活化能、rms log10 偏差并作图。
- **掺杂薄膜** (`site-charges-gen`、`film-sites`、`film-exciton`)：S0、S1、T1、阳离子、阴离子的 CHELPG 电荷；MD 薄膜中
  每个分子的位点能 (多组分 Thole 诱导)，给出能量无序 σ、固态 IP / EA、发光分子陷阱深度、发射的非均匀展宽；发光分子之间
  的 Förster (S1) 与 Dexter (T1，EHT 耦合超交换) 跳跃、KMC 扩散、扩散长度及供 `rolloff` 用的扩散控制湮灭常数。

## v1.40.3
- `batch1-gen --method`：b3lyp (默认，B3LYP-D3BJ)、pbe0、wb97xd、cam-b3lyp、m062x 或任意 Gaussian 方法；第二批与 ORCA NAC
  输入沿用第一批的方法 (ωB97X-D 在 ORCA 中对应 wB97X-D3)。
- hole-electron 按 Gaussian 的激发态编号标注 (50-50 计算中单重态、三重态混排)。

## v1.40.2
- **Hirshfeld 论文图** (`hirshfeld` 默认输出)：表面嵌在第一层近邻分子 (细棍状，前方分子剖除) 中；接触百分比条形图；
  按面积均匀采样 40 万点的高密度指纹图 (viridis，可用 --fp-cmap 换)；按接触类型分解的指纹图；各面板单独成文件，
  条形图与指纹图另有 PDF / SVG 矢量图 (字体可编辑)。给出多个 CIF 时另生成每行“表面 | 条形图 | 指纹图”的组图。

## v1.40.1
- 下拉菜单与菜单栏、正文同字号。
- Hirshfeld：溶剂合物的溶剂分子计入环境 (并报告溶剂接触占比)；视野按表面大小自适应；d_norm 色标上限 1.5。

## v1.40.0
- **Hirshfeld 表面** (`hirshfeld`)：由自由原子球对称密度直接从 CIF 计算，不需要量子化学计算；d_norm 着色 (红 = 短于范德华
  半径和的接触)，正反两面视图，二维指纹图及按接触类型分解 (C···H、H···H、C···C π–π 等的面积百分比)，表面积、体积；
  可导出 PLY 网格与逐顶点 CSV。
- **晶体场中的激发能** (`embed-gen`)：环境分子以 CHELPG 背景电荷表示 (Gaussian `charge`)，与同一几何的气相 TD 对比，
  给出 S/T 激发能位移和晶体中的 ΔEST；第 1 步只优化 H 并算 CHELPG。环境分子都是同一单体的对称像，一次 CHELPG 即可。
  与 ONIOM 不同，得到的是普通波函数，可直接做 hole-electron / orbital-fig 分析。
- **结果不再写进软件文件夹**：图形界面启动后的工作目录为“文件 → 设置工作目录”所选文件夹，未设置时为
  `文档\Mobilis_results`；命令面板的结果写在第一个输入文件所在的文件夹，输出区第一行显示输出位置。
  开发脚本移到 `tools/`；测试若在软件文件夹中留下文件即判为失败。
- 下拉菜单字号比正文大 1 磅 (原为 2 磅)。

## v1.39.0
- **前线轨道论文图** (`orbital-fig`，图形界面“波函数”页“论文图：HOMO/LUMO + 能级…”)：格点三次插值加密、梯度法向、
  Taubin 平滑的等值面，带高光的光照；默认等值取包含 80% |ψ|² 的值；各轨道统一视角 (分子平面朝向观察者)；
  能级图与能隙；给出 |φ_H||φ_L| 重叠与 HOMO/LUMO 质心距离；可导出 cube、VMD (.vmd) 与 PyMOL (.pml) 脚本。
- **空穴–电子分析** (`hole-electron`)：由 Gaussian TD 输出与 fchk 计算 Sr、D、H、t、Δσ，判断局域激发 / 短程 CT / CT，
  作空穴 (蓝)、电子 (绿) 分布图 (Liu, Lu, Chen, Carbon 2020)。
- **结构变化** (`geom-diff`)：S0/S1/T1 等结构叠合后的 RMSD、逐原子位移着色图、变化最大的键长。
- 图形界面中轨道等值面也改为平滑曲面。

## v1.38.1
- 测试在中文 Windows 上也能通过：子进程输出统一按 UTF-8 读写；测试不再受图形界面保存的语言影响；
  模拟 GROMACS 的测试改为跨平台；未安装 PyYAML 时跳过 phonopy 测试。
- 多态动力学的 PLQY 严格 ≤ 1 (舍入误差)。

## v1.38.0
- **速率基准测试集** (`bench-gen`、`bench-run`)：蒽 (k_r、k_ISC)、薁 (k_IC)、二苯甲酮 (k_ISC)、4CzIPN 与 DABNA 类 MR-TADF，
  与文章同一计算级别；参考值附出处，并列出文献中的 TVCF 结果；`bench-run` 给出计算/实验的 log10 比值表。
- **第一批作业生成** (`batch1-gen`)：由 CIF (自动取主体分子)、xyz、gjf 或输出文件生成 S0、S1、T1、阳离子、阴离子的
  opt+freq 输入，附 Windows 脚本。`batch2-gen --only 06,07,13` 只生成 SOC 与 NAC 作业，ORCA NAC 输入也可由 S1 的 .out 生成。

## v1.37.1
- 凡是读 freq fchk 的地方 (tvcf、tadf、spectrum、reorg-decomp、ht-gen 等)，现在也直接接受 **Gaussian 频率计算的输出
  (.log / .out，读归档段，不需要 formchk；Windows 版的 | 分隔符同样支持)** 和 **ORCA 的 .hess**。在 PTZBN1 的真实输出上，
  153 个频率与 Gaussian 打印值的偏差 < 0.01 cm⁻¹。
- 修正：多态动力学在速率跨越很多个数量级时 (如 k_TT ~ 10¹¹ 与 RISC ~ 10⁰ 并存)，本征展开的数值误差可使 PLQY 略大于 1；
  现在总量子产率由线性方程直接求解，延迟部分 = 总量 − 瞬时部分。

## v1.37.0
- **消融分析** (`tadf --ablate`，可加 `--exp k_RISC=…`)：从完整模型出发，依次关闭 Duschinsky 混合、HT、自旋–振动耦合、T2/T3
  与高精度能量校正，列出各速率的变化以及与实验的对数偏差。
- **效率滚降** (`rolloff`)：含 TTA、STA 的稳态激子动力学，给出 EQE(J)、J90、J50 与稳态三重态寿命；可由实验点拟合 k_TT。
- **EQE 拆解汇总** (`eqe-series`)：各发光体的 Θ、η_out、η_激子、计算与实验 EQE、隐含的 γ·χ，表格与图。
- **分子形状描述符** (`shape`)：尺寸、长宽比、平面度、跃迁偶极方向与平躺时的 Θ。

## v1.36.0
- **出光与 EQE** (`outcouple`)：器件多层膜中偶极发光的平面波展开，给出出射到空气、衬底模、波导模与吸收、表面等离激元各占多少，
  以及 Purcell 因子；对发射光谱和发光位置取平均；η_out(Θ) 扫描；EQE = γ·η_激子·η_out，η_激子 由 TADF 动力学求得
  (25% 单重态 / 75% 三重态，k_r 乘 Purcell 因子)。
- **水平偶极比 Θ** (`theta`)：跃迁偶极取自 Gaussian TD 输出；取向来自成膜 MD (含深度分布)、晶面 (hkl) 或序参数。
- **蒸镀成膜 MD** (`film-setup`、`film-run`)：主体与发光体按掺杂比例逐批沉积到冻结衬底上 (GROMACS，可中断续算)，
  结束后直接用 `theta --film` 求 Θ。多个 Sobtop itp 的 [atomtypes] 合并写入 topol.top (`md-setup` 同样适用)。

## v1.35.0
- **动态无序下的跳跃迁移率** (`hopping`)：弱耦合晶体 (2|V|/λ ≪ 1，MR-TADF 发光体的典型情形) 的速率用 ⟨V²⟩ = ⟨V⟩² + σ_V²
  (快涨落、非 Condon 极限)，⟨V⟩、σ_V 取自 `ceds mc / md / traj` 的结果；Marcus、MLJ 或 FGR 速率；晶胞内全部分子的晶体图上
  求精确的零场张量，同时给出静态与动态迁移率，可选 KMC 检验。对称性使 ⟨V⟩ ≈ 0 的二聚体只通过 σ_V 传输。
- **溶剂化晶体** (`cif-clean`)：区分主体与溶剂分子，读取 SQUEEZE / Olex2 溶剂掩蔽的空腔 (折合每个主体分子的溶剂数)，
  计算主体晶格的溶剂可及空隙，写出去溶剂的 P1 CIF。
- **GROMACS 晶体 MD** (`md-setup`)：CIF + Sobtop 的 itp/top → 按成键图匹配原子顺序、超胞、约化三斜盒子、topol.top、各温度的
  EM/NVT/NPT/产出 mdp、run_md.bat / run_md.sh；产出轨迹 (每 5 fs 一帧) 直接给 `ceds traj`，再给 `hopping`。
- **第二批作业** (`batch2-gen`)：由第一批的 gjf 生成 S1、T1 极小点的 PySOC TD 计算 (保留 rwf)、四点法单点、极化率、ORCA S1–S0
  NACME 输入，以及 run_pysoc.bat。
- **多晶体汇总** (`series`)：由各晶体 optoel 的 JSON 生成表格、四联图，以及与实验值的秩相关。
- **界面**：新增“命令面板”页，所有命令行功能都有自动生成的表单 (文件框、选项、后台运行、显示生成的图)；菜单与下拉列表字体
  加大。

## v1.34.0
- **经 T2 的自旋–振动 RISC** (`ht-read` → `ht_sv.csv`，`tadf --ht-sv`)：由 HT 作业的三重态能隙求 T1–T2 线性振动耦合
  (LVC 模型)，二阶耦合 V(S1,T2)λ/ΔE 加入 S1–T1 耦合，按随机相对符号给出平均值与范围。
- **混合精度能量** (`hl-gen`、`hl-energies`、`tadf --energies`)：ORCA STEOM-DLPNO-CCSD 输入；由 ORCA STEOM / TDDFT 或任意
  表格的垂直能量校正 DFT 的 S1、T1、T2、T3 绝热能量。
- **固态环境**：`oniom-gen` (由 CIF 建 ONIOM QM:UFF 团簇，UFF 原子类型，可选嵌入电荷)，`tadf` / `spectrum` 的
  `--qm-atoms` (团簇 Hessian 的 QM 块，环境固定)；`aggregate` (晶体的 Holstein 激子光谱，单粒子近似：Davydov 劈裂、H/J
  特征、0–0/0–1 比、相干数、FWHM，掺杂薄膜的稀释，静态与 MD 无序；与 Clark–Spano 公式一致)。
- **低频模** (`modes`、`--curvilinear`、`--freeze-below`)：逐模 λ、大振幅模、逐一去掉模的速率；内坐标位移消除大幅扭转的
  直线坐标假象。
- **不确定度** (`tadf --unc-gap/--unc-soc/--unc-tn/--unc-ktt`)：蒙特卡洛给出 k_ISC、k_RISC、实验提取的 k_RISC、τ_延迟、
  PLQY 的区间，关联函数只算一次。
- **一次计算输运与光物理** (`optoel`，项目模板 `optoelectronic`)：空穴/电子 Marcus 迁移率与输运区间、由 fchk 求 λ、TADF
  速率、发射 FWHM、Davydov 劈裂与聚集体发射。

## v1.33.0
- **读取其他程序的耦合** (`socnac.py`)：SOC 来自 PySOC (Gaussian TDDFT；表格或 CSV)、ORCA (SOCME) 或表格
  (`tadf --soc-file`)；NAC 来自 Gaussian TD 频率作业的输出或 fchk、ORCA 或表格。
- **TADF 动力学加入高位三重态** (`tadf --e-t2/--e-t3`，可选 `--t2/--t3` fchk，`--k-tt`)：TVCF 计算 S1 ⇄ Tn 的 ISC/RISC，
  三重态间内转换按细致平衡，给出本征寿命、量子产率、各三重态在 RISC 通量中的份额、三重态预平衡 k_RISC，以及按实验方法
  (τ/Φ 两态模型) 提取的速率；用文献的 τ、Φ 复现 N[B-N-B]N-2B/4B 报道的 k_r 与 k_RISC。
- **Herzberg–Teller 导数** (`ht-gen`、`ht-read`、`htderiv.py`)：沿选定简正模 ±δ 的 Gaussian 输入 (SOC 取核平面外模)、
  带 PySOC 的 Windows 运行脚本、对齐态符号 (偶极) 或由 |V|² (SOC) 求导；`tadf --ht-soc/--ht-dipole`，RISC 用变换到
  T1 简正模的 SOC 导数 (保持细致平衡)。
- **振动分辨光谱** (`spectrum`、`spectra.py`)：吸收、荧光、磷光，峰位、FWHM (nm、meV)、Stokes 位移、高斯展宽，与实验
  光谱比较 (CSV、PNG、JSON)。
- **TVCF 提速**：每个时间步每个矩阵只做一次 Bunch–Kaufman 分解，时间步由谱宽决定，按阻尼后的被积函数提前结束：大分子快
  10–30 倍 (480 个模每个关联函数 2 核约 2 分钟，0.5 GB)，速率变化 < 10⁻⁵ (`tests/bench_tvcf.py`)。

## v1.32.0
- **CEDS 使用外部 MD 轨迹** (`exttraj.py`，`ceds traj`)：热采样可以来自 GROMACS、OpenMM、LAMMPS、AMBER 等程序，分子可以是
  柔性的、带侧链，力场不限 (GAFF、OPLS-AA、CHARMM、拟合力场)。直接读取 .gro、.pdb 与 LAMMPS 文本 dump (三斜盒子，折回、
  未折回或分数坐标)；.xtc / .trr / .dcd / .nc 经 MDAnalysis 或 mdtraj 读取。按共轭核的质心与取向把分子分配到晶体超胞的
  格点，核原子与参考单体一一对应，每帧拟合参考核，并报告拟合 RMSD (核形变)。NPT 轨迹的盒子涨落不进入二聚体坐标。分析与输出
  与 `ceds md` 相同 (σ_V、τ_c、TLT μ、晶格稳定性检查、`--frame-tlt`)。把刚体 MD 轨迹打乱后写成 GRO、PDB、LAMMPS 文件，
  读回的二聚体坐标在各格式的精度内一致 (`tests/test_v55.py`)。

## v1.31.0
- **热振动关联函数 (TVCF) 激发态速率** (`tvcf.py`)：由两个 freq fchk 建立含频率变化与完整 Duschinsky 转动的谐振态；
  辐射速率与发射光谱 (FC 与 Herzberg–Teller)、内转换 (促进模式，非绝热耦合矢量)、系间窜越与反系间窜越 (旋轨耦合，FC 与
  旋–振耦合)。命令 `tvcf` (单个过程) 与 `tadf` (S0/S1/T1：k_r、k_IC、k_ISC、k_RISC、T1 衰减，再解 S1/T1 动力学，给出瞬时 /
  延迟寿命与量子产率)；界面在“激发态/光谱”页。与精确的振动态求和对比 (一维与二维，频率变化、Duschinsky 转动、HT、
  促进模式；偏差 1e-13 至 3e-5)，并与位移谐振子 FGR 速率和细致平衡对比 (`tests/test_v52.py`)。174 个模式约 2 分钟。
- **形变势能带迁移率** (`dp.py`)：`dp-gen` 写出应变晶胞 (CIF 或 POSCAR) 与应变表格，`dp` 拟合弹性常数 C 与形变势 E₁，
  给出 Bardeen–Shockley 迁移率 (三维与二维) 以及晶体紧束缚能带上按形变势弛豫时间的玻尔兹曼输运 (不假设抛物带)；
  抛物带时玻尔兹曼结果回到 Bardeen–Shockley (`tests/test_v53.py`)。
- **项目文件** (`*.mobilis.json`，`project.py`)：`project new` (模板 crystal / emitter / deformation)、`project check`
  (用真实参数解析检查每一步)、`project run` (每步的日志与状态，`--only`、`--start`、`--set`)、`project show`。
  界面：文件 → 保存项目 / 打开项目，保存全部功能页的设置。
- **分步教程**：`docs/tutorials` 中 6 篇教程，演示文件在 `examples/` (`tests/test_v54.py` 检查每条教程命令的参数，并运行
  使用演示文件的命令)。
- **pip / conda 安装**：wheel 含数据文件 (此前包中缺少原子密度文件)，入口 `mobilis` 与 `mobilis-gui`，可选依赖 `[fast]`、
  `[md]`、`[all]`；`environment.yml` 与 conda-build 配方。

## v1.30.0
- **量子核隧穿 (费米黄金规则，全部振动模式)**：新模块 `tunneling.py`，跳跃速率 k = |V|²/ħ² ∫ dt exp[iΔG t/ħ − G(t)]，
  使用两种电荷态全部分子内模式的黄昆因子 (`reorg-decomp` 输出的两个 `*_modes.csv`)，可加经典部分 (外重组能，或
  `--classical-below` 以下的低频模式)。全部模式取经典时回到 Marcus，单个高频模式时回到 Marcus–Levich–Jortner
  (误差均 < 0.2 %，`tests/test_v51.py`)。
- 新命令 `tunneling --modes X_neutral_modes.csv X_ion_modes.csv --cif X.cif --temps 100,200,300`：各温度下
  k_FGR/k_Marcus、k_MLJ/k_Marcus 与零场迁移率 (解析张量，加 `--kmc` 同时跑 KMC)，写入 CSV。`kmc --rate fgr --modes …`
  在晶体图 KMC 中使用同样的速率 (可加电场与能量无序)。
- 界面的"方法比较"页与 `compare_methods` 可加入"FGR 张量"与"KMC (FGR)"两行 (勾选"加入量子核隧穿")，模式取自分解页。

## v1.29.1
- **一次运行只用一种语言**：中文界面下，原来以英文写的提示与帮助改为中文显示；英文界面下，剩余的中文提示也已翻译
  (新增约 400 条，`_cli_i18n_more.py`，包括 argparse 自身的提示、`diagnose` 与逐帧 TLT 的报告)。`tests/test_v50.py`
  在两种语言下检查代码中的全部提示与帮助，并实际运行 `diagnose` 和两个帮助页面；新加的提示若没有翻译，测试会失败。
- 程序退出时关闭 EHT 工作进程 (Windows 下不再出现 "Exception ignored ... weakref_cb")。

## v1.29.0
- **ORCA 与 xtb 计算层级**：扫描与主动学习可用 ORCA (任意泛函与基组，`scan level --engine orca --method "B3LYP D3BJ"
  --qc-basis def2-SVP`，学术免费) 或 xtb (GFN1/GFN2，每个二聚体数秒) 计算耦合。单体 A 只算一次 (`run_mono.sh` / `.bat`
  → `mono.molden.input`)，每个二聚体算 B 与 AB；耦合由 Molden 文件 (`orca_2mkl -molden`、`xtb --molden`) 的二聚体投影得到，
  B 的轨道相位按 p 系数与参考单体对齐，整个扫描中 V 的符号一致 (与 ADF 冻结片段相同)。生成 bash 与 Windows 批处理；
  预检查、收集、曲面拟合与 `ceds al` 用法与 ADF 层级相同。程序不在 PATH 中时用环境变量 `ORCA_EXE` / `XTB_EXE` 指定。
- **numba 加速 EHT 基线** (可选，`pip install numba`)：分子间重叠块改为编译的循环并筛除可忽略的高斯原函数对，
  结果与原来一致到机器精度；未安装 numba 时仍用 numpy。`python tools/bench_eht.py 晶体.cif` 可在本机比较两者速度。

## v1.28.3
- **并行 EHT 修正线程过载**：工作进程改为每个只用 1 个 BLAS/LAPACK 线程。此前每个工作进程默认开与核数相同的 BLAS 线程
  (MKL / OpenBLAS)，J 个进程同时运行时机器上有 J × J 个线程，并行 EHT 可能比单进程还慢 (红荧烯 MD 耦合统计由
  几十分钟拖到几小时)。5 万个构型以上的批量计算报告进度。数值不变。

## v1.28.2
- **MD 耦合统计显示进度**：`ceds md` 跑完 MD 后，逐个二聚体报告构型数；构型数 ≥ 2 万时报告进度与剩余时间
  (Δ-GP 曲面的每个构型都要算 EHT 基线：红荧烯 1×12×8 超胞每个二聚体 1.4×10^5 个构型)。数值不变。
- **轨迹自动保存与重用**：轨迹默认连同设置 (温度、超胞、MD 参数、力场、电荷、晶格) 保存到当前文件夹的
  `md_traj_<cif>_<超胞>`，再次运行同样的计算时直接读取，不再重跑 MD。`--rerun-md` 强制重跑，`--no-save-traj` 不保存，
  `--save-traj DIR` 指定文件夹。

## v1.28.1
- **逐帧 TLT 提速**：耦合统计 (高斯与 MD 分布抽样、形状、相关) 用约 300 帧 (`--frame-stride K` 指定每 K 帧取 1 帧；30 ps、20 fs 一帧时 K = 5)，
  逐帧哈密顿量仍是同样的 N 帧；每算完一条键报告进度与剩余时间。
- **EHT 基线并行**：Δ-GP 曲面的 EHT 基线在大批量计算 (MD 耦合、逐帧 TLT) 时用多进程 (`--jobs N`，默认全部 CPU 核)。
  红荧烯 1×12×8 超胞的逐帧 TLT 一步由约 13 h 降到 8 核 1 h 以内。

## v1.28.0
- **激子输运 `exciton`**：跃迁电荷由内置 INDO/S–CIS 计算或读取 Gaussian TD-DFT 输出 (`--charges log`，`--write-gjf` 写输入)；
  晶体中全部近邻对的 TrESP 激子耦合 (光学屏蔽 f = 1/n²)、k = 0 Davydov 劈裂、Marcus 激子跳跃速率 (`--lambda`)、扩散张量、
  扩散长度 L = (2Dτ)^1/2 (`--tau`) 与 KMC 检验 (`--kmc`)。`--md-ps` 另做刚体 MD，给出激子耦合的热统计 ⟨V⟩、σ_V。
- **区间校准检查 `ceds al --al-calib-report`**：只报告，不写新一轮。每个近邻对给出两种载流子的 c_LOO、标准化留一残差落在 ±1.96 内的比例，
  以及 c = 1.5、2.0、2.5 与 c_LOO 下 σ_V 的 95% 半宽；写出 `<名称>_calib_report.json`。
- **`ceds md` 晶格稳定性检查**：每个温度检查 U_eq 与 CIF 晶体学值之比 (> 2 倍警告)、采样段后半段与前半段 U_eq 之比 (> 1.3)、
  首末四分之一段分子质心的偏移 (> 0.5 Å)，多个温度时检查 U_eq/T 相对最低温度 (> 1.5 倍；简谐晶格 U_eq ∝ T)。
  失稳的温度在汇总与 CSV (`U_eq_growth`、`drift_max_A`、`lattice_stable`) 中标出。

## v1.27.0
- **光电导 `photocond`**：计算光照下的光生载流子与光电导。输入激光波长、吸收系数、膜厚与反射率、光强 (可给多个值，W cm⁻²) 或脉冲能量密度、
  电场、温度、电子与空穴迁移率 (直接给出，或从 `ceds md` 结果按温度读取)、介电常数、激子结合能 (`--eb`，或 `--et` 与 `--eopt`) 和单重态激子寿命。
  对每个光强与电场输出：激子产生率、自由载流子产率 η (Onsager–Braun 解离与激子衰减 (如单重态裂分) 竞争)、自由载流子产生率 G = η g、
  稳态浓度 n (Langevin 复合，`--zeta` 为缩减因子；`--tau-trap` 加陷阱复合)、载流子寿命、Δσ = e n (μe + μh) 和光电流密度。
  给出多个光强时打印 Δσ ∝ I^k 的局部指数 k (0.5：Langevin 双分子复合；1：单分子复合)。`--fluence` 另给出短脉冲后 Δσ 的衰减。
  图形界面新增“光电导”页（迁移率菜单）：迁移率可手动填写或从 `ceds md` 结果读取，ε 可取极化位点能页的值；结果表含指数 k，
  并绘出 Δσ–光强、η–电场与脉冲后 Δσ(t) 三图，可导出 CSV 与 PNG。
- **区间校准 `ceds al --al-calib loo`**：每个近邻对的校准因子由其 DFT 点的留一法标准化残差给出 (同一点的全部对称像一起留出；固定超参数、
  重新估计基线系数的解析式)。默认仍为固定因子 c = 2.0；两种方式下结果表都列出各对的 c_LOO。
- `ceds md`：每个温度的 MD 每完成 5% 的步数报告一次进度、已用时间与预计剩余时间。

## v1.26.0
- **逐帧 TLT `ceds md --frame-tlt [N]`**：在 MD 超胞上用 N 个 MD 帧 (默认 24) 的哈密顿量计算瞬态局域化迁移率，
  并在同一格子上与两种独立抽样比较：每条键按 N(⟨V⟩, σ_V) 抽样 (通常的 TLT)，以及按该类键的 MD 实际分布抽样。
  三者之差把高斯近似的误差分成"分布形状"与"键间相关"两部分。输出每类键耦合的偏度、峰度，以及共用一个分子的两条键之间的耦合相关系数，
  表格写入 `<out>_frames.csv`。超胞在两个传输方向上至少 8 个晶胞 (建议 12–16，例如 `--supercell 12,12,2`)；含对映异构分子的晶体不适用。
- **耦合曲面数据库 `db add / list / export`**：每个晶体一个文件夹，存放算完的 DFT 二聚体 (`dimers.csv`，列与 `all_results.csv` 相同，含能量分解)、
  坐标 (`structures.xyz`) 和 `record.json` (分子式、点群、晶胞、空间群、CCDC 编号、计算级别、主动学习轮数与各对 DFT 点数、重组能、
  MD 统计、μ(T)、快照检验)。`--no-cif` 只记录晶胞与编号、不复制结构文件；`db export` 把所有晶体的二聚体合并成一张表，供训练模型使用。
- 刚体 MD：邻接表先按分子质心距离筛选 (分子对列表不变，大超胞构建快得多)。

## v1.25.0
- `diagnose --uq`：以概率给出输运区。最大耦合按四晶体基准中 EHT×k 相对 B3LYP 二聚体投影的误差抽样，λ 与声子 σ_J/|J|
  取对数正态分布；输出 P(跳跃)、P(瞬态局域)、P(类能带)、2|J|/λ 的 90 % 区间以及决定不确定度的输入 (`--lam-rel`、`--uq-samples`、`--seed`)。
- 扫描项目：手动删除的扫描文件夹会被跳过并给出警告，`ceds` 不再因此中断。

## v1.24.0
- **命令行默认英文**：全部子命令的帮助与输出信息改为英文 (投稿 Computer Physics Communications 时审稿人需要运行程序)；
  中文用 `python -m mobility_tool --lang zh <子命令> ...` 或环境变量 `MOBILIS_LANG=zh`，图形界面里切换过语言的用户也沿用界面的设置。
- `kmc-validate --cif 晶体.cif`：加入多分子晶胞的晶体图 KMC 与均匀化精确解的比较 (软件内 EHT 转移积分)。
- 新增 `examples/test_run`：不需要 Gaussian / ADF 的完整测试算例 (约 40 s)，含期望输出并自动逐项比较；
  新增英文用户手册 `docs/USER_MANUAL.md` (含全部命令参考)。
- **传输机制诊断 `diagnose`**：由 CIF 与两个重组能，用软件内 EHT 耦合与刚体简谐声子在几秒内给出 2|J|/λ、σ_J/|J|、层间/层内耦合比与前线轨道的 π 成分，
  判断跳跃 / 中间区 / 瞬态局域化，并给出推荐的模型与命令 (阈值见 mobility_tool/diagnose.py 的说明)。
- **π 前线轨道识别**：EHT 计算给出 HOMO/LUMO 的 π 成分 (重原子 p 轨道沿局部法向的分量)，HOMO 或 LUMO 是 N/O 孤对等 σ 轨道时给出警告；
  `eht-ti`、`kmc`、`tlt` 加 `--pi` (Python 中 `pi=True`) 改用最高占据 / 最低空的 π 轨道。四氮杂芘类分子 EHT 的 HOMO 是孤对 σ 轨道 (π-HOMO 为 HOMO-2)。
- CIF 读取：循环表头之间有空行的文件 (部分 CCDC 旧文件) 不再报错。
- **分子坐标系修正**：单体 (如气相优化结构) 按惯量主轴放到晶体分子上偏差较大时 (主惯量近简并的赝对称分子，如 mer-Alq3)，
  改用重原子最小二乘拟合确定坐标系。此前这类分子在晶体中可能被转错几十度，MD 晶格能为正 (β-Alq3：+22 → −27 kcal/mol；用晶体单体 −39)。
- ZINDO：与参考单体只能非真转动叠合的分子 (非平面分子的反演 / 镜像) 改用完整的二聚体 INDO/S 投影，不再中止。

## v1.23.1
- **标量迁移率改用无规行走式**：`mobility` 与界面中的标量 D 改为 D = (1/2n) Σ k r² (n = 3 时等于迁移率张量的迹 / 3)。
  此前默认输出的 Deng–Goddard 式 D = (1/2n) Σ r² k P 多乘了跳跃概率、没有除以停留时间，系统偏小约有效近邻数倍
  (例如蒽电子 0.33 对 1.84 cm²/Vs)；现在只作为对比另行输出 (JSON 键 `mobility_DG_cm2_Vs`)。
  `compare` 的 marcus_scalar 方法保持 Deng–Goddard 式，名称中注明“供对比”。
- `polar` 外推图横坐标单位显示修正。

## v1.23.0
- **声子分辨的动态无序 (`ceds phonons`)**：全晶体刚体晶格动力学 (与 `ceds md` 同一力场) → q 网格上的 6Z 支声子 →
  每支声子对每个二聚体转移积分涨落 σ_V 的贡献，以及去掉这一支时 TLT 迁移率的变化，用来找出限制迁移率的“杀手声子”。
  - 固定实验晶胞的刚体弛豫；力常数只需移动参考晶胞中的 Z 个分子；q 网格与超胞相容 (等价于超胞 Γ 点，已用力常数矩阵
    直接求逆验证)。
  - 非局域电声耦合 g = ∇V · (J_A ε_A + J_B ε_B e^{2πiq·t})：耦合曲面 (DFT 主动学习 GP、扫描曲面或软件内 EHT) 的梯度 ×
    二聚体几何参数对 12 个刚体坐标的雅可比矩阵。经典或量子 (`--ph-quantum`) 振幅。
  - 每支声子的运动成分 (沿长轴 / 短轴 / 法线的平移与转动)，σ² 的频率分布与运动分布；`--ph-gamma` 另给出只用 Γ 点的
    常见做法作对照；`--ph-htau-auto` 用 σ² 加权的平均 ħω 作为 TLT 的 ħ/τ。
  - 输出 CSV (各支、各二聚体、各 q 点) 与谱密度 / Δμ 图。Python 接口：`mobility_tool.phonons`。
  - **外部 DFT 声子** (`--ph-external mesh.yaml`)：读 phonopy 的 mesh.yaml / qpoints.yaml / band.yaml (VASP、QE、CRYSTAL 等
    经 phonopy 接口)，代替力场声子。原子按元素和周期距离自动与 CIF 中的分子对应 (原子顺序、笛卡尔系取向、Å/bohr 均可不同)，
    每个模的原子位移按质量加权投影到各分子的刚体平移和转动上，报告每支的刚体成分 (分子内形变对耦合的影响不计)。
    phonopy 设置：晶胞与 CIF 相同 (`PRIMITIVE_AXIS = 1 0 0 0 1 0 0 0 1`，可以是 DFT 优化后的晶胞)，`MESH = na nb nc`，
    `GAMMA_CENTER = .TRUE.`，`MESH_SYMMETRY = .FALSE.`，`EIGENVECTORS = .TRUE.`。

## v1.22.1
- `polar`（极化位点能 P±）：晶胞中对称等价的分子只算一次，其余直接沿用 (判据：把分子映到分子并保持晶格和全部原子电荷的
  等距变换，含单体自身的对称操作)。萘、蒽、菲、红荧烯等全部分子等价的晶体耗时减为 1/Z；并五苯 (P-1) 的两个分子不等价，照旧分别计算。
  等价分子的位点能差为严格的零，不再带团簇截断的数值噪声。
- 计算包 `collect.py`：子命令的输出直接显示 (可看到 `polar` 的进度)，强制 UTF-8 输出，失败时给出提示。

## v1.22.0
- **角分辨迁移率默认改用修正式**：μ(φ) = e/(2k_BT) Σ W_i r_i² cos²γ_i cos²(θ_i − φ)，即无规行走迁移率张量在 φ 方向的投影。
  Wen 等 (PCCP 2010) 的原式多乘了跳跃概率 P_i 而没有平均停留时间的倒数 ΣW：整体偏低约有效近邻数倍，并按 W_i²
  加权压低弱路径。四个有完整飞行时间数据的晶体 (萘、蒽、α-苝、菲) 上，各分量与实验之比的对数均方根由 1.95 降到 0.71。
  原式保留为选项：命令行 `mobility2d / mobility3d --model wen`，界面“角分辨迁移率”中的“公式”。
- 新增作图函数 `plots.figure_coupling_parity`、`figure_angular_benchmark`、`figure_benchmark_errors`。

## v1.21.2
- 修正 ZINDO/MOO：晶体中由滑移面 / 螺旋轴产生的分子原子顺序可能与参考分子不同，此前按原子序号刚性叠合会得到错误的 J
  (例如蒽、苝中部分二聚体差几倍)。现在按元素和几何自动重新对应原子 (命令行 `zindo pair`、界面与 Python 接口)。
- 迁移率张量按晶体点群平均：`crystal` 导出的 dimers.json 记录点群；每个晶胞多于两个分子 (如 Z = 4 的苝) 时，
  单个参考分子的近邻不满足晶体对称，此前张量出现本应为零的分量。旧的 dimers.json 可用 `mobility --cif` 补上点群。
- 注意：Z > 2 或分子间跳跃不成 ±v 对的晶体，单参考分子的随机行走张量只是近似；精确值用 `kmc`
  (或 Python 接口 `kmc.analytic_equivalent_sites`)。

## v1.21.1
- ADF 二聚体输入的片段映射容差由 0.01 改为 ADF 建议的 0.1：C8-BTBT 的一个构型中 ADF 求出的转动偏差为 0.028
  (片段 B 实为 A 的精确刚体像，误差 5e-11)。已生成的 `.run` 用 `python -m mobility_tool.fix_adf_tol <目录>` 更新
  (默认 --tol 0.1)。

## v1.21.0
- `ceds al --al-goal mu`：以迁移率为目标的主动学习。把各近邻对曲面的后验协方差线性化地传递到 TLT 迁移率
  (dμ/d⟨V⟩、dμ/dσ_V 用中心差分)，每轮在全部近邻对中按 μ 的后验方差共选 `--al-batch` × 对数 个构型；
  μ 的 95% 区间半宽 ≤ `--al-mu-target` (默认 0.01) 时停止。并五苯回测：128 个 DFT 二聚体时两种载流子的 μ
  误差均 < 0.3% (IMSE 168 个)。已有任务可用 `--al-goal sigma / mu` 切换，已算数据全部保留。
- `ceds al --al-budget [N]`：迁移率的误差预算 (曲面后验、热运动样本、TLT 无序实现数、其它 ħ/τ、
  `--al-budget-sigma-e` 给出的位点能无序)，每项只改变一个因素。
- TLT 的速度矩阵改为稀疏计算，并跳过不在平面内的方向 (结果不变)。
- 某一轮的扫描目录被删除时，`ceds al` 按保存的选点重新写出该轮 (构型、编号、批处理不变)。

## v1.20.4
- ADF 二聚体输入改为 `SYMMETRY NOSYM tol=0.01`。ADF 用数值方法求主片段 (mono.t21) 到片段 B 的转动，长分子末端的误差会超过
  默认容差 1e-3 而报 `NO TRANSFORMATION FOUND` (C8-BTBT：最大偏差 0.0045，而 B 与 A 的刚体叠合误差为 6e-11)。
  耦合值不受影响；已生成的 `.run` 可用 `python -m mobility_tool.fix_adf_tol <目录>` 补上容差。
- `polar --gjf` 会先建立输出目录。

## v1.20.3
- 主动学习的区间标定改为沿主动学习路径进行 (此前混入了随机选点的序列)：并五苯 52 次检查中，未放大的 σ_V 95% 区间
  覆盖 DFT 值的比例为 Δ-GP 77%、普通 GP 62%；放大 2.0 倍后为 98% / 96%。两种曲面的放大系数统一为 2.0
  (原来 GP 1.5、Δ-GP 3.4)。按收敛判据自动停止时，四个近邻对共需 138 个 DFT 二聚体 (Δ-GP；普通 GP 218 个)，
  停止时 σ_V 误差 ≤ 1.3%。原来的 3.4 过于保守 (Δ-GP 要 178 个)。曲面本身不变；正在进行的任务下一轮起按新判据收敛。

## v1.20.2
- 修正：迁移率表中给出 x, y, z 的路径，r / θ / γ 一律按矢量与当前传输平面计算。此前若载入的配置文件里同时写了 θ = 0，
  会沿用这个值，角分辨图把所有路径当成同一方向 (μ_min ≈ 0)。更换传输平面时表中的 r / θ / γ 也随之更新。

## v1.20.1
- 界面与文档中不再引用其它商业软件的名称：橄榄色标题栏的配色主题改名为“经典灰”，结构背景改名为“深蓝渐变”。
  旧设置中保存的主题名会自动回到默认主题。

## v1.20.0
**Δ-学习耦合曲面** (`ceds al`，新任务默认开启)：
- GP 的均值不再是常数，而是 β₀ + β₁·V_EHT(q)：软件内 EHT (每个构型约 10 ms) 给出耦合随几何变化的主要形状，
  GP 只学习 DFT 与缩放后的 EHT 之差。β 由数据估计 (通用克里金 / REML)，自动处理 EHT 的整体低估与符号；
  β 的不确定度计入后验方差。EHT 的 B 分子用同一套单体轨道旋转得到，相位与 ADF 片段法一致。
- 并五苯回溯检验 (400 个 MD 快照的直接 ADF 计算作检验集，四个近邻对)：主动学习时每个近邻对 16 个 DFT 点即可使
  耦合 RMSE < 1 meV (普通 GP 需要 40 个)，σ_V 误差 < 5% 需要 24 个 (普通 GP 32 个)，TLT 迁移率误差 < 5% 需要 12 个
  (普通 GP 20 个)。
- 后验区间的标定：Δ-GP 的区间放大 3.4 倍 (CI_INFLATE_DELTA)。v1.20.3 重新标定为 2.0，见上。
- 每轮报告 EHT 基线与已算 DFT 的相关系数；r < 0.8 时提示 (曲面仍然正确，只是优势变小)。
- `--al-delta auto|on|off`：已有任务保持原设置，on / off 可随时切换 (已算的数据全部保留)。

**曲面不确定度 → 迁移率**：收敛后自动把 GP 后验传递到 TLT 迁移率 (`--al-mu-draws`，默认 30 次抽样)，
给出只含耦合曲面误差的 μ 95% 区间。Python 接口 `alsurface.mu_posterior`。

修正：
- smoke_gui 在 Windows 上的两处测试问题：程序路径按规范化路径比较 (/tmp/fakeams 与 C:\tmp\fakeams)；
  本机没有 bash 时跳过运行模拟 ADF 脚本的几项。

## v1.19.1
- 修正：“最近打开的结构”中有已删除的临时文件时，Windows 上 (拒绝访问) 每次打开“文件”菜单都报错。失效记录现在自动清除。
- 测试不再把临时文件写进用户自己的最近文件列表 (smoke_gui 此前在设置隔离配置之前就打开了 t.cif)。
- test_gui_real：先测英文界面再测中文，避免两个主窗口同时存在；Windows 上窗口尚未完成布局 (宽度为 1) 时等待后再测量，不再误报“截断”。

## v1.19.0
**流程图 (任务 → 新建流程…，Ctrl+L，工具栏“流程图”)**：
- 把多个阶段串成一个任务一次运行：Gaussian (结构优化 / 四点法重组能 / 激发态 / 转移积分 / BSSE / ESP / FCHT)、
  ADF (二聚体 / 晶体全部近邻)、软件内 (搜索近邻二聚体 / EHT 转移积分 / Marcus 迁移率 / KMC)。
- 前一阶段的结果自动交给后一阶段：优化后的结构 → 后续 Gaussian 阶段；四点法 λ → 迁移率 / KMC；各二聚体 J → 迁移率。
  完成后 J 与 λ 自动填入“迁移率”页，可继续做角分辨与三维分析；全部结果汇总在 flow_results.json。
- 双击阶段打开设置：Gaussian / ADF 阶段用与“运行 Gaussian / 运行 ADF”完全相同的对话框 (底部改为 确定 / 恢复默认 / 取消)。
- 三个模板：EHT 快速筛选；Gaussian 完整流程 (优化 → 重组能 → 二聚体 → 晶体 J → 迁移率)；Gaussian 重组能 + ADF 晶体 J。
- 运行前检查阶段依赖 (例如迁移率阶段之前没有 J)；任一阶段失败时后续阶段跳过并标红；可随时停止。
- 流程可保存为 *.mflow，服务器上也能运行：`python -m mobility_tool.flow 流程.mflow 工作目录 --cif 晶体.cif`。
- Marcus 迁移率阶段对多分子晶胞同时给出均匀化精确解 (见 v1.18.0)。

**界面字体与配色** (参照常用材料与量子化学建模软件的界面规范)：
- 视图 → 主题配色：专业浅色 (默认)、经典灰、深色。
- 浅灰界面框架 + 白色工作区，只用一种强调色 (按钮、选中项、链接)；绿 / 橙 / 红只用于状态 (完成 / 警告 / 失败)。
- 界面字体 9 pt (Windows：中文 Microsoft YaHei UI，英文 Segoe UI)；日志与输入文件预览用等宽字体；标题只比正文大 3 pt。
- 图始终白底深色文字 (便于直接用于论文)，不随深色主题变化。

其它：
- 输入生成移到 run_inputs.py，不依赖界面 (流程引擎、命令行与测试共用)。
- 关闭主窗口时取消任务管理器 / 流程图的定时刷新 (此前偶尔在终端打印 invalid command name … poll)。

## v1.18.0
界面按计算流程重新组织：
- **主窗口**只显示结构：工具栏 (打开、图片、观察方向、测量、取代、结构面板、近邻二聚体、EHT → μ、Gaussian…、ADF…、迁移率…、任务)，
  橄榄色标题栏显示名称 · 化学式 · 空间群 · 晶胞；显示、取代、显示范围、晶胞缩放、分子列表、二聚体搜索放在右侧可隐藏的结构面板 (Ctrl+B)，按标签页分区。
- **菜单**：文件 / 编辑 / 构建 / 视图 / Gaussian / ADF / 迁移率 / 分析 / 任务 / 窗口 / 帮助。
  “构建”处理模型；“分析”读取已完成的计算；“任务”为任务管理器与程序路径。
- **运行 Gaussian…** (Ctrl+G)：一个对话框完成设置。标签页：计算 (结构优化+频率 / 四点法重组能 / 激发态 S0·S1·T1 / 二聚体转移积分 /
  抵消校正 / ESP 电荷与极化率 / FCHT)、泛函与基组、溶剂、资源、附加输入、预览输入；底部为任务名与“运行 / 写出输入文件 / 恢复默认 / 关闭”。
  结构取自主窗口 (当前分子、选中的两个分子或晶体全部近邻二聚体) 或文件。
- **运行 ADF…**：片段法转移积分 (选中的两个分子 / 二聚体文件) 与晶体全部近邻二聚体批处理，同样的标签页与按钮。
- 其余功能各自在独立窗口中打开，窗口内按分区成标签页，关闭时保留设置与结果；首次使用时才创建，启动更快。
- 界面中去掉 xtb (命令行保留)。

速度：
- 旋转 / 缩放晶体时用轻量预览绘制 (约快 5 倍)，松开鼠标后恢复完整光照；渐变背景改为色带，完整绘制也更快。
- 转移积分 (EHT / ZINDO)、重组能分解改在后台线程计算，界面不再卡住。

修正：
- **“沿 a / b / c 观察”会把晶格矢量原地归一化为 1 Å**，之后的近邻搜索 (近邻距离 1、2、3 Å)、导出二聚体 (原子重叠报错)、应变扫描 (曲线不变) 全部出错。
  角分辨迁移率以晶格矢量为传输平面时也有同样问题。均已修正并加回归测试。
- KMC 精度自检第 D 项 (多分子晶胞) 的“精确解”只在每个分子的跳跃矢量成 ±v 对时成立；DNTT (P2₁) 等不满足，导致 −35% 的假偏差。
  改用周期格子随机行走的均匀化精确解 (修正位移 χ)，DNTT 现为 −2.7%，在统计误差内。
- 转移积分页“结果填入迁移率表”在只算了单个二聚体 (EHT / ZINDO / Gaussian / ADF) 时也能用。
- 测试用的假 Gaussian 在 Windows 上改为 .bat (此前 smoke_gui 在 Windows 上报 WinError 193)。
- matplotlib 字体按字回退：雅黑缺少的上标负号 (cm²V⁻¹s⁻¹) 改用 DejaVu Sans 显示，不再警告。

## v1.17.2
界面整理（高分屏与英文界面）：
- Windows 显示缩放为 125% / 150% 时，字体随之放大而左侧控制栏宽度不变，导致按钮、下拉框和说明文字被截断。现在面板宽度、表格列宽、换行宽度都按屏幕缩放计算，内容放不下时面板自动加宽 (不超过窗口的 42%)。
- 一行放不下的按钮自动折成两行；并排的“标签 + 输入框”表单放不下时改为每行一项；过长的说明文字和选项自动换行。
- 普通按钮加浅色底和边框，与文字标签区分开；复选框随屏幕缩放放大。
- 英文界面：“Browse” 等按钮不再被截成 “Brows”；结构页六个 “Along” 按钮改为 “View along a / b / c / x / y / z”；导航栏两个过长的页名缩短；部分下拉框 (代理模型、取代基团) 显示中文、且选英文选项后读回的值不对，已修正。
- 相互作用能页的结构图与能量图各占一半，不再把能量图挤成一条。
- 新增 `tests/test_gui_real.py`：打开真实窗口，检查中英文 15 个页面无截断、字体缩放，并跑通 CIF → EHT → 迁移率；没有显示器时自动跳过。

## v1.17.1
Windows 兼容性修正（中文 Windows 上 `tests\run_all.py` 的 18 项失败）：
- 中文 Windows 控制台为 GBK，输出 Å、²、⟨⟩、∇ 等字符时报 `UnicodeEncodeError`；现在无法显示的字符以 ? 代替，计算与输出文件不受影响。
- 未装 WSL 发行版时，`C:\Windows\System32\bash.exe` 只是 WSL 启动器；查找 shell 时跳过它，改用 AMS 自带 bash 或 Git-Bash，都没有则提示在 ADFjobs 中运行 .run 文件。
- 未安装 scikit-image 时，测试跳过 ESP 表面部分（等值面功能仍需 `pip install scikit-image`）。
- `tests/run_all.py --ioenc gbk` 可在任何系统上模拟中文控制台；CI 增加此项。

## v1.17.0

**对映体 (手性分子的中心对称晶体)**
- mer-Alq3、Ir(C^N)2(acac) 等手性分子在 P-1、P2₁/n 等中心对称晶体中，一半分子是另一半的镜像，不能只用转动 + 平移重合。
  现在自动识别：这些分子的坐标系取非真转动，二聚体参数只描述真转动部分并加 mirror 标记，B 用镜像单体构建；
  晶体结构的重建误差为 0 (此前 Alq3、Ir-OO 的单体–晶体分子 RMSD 达 1.8–2.4 Å)。
- ADF：对映体二聚体的 B 片段引用镜像单体的片段文件 mono_m.t21 (`scan level --mirror` 生成 mono_m.run；
  批处理与运行前检查会提示)。
- 全晶体刚体 MD：镜像分子用镜像体坐标，取向仍为真转动，积分方法不变 (NVE 能量守恒检验通过)；快照与主动学习构型带 mirror 标记，
  GP 不对对映体对做 A↔B 交换增广；极化位点能的 MD 快照同样处理。
- 力场：增加 Al、Ga、Mg、Li、Be 的 UFF 参数和 Al、Ir、Pt、Cu、Zn、Ru、Os、Au 等原子质量 (此前含 Al / Ir 的晶体无法做 MD)。
- `--md-charges LOG`：MD 静电改用 Gaussian ESP 电荷 (pop=mk，按单体原子顺序自动对应)；含 N、O、金属的分子建议使用。

## v1.16.1

- `ceds al --al-seed SCAN[,SCAN]`：把项目中已有扫描 (如先前的局部扫描) 里已算完的构型作为主动学习的初始训练数据；
  未算完的构型不计入、不阻塞。有足够种子数据的近邻对第 1 轮直接按 IMSE 补点，已收敛的不再计算。
- 红荧烯 (CCDC 605654, 293 K) 模拟检验：π 堆积对 G1 约 22 个、T 形对 G2 约 32 个 DFT 点即收敛 (原局部扫描方案 286 个)。

## v1.16.0

- 主动学习耦合面 (`ceds al`)：高斯过程 (各向异性 SE 核，ML-II 超参) 拟合 DFT 转移积分，利用晶体对称性扩充数据；
  每轮在热运动样本上按积分方差下降 (IMSE) 选出一批构型并写成 ADF 输入，算完 collect 后重新运行同一命令，
  软件重新拟合，并用后验联合采样给出 ⟨V⟩、σ_V 的置信区间，判断是否需要下一轮。全部近邻对收敛后
  `ceds md --al-surfaces NAME` 直接用 GP 耦合面做热涨落统计和 TLT。
- 区间校准：并五苯真实 DFT 回测中未放大的 95% 区间只覆盖 34/52 例，默认放大 1.5 倍 (约 90% 覆盖)。
- 并五苯回测：每对 24–40 个 DFT 点时 σ_V 误差 ≤ 4%、快照 RMSE ≤ 1.1 meV；同样点数随机选点中位误差 4–7%，最差 15–21%；
  原二次拟合用 273 个点，σ 误差最高 8%。

## v1.15.0

- 无定形形貌：DFT 校准。先用 EHT 或 ZINDO 算全部近邻对，按 |J| 分布挑出约 20 对代表性二聚体做 DFT，
  空穴、电子各拟合一个比例系数 k (过原点最小二乘)，全部对 J ← k·J_半经验，有 DFT 值的对直接用 DFT 值。
  也可手动给定 k。界面：“无定形形貌 (MD)”页 → DFT 转移积分与校准；命令行：
  `morph --export-dimers DIR --calib-pairs 20`，算完后 `morph --calibrate DIR` (或 `--calibrate-csv`、`--scale-h/--scale-e`)。
  导出的 _pairs.csv 同时给出校准前的半经验 J。
- `zindo bench`：空穴、电子分开统计 (k、R²、MAE、|J| > 20 meV 的相对误差及按 k 缩放后的相对误差)，图改为两个子图。
  并五苯 18 个构型：ZINDO 相对 B3LYP 空穴 k = 1.10、电子 k = 0.80，合并统计会掩盖这一差别。

## v1.14.3

- 左侧导航栏可隐藏：点左上角 ☰、按 Ctrl+B 或菜单 视图 → 显示 / 隐藏导航栏；状态在下次启动时保持。
- 导航栏宽度按最长的页面名自动确定，长名称不再被截断。

## v1.14.2

- 修正：迁移率方法对比页的 MLJ 栏在同一容器中混用 pack 与 grid，真实 Tk 下界面无法启动。
- 界面测试的模拟控件按真实 Tk 的规则检查布局 (同一容器不能混用 pack 与 grid)，此类错误在发布前即可发现。

## v1.14.1

**极化位点能的外推修正**
- 诱导项默认用最大半径的值加 Born 尾项外推 (ε 取 Lorentz–Lorenz 估计)；1/R 拟合及其斜率对应的 ε 作为对照。
  并五苯检验：从 22–34 Å 出发的 Born 外推相差 < 0.02 eV；小团簇 (≤ 22 Å) 的 1/R 拟合斜率不合理、会高估约 0.2 eV。
- 静电与交叉项在球形截断下条件收敛、随半径摆动：取最大几个半径的平均，摆动幅度作为位点能差的误差；
  位点能差小于两倍误差时给出提示。默认团簇半径 14–30 Å (命令行)；界面默认 14–22 Å 的快速估计。
- 并五苯 (B3LYP/6-31G(d) ESP 电荷，极化率缩放到 DFT 42.8 Å³)：P+ = 1.09 eV，P− = 0.90 eV，和 1.99 eV
  (Tsiper & Soos 2003：2.01 eV)；两套分子的位点能差 ±2 ± 12 meV，与零无显著差别 (此前 ≤ 22 Å 得到的 ±27 meV 是截断假象)。

## v1.14

**三维各向异性迁移率**（迁移率页“三维各向异性迁移率”；命令 `mobility3d`）
- μ(n̂) = n̂ᵀ M n̂ 画成三维曲面 (半径 = 该方向的迁移率)，可用鼠标旋转；两种模型：
  Wen 公式的三维推广 M = e/(2k_BT) Σ m W P r rᵀ (任一平面上的截面与二维极坐标图完全相同)，
  或无规行走迁移率张量 μ = e/(k_BT)·½ Σ m W r rᵀ (与 KMC 一致)。
- 图中标出主轴、晶轴 a、b、c 与传输平面内的截面；文本给出主值、主轴方向及其晶体学方向 [u v w] 与和 a、b、c 的夹角。
- 导出 300 dpi 图片与可在浏览器中旋转的 HTML。
- 出版图的字体按 font.family 逐字回退：拉丁字符用 Arial，中文自动用雅黑 / 黑体 (此前图中的中文可能显示为方框)。

## v1.13

**ZINDO/MOO 转移积分 (VOTCA-CTP 的 izindo 方法)**（模块 `mobility_tool/zindo.py`；命令 `zindo`）
- 软件内 INDO/S (ZINDO/S) 闭壳层自洽场：Zerner 参数 (取自 MOPAC)，Mataga–Nishimoto γ (f_γ = 1.2)，
  σ/π 重叠加权 1.267 / 0.585，Slater 轨道重叠按长椭球坐标精确积分。
- MOO：参考单体的 ZINDO 轨道只算一次，随分子刚性转动、平移，J = c_Aᵀ F_AB c_B，不做二聚体自洽场；
  每对约 2 ms。单体轨道可用软件内 INDO/S，或 Gaussian ZINDO 单体计算的 fchk (与 VOTCA 相同)。
- 二聚体 INDO/S 投影作为检验；并五苯 18 个构型上 MOO 与二聚体投影：斜率 0.985、R² 0.998。
- 转移积分页新增“软件内 ZINDO/MOO”；无定形形貌页与 `morph --coupling zindo` 可用 ZINDO 计算全部近邻对。
- `zindo bench-inputs`：由晶体生成检验集 (晶体近邻对 + 共面 / 滑移 / 转动构型) 的 Gaussian ZINDO 与 DFT 输入；
  `zindo bench`：汇总软件内 MOO、MOO (Gaussian 轨道)、二聚体 INDO/S、Gaussian ZINDO 投影、DFT 投影与 EHT。

**近简并能级的有效耦合 (VOTCA 约定)**：Gaussian 投影法与 ZINDO 均可设简并阈值，与 HOMO / LUMO 能量差在阈值内的
轨道组 L_A、L_B 的耦合按 J_eff = √(Σ J_ij² / (N_A N_B)) 合并 (与简并轨道的任意组合无关)。

## v1.12

**无定形形貌 (MD → KMC)**（新页面“无定形形貌 (MD)”；模块 `mobility_tool/morphology.py`；命令 `morph`、`cif2gro`）
- 读取 GROMACS .gro (多帧、三斜盒子) 与 .pdb (CRYST1)；装有 MDAnalysis 或 mdtraj 时也读 .xtc / .trr / .dcd。
- 分子按残基拆分，跨周期边界的分子按最小像补齐；原子名自动推断元素 (可给对照表)。
- 每个分子用 DFT 参考单体刚性叠合 (重原子 Kabsch；原子对应关系自动求出，联合原子力场也可)；几何可取叠合后的
  参考单体或 MD 原子坐标。
- 近邻：最短重原子间距 < 截断 (含周期像)。转移积分：软件内 EHT，或导出 Gaussian 投影法输入后读回，或读入 CSV。
- 位点能：原子电荷静电，或静电 + Thole 诱导 (polar 模块)；给出 σ、近邻 ΔE 分布与位点能空间关联 C(r)。
- KMC：整个周期盒子为一个晶胞，位点能逐个分子给出；零场扩散与场迁移率。
- 方法对比页可选“无定形形貌”作为来源：比较只有 J 无序、相关位点能 (形貌给出) 与同 σ 的不相关高斯无序；
  依赖平移对称性的方法 (标量公式、解析张量、TLT、能带) 不再计算。
- `cif2gro`：晶体超胞写成 .gro，可作为 GROMACS 的起始结构。

## v1.11

**极化位点能**（新页面“极化位点能”，位于“迁移率”组；模块 `mobility_tool/polar.py`；命令 `polar`）
- 微静电模型：原子电荷 + Thole 诱导偶极 (线性阻尼，van Duijnen–Swart 原子极化率)。把晶体中一个分子换成带电态，
  计算静电 (电荷–四极)、交叉项与诱导能，诱导项按 1/R 外推到 R → ∞，得到固态极化能 P±、固态 IE / EA 与输运能隙。
- 各晶体学独立分子分别计算，给出子格子之间的位点能差。
- 由全晶体 MD 快照计算位点能的热涨落 σ_E (各子格子分别扣除平均值)。
- 电荷：Gaussian ESP 电荷 (中性 / 阳离子 / 阴离子，原子顺序自动对应)；没有时用 OPLS-AA 芳香 C/H 电荷 +
  EHT 前线轨道布居。可一键生成三个单点输入 (pop=mk，中性任务含 polar)，并把原子极化率缩放到 DFT 分子极化率。
- KMC 支持确定的子格子位点能 (可与高斯无序叠加)；方法对比页新增“Marcus KMC + 极化位点能”。
- 命令行：`python -m mobility_tool polar --cif x.cif [--neutral n.log --cation c.log --anion a.log] [--polar-log n.log]
  [--traj md_300K.npz] --ip-gas 6.59 --ea-gas 1.39 --out pol.csv`；`--gjf 前缀` 只生成 Gaussian 输入。

## v1.10

**迁移率方法对比**（新页面“迁移率方法对比”；模块 `mobility_tool/compare.py`）
- 同一套输入 (近邻图中的 J、重组能 λ、能量无序 σ、耦合涨落 σ_J) 一次算出：Marcus 标量公式、Marcus 无规行走张量、
  Marcus KMC (零场扩散 / 能量无序 / 场迁移率)、Marcus–Levich–Jortner KMC、Miller–Abrahams KMC、Bässler GDM 解析估计、
  瞬态局域化理论 (TLT)、能带 + 常弛豫时间，并可附加 CEDS (局域 MC / 全晶体 MD) 的结果。
- 输入来源：结构页晶体 J、迁移率页路径表，或 CEDS 的 ⟨V⟩ 与逐键 σ_V。
- 每个方法按输运区间给出适用性 (适用 / 边界 / 不适用) 与理由：2J/λ (非绝热跳跃)、σ/kT (静态无序)、σ_J/|J| (动态无序)、
  Ioffe–Regel 极限 (能带)。输出对比表、对数坐标条形图 (不适用的方法以浅色显示) 与 CSV。
- MLJ 的有效量子模 ħω 与经典部分 λ_s 可由重组能分解 (分解页的模式) 自动估计。
- KMC 新增 Miller–Abrahams 速率 (ν0 取该对的 Marcus 零偏速率)。

**界面**：左侧导航按“结构 → 单分子性质 → 电子耦合 → 迁移率”分组，当前页面高亮；内容区上方显示所在分组、页面名称与一句功能说明。

## v1.9

**全晶体刚体 MD**（CEDS 区的“全晶体 MD：σ_V 与 μ(T)”按钮；命令行 `ceds md`；模块 `mobility_tool/rigidmd.py`）
- 晶体超胞 (默认 4×3×2) 中所有分子同时作刚体运动，代替局域 MC 的“邻居固定” (Einstein) 近似，包含声学 (集体) 模式。
- 力场：芳香 C/H 用 OPLS-AA (含原子电荷)，静电用阻尼移位力 (DSF)；其他元素暂用 UFF LJ、电荷 0。
  积分：BAOAB Langevin + 刚体转动的对称分裂 (Dullweber–Leimkuhler–McLachlan)；分子坐标系不是惯量主轴系时自动换算。
- 每帧把超胞中每个晶体二聚体的全部实例换算为 (z, Δx, Δy, γ, θ, φ)，代入与 MC 完全相同的耦合曲面 → ⟨V⟩、σ_V、参数分配；
  平均结构移回实验结构 (可用 `--raw-geometry` 改用力场平均结构)。
- 由耦合的自相关时间 τc 直接给出 ħ/τc，可与 TLT 的 ħ/τ 参数对照；可同时计算多个 ħ/τ (`--htau-list`)。
- 输出：U_eq (扣除超胞整体漂移)、实验结构的晶格能 (与升华焓比较)、平动 / 转动温度、力场平均结构相对实验结构的偏移；
  μ(T)、σ = 0 对照、μ ∝ T^n；CSV、图与 npz 轨迹 (`--save-traj`)。
- 曲面组合 (MC 与 MD 通用)：“局域扫描 + 乘积模型 (T 对)”—— 平行二聚体用局域扫描，T 对用乘积模型 (G 网格 × Δx 扫描)；
  没有 ADF 输出文件时可直接给局域扫描的 results.csv (`--local-csv`)。
- **对称性较低的分子 (如红荧烯，C2h)**：晶体中每个分子的坐标系与参考单体逐原子匹配，刚性单体放回晶体与实际分子重合
  (此前对非 D2h 分子，主轴符号约定可能使部分分子的坐标系转了一个非对称操作的 C2)。并五苯等 D2h 分子结果不变。
- **分子坐标系可选“共轭主体”**（新建扫描项目时选择；命令行 `scan new --frame core`）：原点与坐标轴由最大的稠环体系确定，
  不含苯基等取代基；红荧烯的 π 堆积二聚体给出面间距 3.70 Å、长轴滑移 6.15 Å。
- **局域扫描范围可按全晶体 MD 确定**（`ceds local --md-half`，界面中对应复选框）：±3σ_MD，晶体没有原子位移参数时使用。
- **MD 快照检验**（“MD 快照 → ADF 批处理”与“快照检验：直接计算 vs 曲面”按钮；命令行 `ceds snapshots` / `ceds validate`）：
  从 MD 轨迹中为每个晶体二聚体等间隔取构型 (默认每对 120 个)，写成扫描项目中的 ADF 批处理 (与局域扫描共用 mono.t21)；
  算完后逐点比较直接计算的 V 与耦合曲面在同一几何上的预测，给出 MAE、RMSE、R²、⟨V⟩、σ_V 及 σ 比值的自助法 95% 区间。
  快照扫描只用于检验，不参与曲面拟合。

```bash
python -m mobility_tool ceds snapshots --cif pentacene_RT.cif --project pent_ceds --name md_snap \
    --temps 300 --pairs 1,2,3,7 --n-snap 120            # 也可用 --traj md_300K.npz 直接使用已保存的轨迹
# 在 ADFjobs 中运行 scans/md_snap/batch_md_snap_*.run，然后：
python -m mobility_tool ceds validate --cif pentacene_RT.cif --project pent_ceds --name md_snap \
    --g-csv scan_Gresults.csv --fdx-csv results_roll_dx.csv --out md_snap_validation.csv
```

- 复现并五苯计算结果 (室温晶体)：

```bash
python -m mobility_tool ceds md --cif pentacene_RT.cif --monomer project.json \
    --g-csv scan_Gresults.csv --fdx-csv results_roll_dx.csv --local-csv ceds_P_results.csv \
    --temps "100 150 200 250 300" --htau-list 2,10 --out pentacene_md.csv
python -m mobility_tool ceds run --cif pentacene_RT.cif --g-csv scan_Gresults.csv --fdx-csv results_roll_dx.csv \
    --local-csv ceds_P_results.csv --samples 2000 --out pentacene_mc_einstein.csv            # MC 下限
python -m mobility_tool ceds run ... --ueq-from-cif --out pentacene_mc_calibrated.csv           # MC 上限 (U_eq 校准)
```

## v1.8

**CEDS：耦合–能量双曲面法**（“批量扫描工作流”页的 CEDS 区；命令行 `ceds`）—— 不做分子动力学的动态无序与 μ(T)
- 晶体局域势：二聚体两个分子在晶体环境 (其余近邻固定) 中作刚体运动，对势 UFF (含色散)；Metropolis MC 给出非谐、含 A–B 相关的
  平动 / 转动分布。平均结构取实验晶体结构，势能只决定涨落；输出刚体涨落的 U_eq，可按晶体学 U_eq 缩放对势 (校准涨落幅度)。
- 每个样本换算为二聚体参数 (z, Δx, Δy, γ, θ, φ)，由耦合曲面给出 V：局域扫描的二次多项式 (DFT)、共面网格可分离模型或 EHT。
- 先做 MC (无需 DFT)，按 ±3σ 自动确定每个晶体二聚体的 DFT 局域扫描范围 (“晶体二聚体 → 局域扫描”)，扫描共用同一个 mono.t21。
- 位点轨道相位：每个分子固定一套坐标系，B 需绕自身二重轴 g 才落到扫描区域时 V = χ(g)·V(q·g) (χ 取 DFT 对称检验或 EHT)，
  TLT 中各键符号一致。
- 输出 ⟨V⟩、σ_V、σ_V/|⟨V⟩|、σ_V² 在各参数上的分配 (找出最伤迁移率的运动)、曲面覆盖率；TLT 给出 μ(T) 与 σ = 0 的对照、μ ∝ T^n。
- 测试数据：并五苯晶体 (Mattheus et al., Acta Cryst. C 2001, 90 K；tests/data/pentacene_90K.cif)。

## v1.7

**批量扫描工作流**（新页面“批量扫描工作流”；命令行 `scan`）：为二聚体耦合 / 相互作用能论文批量生产数据
- 扫描项目：单体只读一次并转到分子坐标系 (x 长轴、y 短轴、z 法线；与 make_dimers.py 完全相同)，报告点群、对称操作偏差、平面性。
- 计算层级：每个层级 (泛函 PW91 / PBE / BP86 / BLYP / B3LYP / PBE0，基组 DZ–TZ2P，可选 D3(BJ)) 一个单体片段 mono.t21，
  该层级的所有二聚体共用同一个文件 (V 的符号严格可比)；也可导入已算好的 mono.t21。
- 扫描类型：参数网格 (z、Δx、Δy、γ、θ、φ 任意组合)；随机验证集 (拉丁超立方，内插 / 外推分组，固定种子可重现，接触过近的样本自动补足)；
  对称等价检验 (单体点群全部整体操作 + B 绕自身二重轴的变体)；晶体近邻二聚体 (换算为冻结单体参数并给出 RMSD)。
- 按单体点群约简：对称等价构型只算一次，结果自动展开到全部请求的构型；接触筛选 d/(rA+rB)。
- 分块批处理 (ADFjobs 用 .run，本软件“运行任务”用 .sh)：每个构型完成后写 .done 标记，可随时中断续算；
  运行前检查片段文件、路径 (中文 / 空格)、失败与中断的构型 (自动去掉标记以便重算)、磁盘空间。
- 结果收集：V (大小取 ADF 打印值，符号由 J、S、e1、e2 重算并标出不一致)、J、S、e1、e2 与 ADF 能量分解
  (Pauli、静电、轨道、总成键能，kcal/mol)；写 results.csv。
- 换层级重算：同一批构型换泛函 / 基组；Gaussian 抵消校正 (含 D3) 相互作用能输入与 Gaussian 投影法转移积分输入 (A 只算一次)。
- 报告 (HTML，图 300 dpi)：距离衰减 β；滑移图 (四象限、V = 0 等值线、分子轮廓)；距离与滑移的可分离性 (相邻 z 的逐点比例因子、
  等效 β、按 |Δy| 分箱的比值、变号点；滑移矩阵 SVD 秩一占比)；V = kS 拟合；五参数解析式及标准误差；
  模型 M1 / M2 / M3 与随机验证 (MAE、RMSE 内插 / 外推、最大误差、R²、符号一致率、parity 图)；不同层级的对照；
  相互作用能图与 Boltzmann 加权 <V>、√<V²>、有效构型数；重组能 (四点法目录或手动输入) 与晶体二聚体的 Marcus 速率。
  同时写 model/model.json、model_grid_z*.csv、validation/predictions.csv、validation_summary.txt。
- 归档：all_structures.xyz (每个二聚体一帧，注释行含参数与 V)、all_results.csv、README.txt 与项目全部文件 (可不含 ADF 原始输出)。
- 可导入 make_dimers.py 生成的已有扫描目录，直接参与分析与归档。

## v1.6

**弱相互作用与电子密度拓扑**（“波函数分析”页）
- IGM / IGMH：δg_inter 等值面按 sign(λ2)ρ 着色 (蓝：强吸引；绿：范德华 / π–π；红：位阻)，δG_inter 积分，散点图，cube 导出。
  密度来源：当前 fchk (IGMH，实际密度)、结构页选中的晶体二聚体或结构文件 (IGM，前分子密度，秒级，无需量子化学计算)。
  片段自动按成键划分或指定前 N 个原子；IGMH 提供原文实现与勘误中的数学严格形式。
- AIM：牛顿法搜索键 / 环 / 笼临界点，追踪键径 (分子间加粗)；键临界点的 ρ、∇²ρ、椭圆度、G、V、H 与 Espinosa 估计 E ≈ V/2；
  Poincaré–Hopf 关系自动检查临界点是否找全。
- 密度的解析梯度、Hessian 与动能密度 (s 到 f 基函数)，按空间分块并筛选远处壳层。
- 自由原子密度：自洽求解球对称 LDA (VWN) 原子 (atomdens.py)，H–Xe 及常用重元素预先计算随软件发布，其它元素首次使用时计算并缓存。
  (Multiwfn 使用其内置数值原子密度；两者都来自原子计算，数值可能略有差别。)

## v1.5

**波函数分析**（新页面“波函数分析”；直接由 Gaussian fchk 计算，不依赖 Multiwfn）
- 轨道浏览器：轨道能量、占据、HOMO/LUMO 标注；双击计算轨道格点并显示 ± 等值面；导出标准 cube 文件。
  基函数支持 s / p / sp / 5D / 6D / 7F / 10F，按 Gaussian 的顺序与归一化约定。
- Mulliken 电荷与 Mayer 键级 (含开壳层与赝势)：原子按电荷着色，键上标注键级；也可读取 log 中的 ESP / NPA / Mulliken 电荷。
- 分子表面静电势：电子密度 0.001 a.u. 等值面上的 ESP 色图、表面极值点与统计量 (面积、平均、σ²tot)。
  严格 ESP 由 Gaussian 自带的 cubegen 计算；也可读入已有 cube，或用原子电荷近似 (定性)。
- NBO：二阶微扰能 E(2) 表 (按阈值筛选；二聚体可只看分子间 A↔B 相互作用)、自然电荷。
- 帮助 → 引用文献：各功能依据的方法文献，一键复制。
- 功能思路参考 GXNU-MolStudio (GPLv3)，代码为独立实现，未使用其源代码。
- 依赖新增 scikit-image (等值面)；打包脚本已包含。

## v1.4

**KMC 正确性核对与修正**
- 核对结果：跳跃选择、等待时间、扩散张量估计、外场项均正确；零场布拉维格子、多分子晶胞 (红荧烯 Z=4)、温度依赖、
  弱场漂移迁移率 (Einstein 关系) 与精确解一致。
- 修正：有能量无序时，原实现让载流子在全部位点上均匀出发并按固定步数统计，会混入初始高能暂态，且在遍历性差时偏向慢区域。
  现改为 Boltzmann 平衡起点 + 平衡期 + 固定模拟时间统计 (系综平均)；与一维环能量无序的精确解 (Derrida 1983) 在
  σ = 30 / 60 / 90 meV 下一致。无无序时结果不变。
- 新增“KMC 精度自检”(迁移率页；命令行 kmc-validate)：12 项与精确解的逐项比较，导出 CSV 与 300 dpi 对照图，可作论文补充材料。
- 深入分析：说明 fchk 来源 (Gaussian 转移积分单点 G?_A / G?_B / G?_AB)，选中二聚体 fchk 后自动补全 A、B。

## v1.3

- **按方向选择二聚体**（结构页 → 选择方式 “按方向 (传输平面内，Deng 2015)”）：只保留传输平面 (自动识别分子层，或 ab / bc / ac / 三维)
  内的近邻；同一直线上只保留最近的一个；对称等价但方向不同的二聚体分别列出；命名 P (最近的 π 堆积方向)、T (其它紧密接触方向)、
  L (远程)、I (层间)。红荧烯 (Cmca) 在 bc 分子层得到 P (b)、T1、T2 ((b±c)/2)，质心 15 Å 时另有 L (沿 c 等)，与
  Deng et al., Nat. Protoc. 2015, 10, 632 的二聚体选择方式一致；可在二聚体表中“移除选中组”。EHT 计算、导出与迁移率表沿用该选择。
- **光谱计算出错修复**：Gaussian 不接受 def2-TZVP 这种写法 (QPErr 语法错误)；写出输入时自动转换为 Def2TZVP 等 Gaussian 写法。
  新增 Gaussian 常见错误诊断 (语法错误并显示出错位置、原子过近、SCF 不收敛、磁盘 / 内存不足、电荷与多重度、chk 缺失等)，
  读取激发态结果与运行任务失败时给出原因与建议。
- **开发者信息**：“帮助 → 关于 / 开发者信息”、标题栏、启动画面、命令行 --version、安装包发布者与 exe 文件属性。

## v1.2

**转移积分深入分析**（转移积分页 → 深入分析；按公开方法自行实现）
- 原子自动匹配（思路参考 CATNIP / QC_Tools）：Gaussian 单体与二聚体的原子顺序可以不同，按坐标匹配原子并映射分子轨道系数。
  软件的 Gaussian 转移积分计算统一改用此实现（以前原子顺序不一致时只给警告、结果错误）。
- 多能级转移积分矩阵（思路参考 kndo/ti；Valeev 2006）：H−n…L+n 全部组合的 S、J、J_eff 与正交化后的有效位点能，
  热图显示；检测近简并轨道并提示（简并轨道的单对耦合不唯一）。
- 原子对转移积分分析 APTA（tcal；Ozawa 等, Sci. Technol. Adv. Mater. 2024）：u_αβ 分解，Σu_αβ 严格等于 J_eff；
  三维图按原子贡献着色并用圆柱标出贡献最大的原子对，热图与 CSV 导出。
- 数据来源：软件内 EHT（秒级）或 Gaussian 的 A、B、AB fchk。

**修复与改进**
- 写出 Gaussian / ADF / 抵消校正输入前做几何检查：分子内原子重叠、同一分子选了两次、两分子交叠时拒绝生成并指出原子与距离。
- ADF 批量：原子顺序不同但对称等价的分子 (惯性主轴对齐 + 匈牙利匹配 + Kabsch 检验) 共用同一个单体片段，
  红荧烯由 4 次单体片段计算减为 1 次；新增“ADF 并行核数 (NSCM)”设置；运行时显示“已完成 x / y 个二聚体”；
  大体系 (二聚体 > 100 原子) 导出时提示计算量并建议 DZP 基组。
- 从界面中移除 xtb 方法（转移积分、方法对比、程序路径设置、相互作用能）。

## v1.1

**原子 / 基团取代**（“结构/晶体”页 → 原子取代）
- 打开“取代模式”后在三维图中点击原子选择 (再次点击取消)；“换成元素”弹出完整元素周期表 (118 个元素，
  粗体为软件内 EHT 有参数的元素，悬停显示原子序数与共价半径)；或从下拉框选择基团：
  −F −Cl −Br −I −CH₃ −CF₃ −OH −OCH₃ −NH₂ −CN −NO₂ −C≡CH。
- 调整键长：末端原子沿原键方向按共价半径调整；自动增减氢：价态降低时删除 H (芳环 C–H → N 得到吡啶型 N)，
  价态升高时在键角平分线外侧补 H；基团与母体局部平面共面，四面体基团转到离其它原子最远的取向。
- 晶体：用 CIF 的对称操作找出所有等价位置，先在参考分子上取代、再由对称操作复制到每个分子，结果严格保持
  晶体对称性；分子位于对称元素上 (如反演中心) 时，分子内的等价位置同时取代；也可“仅所选分子” (结果为 P1)。
  取代后检查与相邻分子的最近接触 (含周期像)，原堆积容纳不下时提示需要晶体结构优化。
- 撤销；导出 xyz / gjf / CIF (P1)；“送去重组能计算”把取代后的分子 (晶体中为参考分子) 填入“重组能”页，
  优化后可继续计算 IP/EA、激发态、转移积分；晶体取代后可直接重新搜索二聚体、计算 EHT、迁移率、相互作用能。

**说明**：耦合代理模型与堆积设计页 (第 10 页) 已包含，相关修正待完整扫描数据到位后进行。

## v1.0.1

- 按 ADF2016 真实输出格式读取转移积分 (“V for hole transfer: … eV”、“J(hole) Charge transfer integral …: … eV” 等)，
  同时读取 J、S、e1、e2，并用 V = (J − S(e1+e2)/2)/(1 − S²) 校验；批量结果直接从 G*.out 读入迁移率表。

## v1.0

**新功能**
- **分子间相互作用能**（新页面）：UFF 力场 (秒级，可加 ESP/Mulliken 静电)、xtb GFN2 (半定量)、
  Gaussian Counterpoise=2 (抵消校正 BSSE，供发表；生成全部近邻组输入，运行后自动读取)；
  **能量框架** (参考 CrystalExplorer：圆柱粗细 ∝ |E_int|，蓝=吸引、红=排斥) 与晶格能近似 E_latt ≈ ½ Σ E_int；
  能量与 |J| 并列作图、导出 CSV。
- **结构测量** (参考 GaussView)：测量模式下依次点原子，得到距离 / 键角 / 二面角，图中标注。
- **文件选择**：所有文件框改为下拉框，列出最近使用的同类文件和工作目录 (含下一层) 中的匹配文件，
  右侧显示状态 (✓ 正常结束 / … 未完成 / ✗ 出错或不存在)；“文件”菜单新增“设置工作目录”和“最近打开”。
- **参数提示**：鼠标悬停在常用参数上显示说明 (26 项)。
- **黄昆因子结果导入**：分解页可读取 FCHT 输出或 CSV / TXT / DAT 表格 (MOMAP、DUSHIN 等导出的频率与 S 两列，
  自动识别表头和序号列)，用于作图、导出和振动分辨光谱。

**修复**
- **ADF 结果无法读取**：新增直接解析 ADF 文本输出 (.out，与 parse_results.py 相同的途径)；按 文本导出 → .out →
  PLAMS → dmpkf 依次尝试，dmpkf 按节导出为空时改为整体导出；方法对比也传入 ADF 安装信息；全部失败时逐项说明原因。
- **转移积分没有进入迁移率表**：方法对比完成后自动填入；“填入迁移率所用方法”默认“自动 (精度最高)”
  (Gaussian > ADF > xtb > 标定后的 EHT，个别组缺数据时用次一级方法补上)；新增“直接读入迁移率表”，
  一次读入 Gaussian / ADF 目录中全部二聚体的结果。
- **ADF 环境测试**：列出 shell、ADFBIN、程序文件、许可证、临时目录、返回码与 ADF 输出，并生成 adf_env_test.run
  供在 ADFjobs 中对照。
- **FCHT (重组能分解) 出错 “FileIO operation on non-existent file”**：运行前检查两个 chk 是否在任务目录、
  是否来自正常结束的频率计算、是否在计算后被改写；读取失败的 FCHT 输出时给出原因与建议
  (或改用“内置”分解，直接读 fchk)。

## v0.9

- **一次计算全部二聚体**：结构页导出 ADF 时生成一个 `batch_adf.run` (与 make_dimers.py 的 batch_*.run 相同思路)，
  先算单体片段，再依次算全部二聚体；能通过纯转动 + 平移重合的分子共用同一个片段 (如并五苯的 mono/1、mono/2)，
  手性分子的镜像拷贝自动单独计算片段；已完成的步骤自动跳过 (可中断续算)；可按 chunk 拆分为多个文件。
  `.run` 为 GBK 编码，可在 ADFjobs 中直接运行；同名 `.sh` 可在本程序“运行任务”中运行。
- **运行完自动读取结果**：每个二聚体结束后用 dmpkf 导出文本；“运行任务”结束后自动读取各组 Vh / Ve 并填入“迁移率”页。
  在 ADFjobs 中运行时，可点“监视 ADFjobs 结果”，程序每 10 秒检查进度，全部完成后自动读取。
- **修复 `'gbk' codec can't decode byte ...`**：中文 Windows 默认 GBK 编码，而脚本为 UTF-8。现在所有未指定编码的
  文本读写统一按 UTF-8 写入、按 UTF-8 → GBK 依次尝试读取 (以前保存的 GBK 文件也能读)。此问题还曾导致
  Windows 下识别不出 ADF 结果文件标记，一并修复。

## v0.8.1

- **ADF2016 脚本格式**改为与在 ADFjobs 中验证可用的 `.run` 一致：所有文件用绝对路径 (正斜杠)，每步输出写入单独的 `.out`，
  已完成的步骤自动跳过 (可中断后续算)，BASIS 中 `createoutput None`，并加 `NOPRINT LOGFILE`。
  除 `run_*_adf.sh` 外同时生成 `*_adf.run` (GBK 编码)，可在 ADFjobs 中直接打开运行。
- **选择 ADF 安装目录**：文件夹对话框始终显示在当前窗口前面；可直接“选择 adf 程序文件…” (bin 中的 adf / adf.exe)；
  选了上一级目录时向下搜索三层；识别失败时说明检查了哪里、缺什么。运行窗口新增“打开任务文件夹”。
- **左上角**：图标移到左上角，旁边两行显示 “Mobilis 迁跃” 与副标题、版本号，点击图标显示“关于”。

## v0.8 新增

**字体大小**：标题栏 A− / A+ 按钮、菜单“字体”(小 / 标准 / 大 / 特大 / 超大) 或 Ctrl + 加号 / 减号 / 0。
界面文字、表格行高、文本框与侧栏宽度实时缩放，设置自动保存。

**右上角图标**：标题栏右侧显示缩小版 Mobilis 图标，点击查看“关于”。

**ADF2016 等旧版 ADF**：
- 转移积分页 ADF 版本默认“自动”，按检测到的安装生成对应格式（ADF2016 → `$ADFBIN/adf` 旧版输入，含 `End Input`）；
- 运行窗口新增 ADF 设置区：选择安装目录（选上一级目录也能找到）、显示版本与 shell、**测试 ADF 环境**（H2 单点）；
  任务列表标明 Gaussian / ADF，不再重复列出 run_all_adf.sh；
- 以前生成的 AMS 格式脚本在 ADF2016 上运行时自动按旧版格式重新生成；
- 每步计算后检查 TAPE21 / adf.rkf，失败时立即停止并指出是哪一步；
- 结束时用 ADF 自带 dmpkf 导出结果为文本，读取 TAPE21 不再需要 PLAMS（打包后的程序也能读）。

## v0.7 新增

**速度**（真实规模测试：单分子 94 原子、Pbca、晶胞 752 原子）：

| 操作 | v0.6 | v0.7 |
|---|---|---|
| 读取 CIF | 0.83 s | < 0.01 s |
| 软件内 EHT 计算全部二聚体 | 8.3 s | 1.3 s |
| 动态无序 σ_J (30 个构型) | 约 84 s | 5 s |
| 显示 6016 原子 (成键 / 绘制) | 0.08 / 0.48 s 每次 | 0.01 s 仅一次 / 0.31 s |

做法：EHT 只算分子间重叠块并缓存单体（与完整算法结果逐位一致）；刚体转动后 MO 系数用 p/d 轨道转动矩阵直接变换；
CIF 对称去重改用周期 KD-tree；成键按分子模板缓存；着色向量化、大场景自动降低细节；
消除选中分子时的重复绘制，窗口缩放与拖动限帧。耗时计算（EHT、应变扫描、KMC、动态无序、TLT、能带、方法对比）
在后台线程运行，状态栏显示进度条，界面不再卡住。

**图标与启动画面**：`mobility_tool/assets/` 中的 Mobilis 图标（两个分子间的跳跃箭头 + 磷光星点），用于窗口、任务栏、
安装包和快捷方式；打包后首次加载显示启动画面。

**独立安装程序**：`packaging\build_windows.bat` 一键用 Nuitka 把全部代码编译为机器码，再用 Inno Setup 生成
`Mobilis_Setup_0.7.0.exe`（安装向导、开始菜单 / 桌面快捷方式、卸载），发布文件中不含源代码。详见 `packaging/打包说明.md`。

## v0.6 新增

**ADF 任务可以直接运行**：以前 ADF 只生成 .sh 脚本，Windows 不能直接执行，运行窗口也只识别 .gjf，所以“没有反应”。
现在运行窗口同时列出 ADF 任务，由 AMS 自带的 bash（或 Git-Bash / 系统 sh）执行，并自动设置 AMSHOME、AMSBIN、
AMSRESOURCES、SCMLICENSE、SCM_TMPDIR；成功与否以是否生成 adf.rkf / TAPE21 判断，失败时给出日志末尾。
**工具 → 程序路径设置** 可指定或自动检测 Gaussian、ADF/AMS 安装目录 (如 C:\AMS2024.104) 和 xtb。

**全新的结构显示**：自绘渲染器——带明暗与高光的球体、双色圆柱键、深度排序、透视投影、
a/b/c 坐标指示；球棍 / 棍状 / 空间填充 / 线框四种样式，深蓝渐变 / 白色 / 浅灰渐变 / 黑色背景；
左/右键拖动旋转、滚轮缩放、中键平移、左键单击选分子；沿 a/b/c/x/y/z 观察；保存 300 dpi 图片。

**下拉菜单界面**：顶部菜单栏 (文件 / 结构 / 计算 / 分析 / 视图 / 工具 / 语言 / 帮助) 与右上角“页面”下拉框，取代原来的标签页。

**根据 GitHub 上的有机半导体计算工具加入的功能**（新页面“输运理论与光物理扩展”）：

| 参考 | 功能 |
|---|---|
| grimme-lab/xtb (DIPRO) | xtb DIPRO 转移积分，作为第四种方法加入方法对比与批量计算 |
| CiuK1469/TransLoc | 瞬态局域化理论 (TLT) 迁移率：周期超胞 + 热涨落 J，输出平面内迁移率张量与角分布 |
| 动态无序分析 | 用软件内 EHT 对二聚体做刚体热振动采样，得到 σ_J 及 σ/|J|，可直接作为 TLT 输入 |
| lucydot/effmass | 紧束缚能带、带宽、有效质量张量及常弛豫时间能带迁移率 |
| 生成函数法 (Turbomole radless 等) | 由黄昆因子计算振动分辨磷光光谱 (FWHM)，Englman–Jortner 能隙定律给出相对 k_nr |
| OCELOT (堆积描述符) | π 堆积几何：接触区面间距、夹角、滑移距离与堆积类型 |

检验：TLT 在无无序时严格等于 Drude 能带结果；有效质量与带宽与解析值一致；振动光谱重现单模泊松级数；
能隙定律随 ΔE 单调下降；渲染器拾取最前面的原子。

## v0.5 新增

**中英文界面**：右上角 “English / 中文” 按钮切换（窗口自动重建，设置会保存）；也可 `python -m mobility_tool gui --lang en
python -m mobility_tool tlt IrBB.cif --carrier electron --sigma 0.3 --htau 5 --plane ab
python -m mobility_tool vibronic IrBB_fcht_T1_to_S0.log --ev 1.65`。

**软件内计算转移积分 (EHT)**：转移积分页选“软件内计算 EHT”，或结构页“软件内计算全部二聚体 J (EHT)”，
不需要高斯/ADF，单个二聚体通常不到 1 秒。实现：Slater 轨道用 6 个高斯函数拟合 (1−重叠 < 1e-6)，Obara–Saika 解析重叠积分
(s/p/d，Ir/Pt 等 d 轨道为双 ζ)，加权 Wolfsberg–Helmholz Hamiltonian，单体轨道直接投影得到 J_eff，同时给出能级分裂 (ESD)。
内置 H、B、C、N、O、F、Al、Si、P、S、Cl、Se、Br、I、Cu、Ru、Os、Ir、Pt 的 Hoffmann 参数（可在 eht.py 的 EHT_PARAMS 中补充/修改）。
EHT 是半经验方法，适合大批量筛选和看趋势；**定量结论请先用“三种方法对比”与 DFT 核对**。

**三种方法对比**：对一个二聚体目录（crystal 导出的 dimers.json + 各组 Gaussian fchk / ADF 结果）同时给出 EHT、
Gaussian DIPRO、ADF 片段法的 J，画分组柱状图和 EHT–DFT 对照散点图，并给出相关系数和比例因子 k（|J_DFT| ≈ k|J_EHT|）。
可选择用哪种方法（或 “EHT×比例因子”）的结果填入迁移率表：先对几个二聚体做 DFT 标定，其余用标定后的 EHT。

**KMC 模拟（参照 VOTCA-CTP）**：迁移率页 “KMC 模拟” 区。近邻图可用迁移率表（布拉维格子）或结构页晶体中的全部分子
（每个分子都搜索近邻，按等价二聚体组赋 J）；速率可选 Marcus 或 Jortner（半经典，ħω 可调）；外重组能可用常数或球模型
（Pekar 因子、半径）；可加外电场和高斯能量无序 σ（周期超胞，保证细致平衡）。零场由均方位移得到扩散张量与迁移率张量，
有场时由平均速度得到场迁移率，均附统计误差；布拉维格子、无无序、无场时与解析张量对照（测试中两者在统计误差内一致）。

**晶胞显示与大小调整**：显示范围可按 a、b、c 分别设起止晶胞（可为负，如 −1→2 显示以原点为中心的 3×3×3），可显示每个晶胞的边框；
“晶胞大小调整”按百分比缩放 a、b、c（分子刚性平移、内部几何不变），“应变扫描”沿某方向逐点用 EHT 计算 J 并求迁移率，
画出迁移率–应变曲线。

## Windows 下高斯“双击 bat 不运行”的处理

最省事的办法是在界面右上角点“▶ 运行高斯任务”（或各页的“▶ 在本机运行”）：程序会自动寻找 g16.exe
（PATH、GAUSS_EXEDIR、C:\G16W 等），设置 GAUSS_EXEDIR / GAUSS_SCRDIR，按依赖顺序逐个运行、检查是否正常结束，
并自动 formchk。若要用 bat，生成的 run_*.bat 已改为：GBK 编码（中文系统下不会被错误解析）、自动切换到 bat 所在目录、
设置环境变量和临时目录、找不到 g16 时给出提示。如高斯不在 C:\G16W，请改 bat 第三行的 G16DIR。
**注意：路径中有中文或空格时 Windows 版高斯经常无法运行**，请把计算文件夹放在如 `D:\calc\IrBB` 的纯英文路径下；
程序在运行前会检查并提醒。

## 图形界面

**① 结构/晶体**：打开 xyz/gjf/log/fchk/cif 并三维显示。鼠标：滚轮缩放、右键拖动旋转、中键平移、
左键点选分子（Ctrl/Shift+左键多选），“重置视角”恢复。可显示 a×b×c 个晶胞；分子列表与三维图联动；
可把选中分子导出为 xyz，或把选中的两个分子直接导出为二聚体（A 在前）并填入转移积分页。打开 CIF 时程序展开对称操作，
把被晶胞边界切开的分子拼完整，显示晶胞框。“搜索近邻二聚体”按最短原子间距（或质心距离）找出
参考分子的全部近邻，并把对称等价的二聚体合并成组（G1、G2…），每组只需计算一次转移积分。
在表格中点选近邻即可在三维图中高亮该二聚体。“导出等价二聚体 + 生成转移积分输入”会按④页的设置
（Gaussian 或 ADF）为每组生成输入，并写出记录全部近邻矢量的 dimers.json。

**② 重组能**：下拉选择或手动输入泛函与基组（如 `B3LYP em=gd3bj`），可选 PCM 溶剂。体系含 Ir 等重原子
而基组为 Pople/Dunning 系列时自动改用 GenECP（轻原子用所选基组，重原子用 SDD，可修改）；def2 系列基组高斯自带赝势，不需要 GenECP。可以单独指定“单点泛函/基组”，
例如 B3LYP/6-311G(d,p) 优化、B3LYP/6-311G(2d,2p) 算能量：此时每个文件多一步同态单点，
全部 7 个能量都取单点级别。读取 log 时按 route 段切分 Link1 步骤，Windows 版高斯的输出同样可以识别，
并自动检查虚频、优化收敛和异常结束。同时生成 run_reorg.sh（Linux）和 run_reorg.bat（Windows）。

**③ IP / EA**：（另可计算 HOMO-1…LUMO+1 的片段组成，SCPA 或 Mulliken，可自动按“金属 / 各配体”划分片段，
对应论文 Table 1 的 FMO 部分）可从重组能目录自动读取，也可以手动填写 7 个能量（中性优化、正电优化、负电优化、
中性几何下的正/负离子、正/负离子几何下的中性分子），得到垂直/绝热 IP、EA，HEP、EEP，λh、λe
（eV、kJ/mol、kcal/mol），并从 fchk 或 log 读取 HOMO/LUMO、能隙和 Koopmans 近似值，画能级示意图。

**④ 重组能分解 / 黄昆因子**：两种方法可选，结果可以互相对照。

- 内置方法：直接读两个态 opt+freq 的 fchk（Hessian），按末态极小点的简正模式分解
  （λ1 用中性态模式，λ2 用离子态模式，与 Dushin 一致），给出 λ_i、黄昆因子 S_i、Duschinsky 矩阵、
  键长/键角/二面角分解和原子贡献三维图。不需要再跑高斯。
- Gaussian FCHT 方法：一键在重组能目录生成 `freq(readfc,fcht,readfcht)` + `print=(huangrhys,matrix=JK)`
  输入（可选 RedDim=ClearLowFreq），算完后读 log 得到黄昆因子、λ_i = S_i·hν_i、Duschinsky 矩阵和位移矢量。
  取代原来 gau_reorg.py → Origin → csv → 画图脚本的流程。

“导出论文图 (a)(b)”生成与 Huang_and_Duschinsky.py 同风格的 300 dpi 图（黄昆因子柱状图 + Duschinsky 热图）
以及重组能分解图；“导出数据”生成 黄昆因子.csv、矩阵.csv、重组能分解.csv、.hr.txt、.mat.txt，可直接用于 Origin。

**⑤ 激发态 / 光谱**：生成 S0 opt+freq、S1 opt (TD root=1)、T1 opt (TD triplets) 及各自的单点级别 TD 计算
（支持优化/单点不同基组、GenECP、PCM）；读取后给出吸收、荧光、磷光能量、波长、振子强度和主要组态（Table 4 格式），
Stokes 位移，S0–S1 / S0–T1 RMSD 及叠合图（Fig. 7），多个体系的吸收 + 磷光光谱对比图（Fig. 9，FWHM 可调）及数据，
以及由 PLQY 和寿命计算 k_r、k_nr（Table S5）。也可任选两个结构计算 RMSD。

**⑥ 转移积分**：选择 Gaussian（nosymm iop(3/32=2)，由三个 fchk 投影计算 J_eff，可算 HOMO-1…LUMO+1）
或 ADF（TransferIntegrals 关键词，支持 AMS2020+ 与 ADF2019 以前两种输入格式，泛函/基组可选）。
二聚体的原子顺序如果交错，“自动识别”会按成键拆分并重排保存。

**⑦ 迁移率**：按论文所用公式计算二维角分辨迁移率
μ_φ = e/(2k_BT) Σ r_i² W_i P_i cos²γ_i cos²(θ_i − φ)，电子、空穴同时计算（λe、λh、Ve、Vh 分列），
输出各路径速率 W 与概率 P、μmax 及方向、各向异性，并画电子/空穴叠加的极坐标图；可把多个体系加入对比并导出
Fig. 6 风格的多子图。路径可手动填写 r、θ、γ，也可以只给跳跃矢量由程序按所选传输平面计算，或直接导入
`名称,d,Theta,Ve,Vh` 格式的 CSV（见 examples/Ir-BB_table3.csv）。用论文 Table 3 的 Ir-BB 数据在 300 K 下
重现 μe,max = 10.84、μh,max = 0.058 cm²V⁻¹s⁻¹。原有的三维标量公式和迁移率张量结果一并给出。
表格中每行一个跳跃路径（双击编辑）。可从①直接导入近邻矢量，或“从二聚体目录导入”
一次性读入所有组的 J。温度可写单值、列表或 `200:400:20`。给出跳跃矢量时同时输出迁移率张量主值、
主轴和指定平面的角分布极坐标图。

界面采用统一的蓝灰配色、可滚动的左侧控制栏、右上角可点击的流程导航和底部状态栏；
Windows 高分屏下自动开启 DPI 适配以避免模糊。

## 命令行

```bash
# CEDS：动态无序与 μ(T)
python -m mobility_tool ceds local --cif pentacene.cif --project pent --name ceds_local   # 生成晶体二聚体的 DFT 局域扫描
python -m mobility_tool ceds run --cif pentacene.cif --project pent --temps "100 150 200 250 300" --out ceds.csv
python -m mobility_tool ceds run --cif pentacene.cif --source eht                       # 无 DFT 数据时的 EHT 预览

# 批量扫描工作流 (论文数据)
python -m mobility_tool scan new pent --mono pentacene.log
python -m mobility_tool scan level pent --xc PW91 --basis TZP          # 生成 monomer/PW91_TZP/mono.run
python -m mobility_tool scan grid pent zscan --z 3.2:5.0:0.1
python -m mobility_tool scan grid pent slip35 --z 3.5 --dx 0:6:0.25 --dy 0:3:0.25
python -m mobility_tool scan valid pent valid --interp 20 --zi 3.5,3.8 --extrap 20 --ze "3.3,3.5;3.8,4.2"
python -m mobility_tool scan check pent symcheck --bases "3.5 1.2 0.7 0; 3.6 2.0 0.4 25"
python -m mobility_tool scan precheck pent slip35                      # 续算前检查 / 修复完成标记
python -m mobility_tool scan collect pent
python -m mobility_tool scan report pent --lam-h 0.092 --lam-e 0.132 --energy ADF
python -m mobility_tool scan archive pent

# 重组能
python -m mobility_tool reorg-gen mol.xyz -o reorg --method "B3LYP em=gd3bj" --basis "6-31G(d)"
python -m mobility_tool reorg-analyze reorg
python -m mobility_tool reorg-gen mol.xyz -o reorg --basis "6-311G(d,p)" --sp-basis "6-311G(2d,2p)"
python -m mobility_tool reorg-decomp reorg/mol_neutral.fchk reorg/mol_cation.fchk --csv decomp

# IP / EA
python -m mobility_tool ipea --dir reorg
python -m mobility_tool ipea --energies E1 E2 E3 E4 E5 E6 E7 --orbitals mol_neutral.fchk
python -m mobility_tool orbitals mol_neutral.fchk

# Gaussian FCHT：黄昆因子 + Duschinsky 矩阵
python -m mobility_tool fcht-gen reorg --clear-low-freq 100
python -m mobility_tool fcht-read reorg/mol_fcht_cation_to_neutral.log -o figs

# 晶体 → 二聚体 → 转移积分 → 迁移率
python -m mobility_tool crystal xxx.cif --cutoff 4.0 -o dimers --program gaussian
cd dimers && bash run_ti.sh && cd ..
python -m mobility_tool mobility --dimers dimers --lam 0.18 --carrier hole

# 论文式角分辨迁移率（CSV: name,d,theta,Ve,Vh；V 为 eV）
python -m mobility_tool mobility2d examples/Ir-BB_table3.csv --lam-e 0.130 --lam-h 0.225 --temp 300 --plot fig6.png

# 激发态 / RMSD / 轨道组成 / 本机运行高斯
python -m mobility_tool excited-gen IrBB.xyz -o exc --basis "6-311G(d,p)" --sp-basis def2-TZVP --solvent dichloromethane
python -m mobility_tool excited-read exc IrBB
python -m mobility_tool rmsd S0.log T1.log
python -m mobility_tool orbcomp IrBB_neutral.fchk --method mulliken
python -m mobility_tool run exc --gaussian C:\G16W

# 软件内 EHT / 三种方法对比 / VOTCA 式 KMC / 应变扫描
python -m mobility_tool eht-ti --dimer pair.xyz --na 61
python -m mobility_tool compare-ti dimers
python -m mobility_tool kmc IrBB.cif --lam 0.13 --carrier electron --sigma 0.05 --field "1e4 0 0"
python -m mobility_tool strain-scan IrBB.cif --axis c --range=-3:3:1 --lam-e 0.13 --lam-h 0.225
python -m mobility_tool gui --lang en
python -m mobility_tool tlt IrBB.cif --carrier electron --sigma 0.3 --htau 5 --plane ab
python -m mobility_tool vibronic IrBB_fcht_T1_to_S0.log --ev 1.65

# 单个二聚体
python -m mobility_tool ti-gen --dimer d.xyz --na 36 -o ti --name P1
python -m mobility_tool ti-calc --prefix ti/P1
python -m mobility_tool adf-gen --dimer d.xyz --na 36 -o adf --functional PW91 --basis TZP
python -m mobility_tool adf-read adf/dimer_full.results/adf.rkf
```

## 测试

```bash
python tests/test_all.py            # 重组能解析、转移积分投影、迁移率公式
python tests/test_decomposition.py  # 用解析力场 Hessian 检验三种分解方式都给出精确的谐振 λ
python tests/test_crystal.py        # CIF 对称展开、跨边界分子拼接、等价二聚体合并
python tests/test_photophys.py      # 激发态解析、Stokes、RMSD、光谱、k_r/k_nr、轨道组成
python tests/test_v18.py            # CEDS：晶体二聚体参数、特征标、MC 温度标度与校准、局域曲面、TLT
python tests/test_v17.py            # 批量扫描：对称约简、续算检查、解析、对称检验、模型、验证、报告、归档、晶体参数
python tests/test_v16.py            # LDA 原子密度、密度导数、IGM / IGMH、AIM
python tests/test_v15.py            # 波函数：基函数归一化、Mulliken/Mayer、密度积分、cube、ESP 表面、NBO
python tests/test_v14.py            # KMC 精度自检、能量无序的系综统计与 MSD 记录
python tests/test_v13.py            # 按方向选择二聚体 (红荧烯)、基组写法与 Gaussian 出错诊断、开发者信息
python tests/test_v12.py            # 多能级矩阵、原子对分解、原子自动匹配、几何检查、红荧烯与 ADF 片段共用
python tests/test_v11.py            # 原子 / 基团取代：单分子、晶体对称取代、位点对称
python tests/test_v10.py            # 相互作用能、测量、ADF .out 解析、FCHT 诊断、黄昆因子导入
python tests/test_v09.py            # GBK/UTF-8 文本读写、ADF 批量 (片段共用 / 续算 / 自动读取)
python tests/test_v08.py            # ADF2016 识别 / 自动转换 / 环境测试 / 无 PLAMS 读取；字体缩放
python tests/test_v07.py            # 快速 EHT = 完整算法、MO 转动、CIF 去重、图标与打包文件
python tests/test_v06.py            # TLT、有效质量、振动光谱、能隙定律、π 堆积、渲染器、ADF 运行、xtb 解析
python tests/test_eht_kmc.py        # EHT 重叠积分/转移积分、KMC 与解析张量、Jortner 极限、应变
python tests/test_fcht.py           # FCHT 输出解析 (D 指数、粘连负数、分块矩阵)、导出与作图
python tests/smoke_gui.py           # 无显示环境下逐个调用界面按钮回调
```

## 注意事项

- FCHT 路线中黄昆因子默认与 log 中第一组频率（本任务读入的末态频率）配对，与 gau_reorg.py 相同；
  如有疑问可与内置方法的结果对照。用了 RedDim 时模式数会少于 3N-6。
- IP/EA 只在 7 个能量处于同一计算级别时才有意义；HOMO/LUMO 的 Koopmans 近似通常与 ΔSCF 的 IP/EA 有明显差别。

- 重组能分解是谐振近似，其总和与四点法 λ 的差别反映非谐性；离子态有虚频时结果不可靠。
- 内坐标分解在冗余内坐标下不唯一（各项可正可负），适合比较“哪类结构变化贡献大”，
  不宜过度解读单个数值。
- CIF 中的无序原子只保留占有率 ≥0.5 或 disorder_group 为 1 的部分，复杂无序请先手动处理；
  缺少氢原子的 CIF 需要先补氢。
- 等价二聚体按“全部分子间原子距离排序后相同”判定，适用于 Z'=1；Z'>1 时请对每个独立分子
  分别作为参考分子搜索。
- ADF 的 TransferIntegrals 节数值为 Hartree，程序已换算为 meV/eV。
- Gaussian 转移积分必须保留 nosymm 与 iop(3/32=2)；二聚体中 A 的原子必须在前。
- Marcus 公式适用于跳跃区（J 明显小于 λ）。
