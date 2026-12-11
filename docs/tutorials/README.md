# Mobilis 分步教程

每篇教程从安装好的程序出发，一步一步做完一个完整的计算。命令都在 `examples` 文件夹中运行
(`cd examples`)，所需的演示文件都在其中；换成自己的体系时只需替换文件名。

所有命令都可用 `-h` 查看完整参数，例如 `python -m mobility_tool tvcf -h`。安装为 pip / conda 包后，
`python -m mobility_tool` 可简写为 `mobilis`，图形界面为 `mobilis-gui`。命令行输出默认为英文，加 `--lang zh`
(放在子命令之前) 或设置环境变量 `MOBILIS_LANG=zh`，得到与教程一致的中文输出。

## 0. 五分钟纯内置体验 (不需要任何外部程序)

装好 Mobilis 后，在 `examples` 中依次运行下面五条命令 (合计约 40 s)，就走完了一条
“晶体结构 → 输运区间判断 → 迁移率 → 激发态速率 → 器件出光”的完整链路：

```
python -m mobility_tool --lang zh diagnose pentacene.cif --lam-h 0.098 --lam-e 0.132 --temp 300
python -m mobility_tool --lang zh tlt pentacene.cif --carrier hole --temp 300 --sigma 0.44
python -m mobility_tool --lang zh kmc-validate --cif pentacene.cif
python -m mobility_tool --lang zh tadf --s0 tvcf_demo/s0.fchk --s1 tvcf_demo/s1.fchk --t1 tvcf_demo/t1.fchk --fosc 0.02 --soc 0.8 --soc-t1s0 0.3 --temps 300 --out tadf.json
python -m mobility_tool --lang zh outcouple --stack "glass / ITO 100 / NPB 40 / EML 20 / TPBi 40 / LiF 1 / Al" --lam 455 --theta 0.9 --tadf tadf.json
```

| 命令 | 做了什么 | 应该看到 |
|---|---|---|
| `diagnose` (约 7 s) | 内置 EHT 耦合 + 刚体晶格动力学，判断输运区间并给出推荐命令 | 空穴 2\|J\|/λ = 1.85，区间“瞬态局域化”，推荐 `--sigma 0.44` |
| `tlt` (约 8 s) | 按推荐的动态无序做瞬态局域化迁移率 | μ 主值约 4.3、1.7 cm² V⁻¹ s⁻¹ |
| `kmc-validate` (约 17 s) | KMC 对 12 个有精确解的情形自检 | 最后一行“全部在 3 倍统计误差内” |
| `tadf` (约 5 s) | 演示力场的 k_r、k_ISC、k_RISC 与 S1/T1 动力学 | k_ISC = 4.43e+06、k_RISC = 7.83e+04 s⁻¹，τ_延迟 = 21.4 μs |
| `outcouple` (约 1 s) | 把上一步的 `tadf.json` 放进一个 OLED 器件 | Purcell 因子 1.38，η_out ≈ 28.7%，EQE (γ = 1) ≈ 28.7% |

`tvcf_demo` 是苯的模型力场，不是量子化学结果；第 4、5 行的数字只用来确认程序工作正常，没有物理意义。
想确认整个安装都正常，再运行 `python tests/run_all.py --quick` (教程 01 第 5 节)。

## 1. 按任务找教程

| 我想…… | 最短路线 | 外部程序 |
|---|---|---|
| 算一个晶体的空穴 / 电子迁移率 | 02：`crystal` → `diagnose` → `tlt` 或 `kmc` (EHT 耦合，几秒)；精确计算时用 Gaussian / ADF 算 `crystal` 写出的二聚体，再 `mobility --dimers` | 🟢 / 🔴 |
| 得到重组能 λ、黄昆因子、量子隧穿速率 | 03：`reorg-gen` → Gaussian → `reorg-analyze` → `reorg-decomp` → `tunneling` → `isotope` | 🔴 |
| 算 TADF 分子的 k_r、k_IC、k_ISC、k_RISC | 04 (方法与演示) → 07 (真实分子：SOC、NAC、HT、高精度 ΔE_ST，以及与实验对照的 k_RISC) | 🔴 + 🟡 (PySOC / ORCA) |
| 带 MD 动态无序的晶体迁移率 | 09：`md-setup` → GROMACS → `ceds traj` → `hopping` (跳跃区)；非跳跃区转 TLT (09 第 3.1 节) | 🟡 + 🔴 (力场电荷) |
| 预测 OLED 的 η_out、Θ 与 EQE | 10：`outcouple` (纯内置) → `theta` → `theta-calib` (第 3.1 节) → `outcouple --tadf` → `eqe-series` | 🟢 / 🔴 |
| 算无定形 (掺杂) 薄膜的迁移率、TOF、SCLC | 11：`film-setup` → `film-run` → `film-workflow` 一键批处理 (第 8 节) | 🟡 GROMACS + 🔴 |
| 能带迁移率 (形变势) | 05：`dp-gen` → 周期性 DFT → `dp` | 周期性 DFT |
| 让别人一键重现我的结果 | 06：项目文件 `project new / check / run` | 🟢 |
| 先看一个真实分子从头到尾怎么算、和实验差多少 | 12：`case open mcp` → `case run` → `case compare` (mCP 非晶主体，附带全部中间结果) | 🟢 |

## 2. 教程之间的依赖

箭头表示“前一篇的输出文件是后一篇某条命令的输入”。01 是所有教程的前提；其余教程缺少前置输出时，
部分命令可以先用 `examples` 中的演示文件代替 (见第 3 节)。

```mermaid
graph LR
  T01[01 安装] --> T02[02 晶体迁移率]
  T01 --> T03[03 重组能]
  T01 --> T04[04 TVCF / TADF]
  T01 --> T05[05 形变势]
  T01 --> T06[06 项目文件]
  T03 -- "λ_h, λ_e → --lam" --> T02
  T03 -- "*_modes.csv → kmc --rate fgr" --> T02
  T04 --> T07[07 MR-TADF 全流程]
  T04 -- "tadf.json → outcouple --tadf" --> T10[10 Θ 与 EQE]
  T07 -- "tadf.json → outcouple / rolloff" --> T10
  T07 -- "energies.json, soc_*.csv → optoel" --> T08[08 激子与光电一体]
  T09[09 溶剂化晶体 MD] -- "批处理作业文件夹 → optoel / series" --> T08
  T09 -- "批处理作业文件夹 → --species" --> T11[11 薄膜迁移率]
  T10 -- "film-setup / film-run 的薄膜帧" --> T11
  T02 -. "非跳跃区的动态无序：ceds" .-> T09
  T01 --> T12[12 示例案例 mCP]
  T11 -. "同一流程的完整算例" .-> T12
```

文字版 (不显示 Mermaid 的阅读器中看这张表)：

| 文件 | 由哪篇的哪条命令产生 | 被哪篇的哪条命令读入 |
|---|---|---|
| λ_h、λ_e (`reorg.json`) | 03 `reorg-analyze` | 02 `diagnose --lam-h/--lam-e`、`kmc --lam`、`mobility --lam`；09 `hopping --lam-h/--lam-e` |
| `*_neutral_modes.csv`、`*_ion_modes.csv` | 03 `reorg-decomp --csv` | 03 `tunneling --modes`；02 `kmc --rate fgr --modes` |
| `tadf.json` | 04 / 07 `tadf --out` | 10 `outcouple --tadf`、`rolloff --tadf` |
| `energies.json` | 07 `hl-energies` | 07 `tadf --energies`；08 `optoel --energies` |
| `soc_S1geom.csv` | 07 第 2 步 (PySOC) | 07 `tadf --soc-file`；08 `optoel --soc-file` |
| `ht_soc/ht_soc.csv`、`ht_soc/ht_sv.csv` | 07 `ht-read` | 07 `tadf --ht-soc`、`--ht-sv` |
| 作业文件夹 (`01_S0_optfreq` … `12`) | 09 `batch1-gen` / `batch2-gen` + Gaussian | 08 / 09 `optoel`；11 `site-disorder`、`film-couplings`、`film-lambda` 的 `--species HST=jobs/…` |
| `ceds_traj.csv` (⟨V⟩、σ_V) | 09 `ceds traj` | 09 `hopping --stats` |
| 薄膜帧 `film/*.gro` | 10 / 11 `film-setup` + `film-run` | 10 `theta --film`；11 第 2–6 步 |
| `theta.json` | 10 `theta --out` | 10 `outcouple --theta-json` |
| `*_optoel.json` | 08 / 09 `optoel --out` | 09 `series` |
| `*_oc.json` | 10 `outcouple --out` | 10 `eqe-series` |

每篇教程开头的“前置”一行写明它需要哪些教程或文件。

## 3. 每一步需要什么：演示文件能跑到哪里

依赖等级：🟢 纯内置 (只需 Mobilis 和 `examples` 中的文件)；🟡 需要免费程序 (ORCA 学术版、PySOC、Multiwfn + Sobtop、
GROMACS、xtb)；🔴 需要商业程序 (Gaussian、ADF/AMS) 的计算结果。生成输入文件的命令 (`crystal`、`reorg-gen`、`ht-gen`
等) 本身是 🟢，表中按“得到最终结果需要什么”来标。逐条命令的等级见 [命令依赖等级](命令依赖等级.md)。

| 教程 | 内容 | 演示文件可跑通的步骤 | 需要真实计算的步骤 |
|---|---|---|---|
| [01 安装与第一次运行](01_安装与第一次运行.md) | 安装、检查、第一次计算、自带测试、跨平台注意事项 | 全部 🟢 | — |
| [02 晶体的电荷迁移率](02_晶体电荷迁移率.md) | CIF → 近邻二聚体 → EHT 转移积分 → TLT、KMC、方法对比、诊断 | 第 1、3、4、5 步与第 2 步的 EHT 部分 🟢 | 第 2 步的 Gaussian 投影法 / ADF 片段法 J 🔴 |
| [03 重组能与量子核隧穿](03_重组能与量子核隧穿.md) | 四点法重组能、简正模式分解、费米黄金规则跳跃速率 | 第 1 步生成输入 🟢 | 第 1–3 步的结果都要 Gaussian 的 log / fchk 🔴 |
| [04 激发态速率与 TADF](04_激发态速率与TADF.md) | TVCF：k_r、发射光谱、k_IC、k_ISC、k_RISC，S1/T1 动力学 | 第 2、3、4 步全部 🟢 (`tvcf_demo`) | 第 1 步：真实分子的 fchk 🔴；SOC、NAC 🟡 (ORCA / PySOC) 或 🔴 |
| [05 形变势能带迁移率](05_形变势能带迁移率.md) | 应变晶胞、弹性常数与形变势、Bardeen–Shockley 与玻尔兹曼输运 | 第 1、3 步 🟢 (`dp_demo`，人工构造的数字) | 第 2 步周期性 DFT (VASP、QE、CP2K 等) |
| [06 项目文件](06_项目文件.md) | 把整套设置保存为一个文件，检查并重新运行 | 全部 🟢 | — |
| [07 MR-TADF 光物理全流程](07_MR-TADF光物理全流程.md) | PySOC / NAC、光谱与 FWHM、HT 与自旋–振动耦合、高精度 ΔE_ST、T2/T3 动力学、不确定度、低频模、晶体环境 | 无 (命令格式可用 `-h` 核对) | 全部：Gaussian 🔴、PySOC 🟡、ORCA STEOM-DLPNO-CCSD 🟡 (第 5 步) |
| [08 晶体中的激子与光电一体计算](08_晶体中的激子与光电一体计算.md) | 聚集体光谱 (Davydov、H/J、浓度效应)、一次计算迁移率与光物理 | 无 | S0/S1/T1 (及离子) 的 fchk 🔴 |
| [09 溶剂化晶体、GROMACS MD 与动态无序跳跃](09_溶剂化晶体MD与动态无序跳跃.md) | 溶剂与空隙、Sobtop + GROMACS 晶体 MD、σ_V → ⟨V²⟩ 跳跃迁移率、转入 TLT、第二批作业、多晶体汇总 | 第 1 步 `cif-clean` 🟢；第 3.1 节 `ceds md --source eht` 🟢 | 第 2 步 RESP + Sobtop 🟡 (需要 S0 fchk 🔴)、GROMACS 🟡；第 4 步 Gaussian 🔴 |
| [10 水平偶极比 Θ、出光效率与 EQE](10_水平偶极比与EQE.md) | 多层膜偶极发光、η_out(Θ)、Purcell 效应、TADF η_激子、Θ 预测与校准、与 EQE_max 对照、常见异常 | 第 1 步 🟢；第 2 步用 04 的演示 `tadf.json` 🟢 | 第 3 步 S1 TD log 🔴、蒸镀 MD 🟡；第 5 步 `tadf` 的输入 🔴 |
| [11 无定形薄膜迁移率全流程](11_无定形薄膜迁移率全流程.md) | 能量无序与空间相关、近邻转移积分与 DFT 校准、内 / 外重组能、迁移率精确解、z 周期、TOF 与 SCLC、一键批处理、常见异常；第 10 节：从 Gaussian 作业、Multiwfn + Sobtop 力场、400 分子体相玻璃到校准与构象项的实际操作清单 (每步的命令、按键、检查与常见错误) | 无 | 薄膜 MD 🟡 (GROMACS + Sobtop)；量子化学作业文件夹 🔴；第 3 节 DFT 校准 🔴 |
| [12 示例案例 mCP](12_mCP示例案例：非晶主体的迁移率与实验对比.md) | 真实分子的完整算例：结构检查、量子化学输入、力场与非晶 MD、近邻耦合、能量无序、迁移率与尺寸外推、与实测 μ、σ、IE 对比 | 全部 🟢 (案例附带 MD 与 DFT 结果) | 重做 MD 🟡 (GROMACS)；重做 λ 与电荷 🔴 |

## 4. 检查点与 `examples/test_run`

每篇教程末尾有“检查点”一节，列出关键输出的数值或合理范围，用来判断“跑通了、结果也正常”，而不只是“没报错”。
演示文件的数值在 Mobilis 1.68.0 (Linux，Python 3.13) 上实测；KMC 是随机模拟，数值会在给出的误差范围内变化。

`examples/test_run/run_test.py` 是整体的回归检查 (约 40 s)：它重现程序论文的表 2、图 3–7，把每个数字与
`expected_output/` 比较，最后一行报告是否一致。它与各教程的对应关系：

| test_run 步骤 | 内容 | 对应教程 |
|---|---|---|
| 1 | `kmc-validate --cif perylene.cif`：KMC 与 12 个精确解 | 02 第 5 步 |
| 2 | `mobility --lam 0.2 --path 5.0,30,2`：一维链，无规行走与 Wen 公式 (后者是前者的一半) | 02 第 2 步 (`mobility`) |
| 3 | `crystal anthracene.cif`、`reorg-gen`：近邻二聚体与 Gaussian 输入 | 02 第 1 步、03 第 1 步 |
| 4 | `kmc`、`tlt`：蒽的 EHT 耦合、晶体图 KMC 与 TLT | 02 第 4 步 |
| 5 | 4 种晶体、26 组二聚体的 B3LYP / ZINDO / EHT 耦合与 108 个迁移率张量 | 02 第 2 步 (EHT 与 DFT 的差别)、03 (B3LYP 重组能) |

## 5. 跨平台

路径、编码、`.bat` / `.sh` 的注意事项集中写在 [教程 01 第 6 节](01_安装与第一次运行.md#6-跨平台注意事项)；
后面用到外部程序的教程 (03、04、07–11) 都以它为准。

## 6. 方法的可信度

各方法与精确解、DFT 或实验的对照汇总在 [基准与验证](基准与验证.md)：KMC 与 12 个精确解、EHT / ZINDO 与 B3LYP 耦合、
并五苯的 Δ-学习耦合曲面回测、TVCF 与态求和，以及薄膜迁移率的精确解核对。
