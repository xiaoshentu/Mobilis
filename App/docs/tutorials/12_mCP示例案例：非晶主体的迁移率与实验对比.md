# 12 示例案例 mCP：非晶主体的空穴迁移率与实验对比

> **前置**：教程 01 (安装)。薄膜流程的背景见教程 11，重组能见教程 03。
> **外部程序**：不需要。案例附带了需要 GROMACS (🟡) 和 Gaussian (🔴) 的步骤的结果，其余各步都是 🟢。想自己重做那几步时，
> 命令也都写在下面。
> **两个版本** (2.26.2 起)：**演示版**从手绘结构出发，在 4 核电脑上约 20 分钟跑完 (第 2–9 节)；**正式版**用案例附带的
> 生产级输入 (40 帧平衡 MD、DFT 四点法 λ、二聚体校准的耦合、分布多极的 σ)，按 TOF 实验条件与实验逐点比较 (第 11 节)，
> 软件内步骤约 10 分钟。

mCP (1,3-双(9-咔唑基)苯，C30H20N2) 是蓝光磷光和 TADF 器件里常用的宽带隙主体，在器件中是**非晶薄膜**。这个案例从一个
手绘、没有优化的结构出发，走完“分子 → 力场 → 非晶体相 → 转移积分 → 能量无序 → 迁移率”，最后和实测值放在一起。
它也是一个模板：把文件换成自己的分子，同样的命令就能用。

> **关于晶体**：早先测试 mCP 时用过一个人工搭的 P1 晶胞 (每胞一个分子，密度 0.85 g/cm³，远低于真实值)，只用来检查晶体
> 相关命令能不能跑，数值没有物理意义，所以没有放进案例。mCP 在器件里是非晶的，案例因此用非晶体相 MD。要算真实晶体，
> 请从晶体结构数据库取 CIF，按教程 02 进行。

## 0 三条命令跑完整个案例

```
..\..\Tools\MobilisCLI.bat --lang zh case open mcp
cd mcp_case
..\..\Tools\MobilisCLI.bat --lang zh case run mcp --dir .
..\..\Tools\MobilisCLI.bat --lang zh case compare mcp --dir .
```

- `case open` 把案例复制到 `mcp_case` 文件夹 (`--to` 指定别的位置)，并列出全部步骤和每步的命令。
- `case run` 依次运行全部 🟢 步骤；`--only cpl,sd` 只运行其中几步，`--quiet` 不显示各步输出。
- `case compare` 读取文件夹中的结果，与 `bench-ref --dataset exp4` 中 mCP 的实测值并列；还没有结果时用案例附带的参考结果
  (也可以加 `--reference` 直接看)。`--out mcp_results` 同时写出 `bench-ref --results` 能读的 csv。
- `case list` 列出全部案例，`case info mcp` 只列步骤不复制。
- `--track formal` 换成正式版：`case run mcp --dir . --track formal` 运行正式版的软件内步骤，`case compare mcp --dir . --track formal`
  按 TOF 条件逐点对比 (见第 11 节)；不加时是演示版，`case info mcp --track all` 列出两个版本的全部步骤。

**图形界面**：文件 → 打开示例案例… (或首页“mCP 薄膜 · 与实验对比”、帮助 → 示例案例)。选好文件夹后点“复制案例到此文件夹”，工作目录
会切到这里；每一步的“打开”按钮打开对应的命令窗口，参数已经填好，点“运行”即可；“运行全部软件内步骤”一次跑完，
“与实验值对比”给出对照表。需要外部程序的步骤标为橙色 / 红色，打开时会提示案例中已附带它的结果。窗口上方的“计算版本”
可在演示版、正式版和全部之间切换，步骤列表、“运行全部软件内步骤”和“与实验值对比”都按所选版本进行。

## 1 案例里有什么

| 文件 | 内容 | 来源 |
|---|---|---|
| `mol/mCP_handdrawn.pdb` | 手绘结构，没有优化 (咔唑–苯二面角 20°) | 起始结构 |
| `mol/mCP_S0.xyz`、`mCP_cation.xyz`、`mCP_anion.xyz` | 中性、阳离子、阴离子的优化结构 (二面角 46°) | GFN2 半经验优化 |
| `mCP/` | 批处理文件夹：参考结构 + 中性 / 阳离子 / 阴离子的 ESP 电荷表 (`*_chelpg.chg`) | B3LYP/6-31G(d)，在 S0 结构上 |
| `reference/lambda.json` | 四点法 λ、气相垂直 IP / EA | B3LYP/6-31G(d)，在上面三个结构上的单点 |
| `md/mCP_bulk_frames.gro`、`md/bulk.json` | 250 个分子的体相 MD，300 K 生产段最后 4 帧 (间隔 10 ps)；降温时的 ρ(T) | `ff-build` + `bulk-setup` + GROMACS |
| `reference/` 其余文件 | 第 4–6 步的参考输出 (json、csv、图) | 本版本的 Mobilis |

**理论水平**：附带的几何是半经验优化，λ 与电荷是在这些几何上的 B3LYP 单点，不是完整的 DFT 优化；它们足够让整个流程
跑通、给出量级正确的结果。正式发表前，用第 2 步写出的 Gaussian 作业 (B3LYP-D3BJ 优化 + 四点法 + CHELPG + 极化率) 的输出
替换 `mCP/` 中的文件，再重跑第 4–6 步 (见第 9 节)。

**演示版是快速演示用的简化流程。** 为了在普通电脑上几十分钟内跑完，演示版在下面几处做了简化；正式版 (第 11 节) 把
这些都换成了生产级输入：

| 项目 | 演示版 | 正式版 (案例附带，第 11 节) |
|---|---|---|
| 内重组能 λ | 2λ1 估计 0.09 eV (半经验结构上的单点) | B3LYP-D3BJ/6-31G(d) 四点法 0.075 eV |
| 外重组能 λ_out | `--lam-out 0` | 40 帧平衡 MD 的能隙涨落，0.034 eV (`film-outer` 给 0.032) |
| 体相 MD | 250 个分子，快速降温后 300 K 生产 200 ps，取 4 帧 | 同一盒子再做 5 ns 平衡 MD (ρ = 1.160 g/cm³)，取 40 帧 |
| 转移积分 | EHT，未校准 | EHT × k，k_h = 2.28 (20 个 DFT 二聚体，R² = 0.97) |
| 位点能 | ESP 点电荷 + Thole 极化，σh 117 meV | 分布多极 (DMA) + 极化，σh 137 meV (静态 135 meV) |
| 与实验比较 | 零场 μ∞ 对 PF 外推的零场值 | 1.2 µm 膜的 TOF 瞬态，在实验的 4 个场强下逐点比较 |

所以演示版的数值只用来熟悉命令和检查程序，不应当作 mCP 的计算结果引用；要引用请用正式版。

## 2 第 1 步：先检查结构

```
..\..\Tools\MobilisCLI.bat --lang zh shape mol/mCP_handdrawn.pdb mol/mCP_S0.xyz --out shape.csv
..\..\Tools\MobilisCLI.bat --lang zh geom-diff mol/mCP_S0.xyz mol/mCP_handdrawn.pdb --top 4
```

| | L1 / L2 / L3 (Å) | 咔唑–苯二面角 |
|---|---|---|
| 手绘结构 | 17.6 / 8.8 / 2.9 | 20° |
| 优化结构 | 16.5 / 7.2 / 6.2 | 46° (DFT 文献约 50–55°) |

手绘结构几乎是平的 (L3 只有 2.9 Å)，两种结构的 RMSD 为 1.08 Å，咔唑的 C–N 键短了约 0.06 Å。**直接拿手绘结构建力场或算
耦合，堆积和 J 都会错。**任何分子都应先做 S0 优化 (第 2 步的 01 作业)。

## 3 第 2 步：量子化学作业 (🔴，案例已附带结果)

```
..\..\Tools\MobilisCLI.bat --lang zh batch1-gen mol/mCP_S0.xyz --name mCP --transport --outdir gaussian_jobs --newline lf
```

写出 11 个作业：01 S0、04 / 05 离子优化，08–11 四点法单点，12 极化率，17 / 20 / 21 CHELPG 电荷 (后面的作业从前一个 chk
读结构)。Windows 上去掉 `--newline lf`。算完后把输出放进 `mCP/` (文件名不变)，第 5 步就会改用它们。

案例附带的结果 (`reference/lambda.json`)：

| 量 | 数值 | 说明 |
|---|---|---|
| λh | 约 0.09 eV (2 × λ1 = 2 × 0.044) | 阳离子弛豫的一半乘 2；正电荷分在两个咔唑上，λ 小 |
| λe | 约 0.23 eV (2 × 0.113) | |
| 气相垂直 IP / EA | 6.59 / −0.44 eV | 绝热值 6.55 / −0.33 eV；B3LYP 的 IP 系统偏低 (M06-2X 文献值 7.38 eV) |
| 中性分子偶极矩 | 1.18 D | ESP 电荷 |

四点法的另一半 λ2 (中性分子在离子结构上的能量升高) 在这里接近 0，空穴甚至略为负值：半经验结构不是 B3LYP 的极小点，
四点法要求四个结构都在同一理论水平上优化。所以案例取 2λ1 作估计，`lambda.json` 中两种数都有。λ 对结果的影响见第 7 节
(λh 从 0.09 换成 0.15 eV，μ 只降 30%)。

## 4 第 3 步：力场与非晶体相 (🟢 + 🟡)

```
..\..\Tools\MobilisCLI.bat --lang zh ff-build mol/mCP_S0.xyz --name mCP --out ff
..\..\Tools\MobilisCLI.bat --lang zh bulk-setup --itp ff/mCP.itp --geom ff/mCP.gro --n 250 --T-melt 700 --melt-ps 150 --cool-ps 400 --prod-ps 200 --outdir bulk
..\..\Tools\MobilisCLI.bat --lang zh bulk-run bulk --nt 4
```

最后一条需要 GROMACS，案例已附带它的结果。

- `ff-build` 不需要外部拓扑程序：52 个原子，58 个键，152 个二面角；两个咔唑–苯的 N–C 键是软二面角，先用通用势垒
  (报告里列出，可以用 `torsion-gen` / `torsion-fit` 精修)。电荷默认用快速的 Gasteiger 电荷；有 17 号作业的输出时加
  `--charges` 读 ESP 电荷。
- `bulk-setup` / `bulk-run`：250 个分子 (13000 个原子) 松散堆积 → 700 K 熔融与 1000 bar 压缩 → 400 ps 降到 300 K → 300 K
  NPT 200 ps，共约 1 ns。4 核约 1.2 h。
- 结果：300 K 密度 **1.107 ± 0.010 g/cm³**。最后 4 帧 (170–200 ps) 存为 `md/mCP_bulk_frames.gro`。
- `bulk-run` 顺带用 ρ(T) 拟合了 Tg = 579 K。这里降温速率约 1000 K/ns，比 DSC 快十几个数量级，所以远高于实测的 55–66 °C；
  要预测 Tg，请慢降温并用 `tg-calib` 以已知材料校准 (帮助 → 常见问题)。案例不把这个数和实验比较。

## 5 第 4 步：近邻转移积分 (🟢，约 2 分钟)

```
..\..\Tools\MobilisCLI.bat --lang zh film-couplings --gro md/mCP_bulk_frames.gro --species mCP=mCP --z-period box --frames 4 --orbitals 2 --out mcp_cpl
```

- `--z-period box`：MD 盒子三个方向都是周期的。
- `--orbitals 2`：mCP 有两个咔唑，HOMO / HOMO−1 只差约 0.1 eV，LUMO / LUMO+1 几乎简并 (EHT 中相差 2 meV)。只用一个轨道时
  J 取决于两个简并轨道怎样混合，没有确定意义 (程序会提示)。用 2 个轨道的 √(ΣJ²/n²)，结果与轨道混合无关。
- 柔性分子 (94% 的分子与参考结构 RMSD > 0.5 Å) 自动用 MD 坐标。

结果：4 帧 4601 个近邻对，每个分子 9.2 个近邻；空穴 rms J = 6.4 meV，|J| 中位数 2.4 meV；电子 rms J = 9.1 meV。
J 是 EHT 值，**没有用 DFT 校准** (见第 9 节)。

## 6 第 5 步：位点能与能量无序 (🟢，约 15 分钟)

```
..\..\Tools\MobilisCLI.bat --lang zh site-disorder --gro md/mCP_bulk_frames.gro --species mCP=mCP --z-period box --frames 4 --jobs 4 --gas mCP:IP=6.60,EA=-0.44 --out mcp_sd
```

- `--species mCP=mCP`：参考结构和三个电荷态的 ESP 电荷都从 `mCP/` 文件夹读 (`*_01_S0_optfreq.xyz` 与 `*_chelpg.chg`)。没有
  12 号极化率作业时，Thole 极化率用内置值。
- 几何用默认的 `auto`：mCP 在 MD 中的构象和参考结构差别大 (RMSD 中位数 1.96 Å)，程序自动用 MD 坐标。**不要用
  `--geometry qm`**：把刚性的参考结构叠到这样的分子上会和近邻重叠，σ 会虚高到 340 meV 以上 (程序会警告)。
- `--gas`：第 2 步的气相垂直 IP / EA，用来给出固态能级。

结果 (4 帧 × 250 个分子)：

| | 空穴 (阳离子) | 电子 (阴离子) |
|---|---|---|
| σ 总宽度 | **117 meV** | 135 meV |
| 静态 / 动态 | 110 / 47 meV | 126 / 54 meV |
| 近邻能量相关 C | 0.17 | 0.16 |
| 固态能级 | IE 均值 5.95 eV，**起始值 5.72 eV** | EA 均值 0.05 eV，起始值 0.32 eV |
| 极化能 (静电 + 诱导) | −0.16 − 0.49 eV | −0.16 + 0.65 eV |

对照：不用 DFT 电荷 (`--species mCP=mCP/mCP_01_S0_optfreq.xyz`，内置电荷 + 前线轨道 Δq) 时 σh = 161 meV，偏大。含氮分子
请务必用 ESP 电荷。

注意：默认的偶极–偶极截断 (`--r-dd 10`) 会让绝对能级整体偏移至多约 0.1 eV，σ 不受影响；要精确的 IE / EA 时加 `--r-dd 0`
(教程 11 第 2 节)。

## 7 第 6 步：迁移率与尺寸外推 (🟢，约 1 分钟)

```
..\..\Tools\MobilisCLI.bat --lang zh film-kmc --sites mcp_sd_sites.csv --pairs mcp_cpl_pairs.csv --lam 0.09 --rate marcus --carriers hole --temperatures 250 275 300 325 350 --out mcp_kmc
..\..\Tools\MobilisCLI.bat --lang zh film-network --sites mcp_sd_sites.csv --pairs mcp_cpl_pairs.csv --lam 0.09 --lam-out 0 --rate marcus --carriers hole --out mcp_net
```

**film-kmc** (250 个分子的盒子，零场精确解)：

| T / K | 250 | 275 | 300 | 325 | 350 |
|---|---|---|---|---|---|
| μh 面内 (cm²/Vs) | 4.6e-5 | 1.1e-4 | **2.3e-4** | 4.4e-4 | 7.7e-4 |

- 300 K 各向平均 1.9e-4、垂直膜面 1.3e-4；λh 取 0.15 eV 时 300 K 面内为 1.6e-4。
- 按实验的做法拟合 μ(T)：GDM σ = 77 meV，Arrhenius E_a = 213 meV。拟合的 σ 比态密度宽度 (110 meV) 小，这是有重组能与
  空间相关时的正常现象 (程序有说明)，和 TSL 比较要用第 5 步的 σ。
- 程序提示“有效占据位点数 3”：250 个分子的盒子里，平衡时载流子只停在几个最深的位点上，结果取决于这几个位点。
  所以下一条命令要做尺寸外推。

**film-network** (与薄膜统计相同的大网络，每种尺寸 3 个随机网络)：

| 超胞 | 1× | 2× | 3× | 4× | 5× | 6× |
|---|---|---|---|---|---|---|
| 位点数 | 250 | 2000 | 6750 | 16000 | 31250 | 54000 |
| μh (cm²/Vs) | 3.5e-4 | 4.5e-4 | 1.2e-4 | **8.8e-5** | 0.2–1.1e-4 | 1.7e-4 (1 个网络) |

默认的 1–4× 约 1 分钟，μ∞ = 8.8e-5 cm²/Vs，但最大两个尺寸差 39%，程序标为“尚未收敛”；5×、6× (另算，各需十几分钟)
在 1e-4 附近来回波动。σ = 110 meV 时深陷阱位点很少，大网络里每次抽到的最深位点不同，所以结果波动大。演示版的 μ∞ 只能
看数量级 (约 1e-4 cm²/Vs)。2.26.4 起 film-network 会直接给出 95% 数值范围并提醒：对正式版的 mCP 位点能 (σ/kT ≈ 5.2)，
2× 超胞、3 个网络的试算范围是 2.3e-5 – 6.2e-4，仅 σ 的统计误差就让 μ ÷3.6 / ×2.9。**这个范围是数值 (抽样) 误差，
不是与实验的误差**；与实验的比较见第 8 节和第 11 节。

## 8 第 7 步：与实验对比

```
..\..\Tools\MobilisCLI.bat --lang zh case compare mcp --dir . --out mcp_results
..\..\Tools\MobilisCLI.bat --lang zh bench-ref --dataset exp4 --detail
```

第二条列出实验值的测量方法与出处。

| 量 | Mobilis | 实验 | 比较 |
|---|---|---|---|
| 空穴迁移率 μh (300 K) | 8.8e-5 (μ∞)；2.3e-4 (250 分子盒子) | 1.0e-4 (TOF 外推到零场)；2.8–4.9e-4 (1.66–4.13e5 V/cm) | 零场下 μ∞ 看起来与实验接近，但这部分是误差抵消 (见下文)；盒子值高约 2 倍 |
| 空穴能量无序 σh | 0.117 eV | 0.140 eV (TSL) | 小 23 meV |
| 薄膜电离能 IE (起始值) | 5.72 eV | 5.9 (UPS) / 5.98 (PESA) | 低 0.2 eV |

`case compare` 的输出就是这张表；实验值的方法、条件与出处用 `bench-ref --dataset exp4 --detail` 查看 (mCP 的 μh 来自
TOF，室温，1.2 µm 厚的薄膜，四个场强点由原文图 7b 读出，零场值由这四点外推；本例的 μ 是零场值，应与零场值比较。σh 是文献表中的 TSL 值，没有原始出处，可信度为 B 级)。

**为什么演示版的零场值“对上了”**：演示版有两个方向相反的误差。点电荷给的 σh (117 meV) 偏小约 20 meV，单这一项就让 μ
偏高一个数量级以上；未校准的 EHT 耦合偏小 (k = 1 而不是 2.28)，μ ∝ k²，又让 μ 偏低约 5 倍；再加上 λ_out = 0。三者大部分
相互抵消，所以零场值碰巧接近实验。把它们都换成生产级输入后 (正式版)，再在实验的场强下模拟 TOF：单个形貌的结果在实验
的 0.12–2.5 倍之间，4 个独立形貌的平均为 0.76–0.84 倍 (95% 范围 0.2–3 倍，第 11 节)。评价方法应看这个结果。另外，实验的
零场值本身是从 1.66e5 V/cm 以上的四个点按 Poole–Frenkel 外推的，误差也不小。

文献中同类模拟 (同一组 12 种主体材料，DFT 多极 + 极化) 给 mCP 的是 σh 127 meV、IE 6.14 eV、μh 2.4e-4，见
`bench-ref --dataset mondal2021`。

## 9 偏差从哪里来，怎样改进

按对结果的影响排序：

1. **转移积分没有校准**。EHT 和 DFT 之间有一个比例系数 k，μ ∝ k²。用
   `film-couplings ... --export-dimers calib --calib-pairs 20` 写出 20 个代表性二聚体的 Gaussian 输入，算完后
   `film-couplings ... --pairs mcp_cpl_pairs.csv --calibrate calib` 定 k。各分子自己的 20 个二聚体给出的空穴 k：mCP 2.28、
   TAPC 2.34、NPB 2.07、CBP 2.00 (19 种晶体的基准是 2.27)，μ 因此升高 4–5 倍。不要把这当成“补上差距”：它和第 3 条
   方向相反，要一起做。四个分子都用自己的 k、λ_out 和分布多极的 σ 后，与 TOF 实验在相同场强下比较：TAPC 高 1.0–1.6 倍，
   NPB 高 2.7–3.6 倍，CBP 高 1.0–2.3 倍，mCP 为 0.76–0.84 倍 (4 个独立形貌的平均，第 11 节)。
2. **λ 只是估计**。用第 2 步的 Gaussian 作业得到真正的四点法 λ。λh 从 0.09 换到 0.15 eV，μ 降约 30%。
3. **σ 偏小 20 meV**。μ 对 σ 是指数敏感的 (σ 从 117 升到 140 meV，按 GDM 公式 μ 会再降一个数量级以上)。主要原因是
   点电荷：ESP 点电荷表示不出咔唑的四极矩，四个分子的 σ 都因此偏小约 30%。改用分布多极 (Gaussian 的 fchk 经 Mobilis 的 `dma` 命令得到
   punch 文件，`site-disorder --multipoles mCP=…punch --ion-multipoles mCP:cation=…punch`) 后 mCP 的 σh 为 137 meV
   (原来的盒子) 和 122 meV (4 个独立形貌的平均)，TSL 为 140 meV (TAPC 66 / 实验 67，NPB 76 / 88，CBP 107 / 100–125 meV)。多极计算慢约 10 倍，正式版只用 2 帧。
   其它可改进处：两个 N–C 软二面角的通用势垒 (`torsion-gen` / `torsion-fit`)、极化率作业 (12)、构象项 (`site-conf`，教程 11)。
4. **外重组能**。演示版用 λ_out = 0；正式版由 40 帧平衡 MD 的能隙涨落得到 λ_out = 0.034 eV (`film-lambda` 或
   `film-outer`)。λ_out 与 λ 是否重复计入：两者来自不同的自由度，不直接重复；即使按最坏情况扣除，μ 也只变约 1.3 倍。
5. **尺寸外推不收敛**。mCP 的 σ/kT ≈ 5.2，平衡时载流子只停在少数最深的位点上 (有效占据位点数 3–12)，周期超胞越大
   抽到的深陷阱越多，稳态 μ 一直在降 (正式版输入：4× 4.4e-5，6× 1.4e-5 cm²/Vs)。所以正式版不用稳态 μ∞，而是直接模拟
   实验：1.2 µm 膜的 TOF 瞬态电流，载流子在飞行时间内来不及走到最深的陷阱，与实验的读法一致。
6. **IE 低 0.2 eV**。主要来自 B3LYP 的气相 IP；用 `omega-gen --eps 3` 做 ω 调优，或加 `--r-dd 0` 算精确的绝对能级。

演示版只用软件内的方法和单点 DFT，μ 与实验差 2–6 倍、σ 差 20%、IE 差 0.2 eV。这个“接近”部分来自简化之间的抵消；
做完第 1–5 条并用 4 个独立形貌平均 (即正式版) 后，在实验场强下为实验的 0.76–0.84 倍，95% 范围 0.2–3 倍。

## 10 换成自己的分子

1. 把优化好的结构放在 `mol/`，第 2 步的 `--name` 改成自己的分子名，在 Gaussian 中算完后把输出放进同名文件夹。
2. 第 3 步 `ff-build --name`、`bulk-setup --n`；盒子至少 250 个分子，更大更好 (第 6 步的有限尺寸)。
3. 第 4–6 步只需改 `--species 名称=文件夹`；分子有两个或多个弱耦合的生色团时用 `--orbitals 2`。
4. `bench-ref --dataset exp4` 只收录 TAPC、NPB、CBP、mCP；其它分子把实测值写进一个 csv，用 `bench-ref --results` 对比。

## 11 正式版：生产级输入，按 TOF 实验条件对比

```
..\..\Tools\MobilisCLI.bat --lang zh case info mcp --track formal
..\..\Tools\MobilisCLI.bat --lang zh case run mcp --dir . --track formal
..\..\Tools\MobilisCLI.bat --lang zh case compare mcp --dir . --track formal --out mcp_formal_results
```

正式版的输入都在 `formal/` 和 `ensemble/` 文件夹，需要外部程序的四步 (🔴 / 🟡) 附带结果，三步 🟢 在本机约 10 分钟：

| 步骤 | 内容 | 附带的结果 |
|---|---|---|
| f_lam 🔴 | B3LYP-D3BJ/6-31G(d) 四点法 λ | `formal/lambda_dft.json`：λh = 0.075 eV |
| f_md 🟡 | 演示版的盒子再做 5 ns、300 K 平衡 MD，取 40 帧 | `formal/mCP_eq_last2.gro` (最后 2 帧)、`formal/eq_density.xvg` (ρ = 1.160 g/cm³) |
| f_cal 🔴 | 20 个二聚体的 DFT 转移积分，校准 EHT 系数 | `formal/mcp_cpl_dft.json`：k_h = 2.28 (R² 0.97)，k_e = 1.50；`formal/cpl_eq_pairs.csv` (40 帧，已乘 k) |
| f_sd 🔴 | 分布多极位点能，2 帧 × 250 个分子 | `formal/sd_eq_dma_sites.csv`：σh = 137 meV (静态 135)，IE 起始值 5.65 eV |
| f_outer 🟢 | 40 帧点电荷位点能的能隙涨落 → λ_out | `mcp_formal_outer_lambda.json`：中位数 0.032 eV |
| f_tof 🟢 | 1.2 µm 膜、4 个场强的 TOF 模拟 (每个场强 4 个膜) | `mcp_formal_tof.json` |
| f_ens 🟢 | 4 个独立形貌的汇总与 95% 范围 (`film-ensemble`) | `ensemble/form_1…4/`：各形貌的 TOF 结果与多极 σ；输出 `mcp_formal_ens_ensemble.json` |

```
..\..\Tools\MobilisCLI.bat --lang zh film-outer --sites formal/sd_eq_sites.csv --pairs formal/cpl_eq_pairs.csv --geometry md --out mcp_formal_outer
..\..\Tools\MobilisCLI.bat --lang zh film-network --sites formal/sd_eq_dma_sites.csv --pairs formal/cpl_eq_last2_pairs.csv --lam 0.075 --lam-out 0.034 --rate marcus --carriers hole --sizes 1 --seeds 1 --no-ablation --fields 1.66e5 2.5e5 3.33e5 4.13e5 --experiment tof --thickness 1200 --tof-films 4 --out mcp_formal_tof
..\..\Tools\MobilisCLI.bat --lang zh film-ensemble --plan ensemble/seeds.json --filename mcp_formal_tof.json --out mcp_formal_ens
```

- `film-outer` 的 few_frames 表示部分近邻对只在少于 20 帧中接触，geometry_unverified 表示位点能用的是 MD 坐标 (柔性分子)，
  在这里都在预期之内；它的 0.032 eV 与 `film-lambda` 的 0.034 eV 一致，TOF 一步用 0.034。
- `--experiment tof --thickness 1200` 按实验的膜厚和电压模拟瞬态电流，μ 由电流曲线 (双对数) 的两条切线交点读出，和实验
  的读法相同；同时给出 t½ 读法的值。输出前面的“1× 网络稳态 μ”(约 1.8e-3) 是 250 个分子的周期盒子，不收敛，不和实验比。

**单个形貌 (案例原来的盒子)** 的结果 (4 个随机膜；程序同时给出 4 个膜之间的散布约 ×/÷ 1.3，这是数值误差，不是与实验的误差)：

| 场强 (V/cm) | 1.66e5 | 2.50e5 | 3.33e5 | 4.13e5 |
|---|---|---|---|---|
| 计算 μh (TOF，切线) | 4.05e-5 | 4.56e-5 | 6.27e-5 | 8.02e-5 |
| 实验 (Wu 2007 图 7b) | 2.8e-4 | 3.9e-4 | 4.4e-4 | 4.9e-4 |
| 计算 / 实验 | 0.14 (低 6.9 倍) | 0.12 (低 8.6 倍) | 0.14 (低 7.0 倍) | 0.16 (低 6.1 倍) |

更多的膜让结果更稳：24 个随机器件的平均为 1.66e5 V/cm 4.2e-5、4.13e5 V/cm 8.1e-5 cm²/Vs，**低 6.6 / 6.1 倍**；场强比
1.9 (实验 1.75)，场依赖的斜率基本对上。

**一个形貌不够**：μ 对 σ 极其敏感，σ 降 10% (约 14 meV) μ 就升 5–6 倍；250 个分子、2 帧的多极位点能只有 500 个能量，
最深的几个位点决定了 TOF 的拖尾，所以不同形貌之间 σ 就能差十几 meV。为此又做了 4 个**独立形貌** (随机种子 2101–2104，
各自建盒，700 K 熔融后 2 ns 降到 300 K，再做 3 ns 生产，取 20 帧)，每个都按同一流程 (k_h 2.28 耦合、多极位点能、λ 0.075、
λ_out 0.034、1.2 µm TOF) 计算：

| 形貌 | ρ (g/cm³) | σh (meV) | μh 1.66e5 | μh 4.13e5 | 计算 / 实验 |
|---|---|---|---|---|---|
| 原来的盒子 | 1.160 | 137 | 4.1e-5 | 8.0e-5 | 0.12–0.16 |
| 形貌 1 | 1.164 | 125 | 9.5e-5 | 1.9e-4 | 0.34–0.39 |
| 形貌 2 | 1.162 | 126 | 1.8e-4 | 3.3e-4 | 0.61–0.68 |
| 形貌 3 | 1.163 | 123 | 2.5e-4 | 4.7e-4 | 0.82–0.96 |
| 形貌 4 | 1.163 | 115 | 7.1e-4 | 9.2e-4 | 1.9–2.5 |
| **4 个独立形貌的几何均值** | | **122 ± 5** | **2.4e-4** | **4.1e-4** | **0.76–0.84** |
| 实验 | | 140 (TSL，B 级) | 2.8e-4 | 4.9e-4 | |

- `film-ensemble` 屏幕上先显示的 μ (约 9.6e-4) 是零场稳态值，不和实验比。表中的 TOF 值在 `mcp_formal_ens_ensemble.json` 的
  `by_field` 里，`case compare --track formal` 会直接读取它们。
- `film-ensemble` 给出的 95% 范围 (t 分布，4 个形貌) 是实验值的 0.2–3 倍，程序提示 morphology_unresolved：4 个形貌之间还
  没有收敛到 25% 以内。这个范围是形貌之间的数值误差，**不是与实验的误差**。
- 4 个独立形貌之间相差 5–7 倍，加上原来的盒子相差 12–17 倍，σh 与 μ 的关系很一致 (σ 越大 μ 越低)。σ/kT ≈ 5 的材料，必须用多个独立形貌再平均。
- 原来的盒子来自演示版的快速降温 (约 1000 K/ns)，制备条件不同，所以不并入平均。它的 σh 最高，TOF 最低；这来自降温快还是
  抽样，一个盒子分不清。把它也算进去，5 个形貌的平均为实验的 0.52–0.60 倍。
- 4 个独立形貌的平均 σh 为 122 meV，比 TSL 的 140 meV 小；但这个 TSL 值没有原始出处 (B 级)，而 μ 在 4 个场强下都与 TOF
  接近 (场强比 1.7，实验 1.75)，所以目前不把这 18 meV 当作方法的偏差。也不能排除 σ 偏小与其它误差相互抵消。
- 形貌 1 自己的 λ_out (20 帧) 为 0.033 eV，与所用的 0.034 一致。

和其它三个分子的对比 (同样的正式流程、相同场强)：TAPC 1.0–1.6 倍、NPB 2.7–3.6 倍、CBP 1.0–2.3 倍，mCP 0.76–0.84 倍
(4 个独立形貌)。TAPC、NPB、CBP 目前各只有一个形貌。

## 检查点

| 步骤 | 应该看到 |
|---|---|
| `case open` | `mcp_case` 中有 `mol/`、`mCP/`、`md/`、`reference/` 和 `case.json` |
| `shape` | 手绘结构 L3 = 2.9 Å，优化结构 6.2 Å |
| `film-couplings` | 4601 个近邻对；空穴 rms J = 6.4 meV |
| `site-disorder` | σh 117 meV (静态 110，动态 47)；IE 起始值 5.72 eV |
| `film-kmc` / `film-network` | 300 K 面内 2.3e-4 cm²/Vs，有效占据位点数 3；μ∞ 8.8e-5 (1–4×，提示未收敛) |
| `case compare` | 三行对照：μh、σh、IE；实验值 1.0e-4 cm²/Vs (零场)、0.14 eV、5.9 eV |
| `case run --track formal` | f_outer：λ_out 中位数 0.032 eV，40 帧；f_tof：4 个场强的 TOF μh；f_ens：4 个形貌，提示 morphology_unresolved |
| `case compare --track formal` | 六行对照：4 个场强的 μh (计算 / 实验 0.76–0.84)、σh 0.122 eV、IE 5.68 eV |
