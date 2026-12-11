# 12 示例案例 mCP：非晶主体的空穴迁移率与实验对比

> **前置**：教程 01 (安装)。薄膜流程的背景见教程 11，重组能见教程 03。
> **外部程序**：不需要。案例附带了需要 GROMACS (🟡) 和 Gaussian (🔴) 的两步的结果，其余各步都是 🟢，在 4 核电脑上
> 合计约 20 分钟 (其中位点能 15 分钟)。想自己重做那两步时，命令也都写在下面。

mCP (1,3-双(9-咔唑基)苯，C30H20N2) 是蓝光磷光和 TADF 器件里常用的宽带隙主体，在器件中是**非晶薄膜**。这个案例从一个
手绘、没有优化的结构出发，走完“分子 → 力场 → 非晶体相 → 转移积分 → 能量无序 → 迁移率”，最后和实测值放在一起。
它也是一个模板：把文件换成自己的分子，同样的命令就能用。

> **关于晶体**：早先测试 mCP 时用过一个人工搭的 P1 晶胞 (每胞一个分子，密度 0.85 g/cm³，远低于真实值)，只用来检查晶体
> 相关命令能不能跑，数值没有物理意义，所以没有放进案例。mCP 在器件里是非晶的，案例因此用非晶体相 MD。要算真实晶体，
> 请从晶体结构数据库取 CIF，按教程 02 进行。

## 0 三条命令跑完整个案例

```
python -m mobility_tool --lang zh case open mcp
cd mcp_case
python -m mobility_tool --lang zh case run mcp --dir .
python -m mobility_tool --lang zh case compare mcp --dir .
```

- `case open` 把案例复制到 `mcp_case` 文件夹 (`--to` 指定别的位置)，并列出全部步骤和每步的命令。
- `case run` 依次运行全部 🟢 步骤；`--only cpl,sd` 只运行其中几步，`--quiet` 不显示各步输出。
- `case compare` 读取文件夹中的结果，与 `bench-ref --dataset exp4` 中 mCP 的实测值并列；还没有结果时用案例附带的参考结果
  (也可以加 `--reference` 直接看)。`--out mcp_results` 同时写出 `bench-ref --results` 能读的 csv。
- `case list` 列出全部案例，`case info mcp` 只列步骤不复制。

**图形界面**：文件 → 打开示例案例… (或工具栏“示例案例”、帮助 → 示例案例)。选好文件夹后点“复制案例到此文件夹”，工作目录
会切到这里；每一步的“打开”按钮打开对应的命令窗口，参数已经填好，点“运行”即可；“运行全部软件内步骤”一次跑完，
“与实验值对比”给出对照表。需要外部程序的步骤标为橙色 / 红色，打开时会提示案例中已附带它的结果。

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

**这是快速演示用的简化流程，不是正式计算的流程。** 为了在普通电脑上几十分钟内跑完，案例在下面几处做了简化。正式计算
(以及论文中的 TAPC、NPB) 按教程 11 的完整流程：

| 项目 | 本案例 (演示) | 正式计算 |
|---|---|---|
| 跃迁速率 | `--rate marcus` | 有限温度 MLJ (film-kmc 默认的 `--rate mlj`) |
| 外重组能 λ_out | `--lam-out 0`，不跑 film-lambda | `film-lambda` 由 MD 帧计算，film-kmc 用 `--lambda-json` |
| 体相 MD | 250 个分子，约 1000 K/ns 降温，共约 1 ns | ≥ 400 个分子，100 K/ns 降温，300 K 生产 2 ns |
| 帧数 | 4 | 21 (最后 200 ps，每 10 ps 一帧) |
| MD 力场电荷 | Gasteiger (`ff-build` 默认) | ESP 电荷 (`ff-build --charges mCP/mCP_17_S0_chelpg.chg`，或 Sobtop + CHELPG) |
| 转移积分 | EHT，未校准 | 用 20 个 DFT 二聚体校准 (第 9 节第 1 条) |
| 构象无序 | 未加入 | `site-conf` 由 DFT 构象单点计算 (教程 11)；对柔性的三芳胺是主要的无序来源 |

所以本案例的数值只用来熟悉命令和检查程序，不应当作 mCP 的计算结果引用。

## 2 第 1 步：先检查结构

```
python -m mobility_tool --lang zh shape mol/mCP_handdrawn.pdb mol/mCP_S0.xyz --out shape.csv
python -m mobility_tool --lang zh geom-diff mol/mCP_S0.xyz mol/mCP_handdrawn.pdb --top 4
```

| | L1 / L2 / L3 (Å) | 咔唑–苯二面角 |
|---|---|---|
| 手绘结构 | 17.6 / 8.8 / 2.9 | 20° |
| 优化结构 | 16.5 / 7.2 / 6.2 | 46° (DFT 文献约 50–55°) |

手绘结构几乎是平的 (L3 只有 2.9 Å)，两种结构的 RMSD 为 1.08 Å，咔唑的 C–N 键短了约 0.06 Å。**直接拿手绘结构建力场或算
耦合，堆积和 J 都会错。**任何分子都应先做 S0 优化 (第 2 步的 01 作业)。

## 3 第 2 步：量子化学作业 (🔴，案例已附带结果)

```
python -m mobility_tool --lang zh batch1-gen mol/mCP_S0.xyz --name mCP --transport --outdir gaussian_jobs --newline lf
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
python -m mobility_tool --lang zh ff-build mol/mCP_S0.xyz --name mCP --out ff
python -m mobility_tool --lang zh bulk-setup --itp ff/mCP.itp --geom ff/mCP.gro --n 250 --T-melt 700 --melt-ps 150 --cool-ps 400 --prod-ps 200 --outdir bulk
python -m mobility_tool --lang zh bulk-run bulk --nt 4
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
python -m mobility_tool --lang zh film-couplings --gro md/mCP_bulk_frames.gro --species mCP=mCP --z-period box --frames 4 --orbitals 2 --out mcp_cpl
```

- `--z-period box`：MD 盒子三个方向都是周期的。
- `--orbitals 2`：mCP 有两个咔唑，HOMO / HOMO−1 只差约 0.1 eV，LUMO / LUMO+1 几乎简并 (EHT 中相差 2 meV)。只用一个轨道时
  J 取决于两个简并轨道怎样混合，没有确定意义 (程序会提示)。用 2 个轨道的 √(ΣJ²/n²)，结果与轨道混合无关。
- 柔性分子 (94% 的分子与参考结构 RMSD > 0.5 Å) 自动用 MD 坐标。

结果：4 帧 4601 个近邻对，每个分子 9.2 个近邻；空穴 rms J = 6.4 meV，|J| 中位数 2.4 meV；电子 rms J = 9.1 meV。
J 是 EHT 值，**没有用 DFT 校准** (见第 9 节)。

## 6 第 5 步：位点能与能量无序 (🟢，约 15 分钟)

```
python -m mobility_tool --lang zh site-disorder --gro md/mCP_bulk_frames.gro --species mCP=mCP --z-period box --frames 4 --jobs 4 --gas mCP:IP=6.60,EA=-0.44 --out mcp_sd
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
python -m mobility_tool --lang zh film-kmc --sites mcp_sd_sites.csv --pairs mcp_cpl_pairs.csv --lam 0.09 --rate marcus --carriers hole --temperatures 250 275 300 325 350 --out mcp_kmc
python -m mobility_tool --lang zh film-network --sites mcp_sd_sites.csv --pairs mcp_cpl_pairs.csv --lam 0.09 --lam-out 0 --rate marcus --carriers hole --out mcp_net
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
在 1e-4 附近来回波动。σ = 110 meV 时深陷阱位点很少，大网络里每次抽到的最深位点不同，所以结果波动大。案例取
**μ∞ ≈ 1e-4 cm²/Vs (误差约 2 倍)**。

## 8 第 7 步：与实验对比

```
python -m mobility_tool --lang zh case compare mcp --dir . --out mcp_results
python -m mobility_tool --lang zh bench-ref --dataset exp4 --detail
```

第二条列出实验值的测量方法与出处。

| 量 | Mobilis | 实验 | 比较 |
|---|---|---|---|
| 空穴迁移率 μh (300 K) | 8.8e-5 (μ∞)；2.3e-4 (250 分子盒子) | 5.0e-4 (TOF) | μ∞ 低约 6 倍；盒子值低约 2 倍 |
| 空穴能量无序 σh | 0.117 eV | 0.140 eV (TSL) | 小 23 meV |
| 薄膜电离能 IE (起始值) | 5.72 eV | 5.9 (UPS) / 5.98 (PESA) | 低 0.2 eV |

`case compare` 的输出就是这张表；实验值的方法、条件与出处用 `bench-ref --dataset exp4 --detail` 查看 (mCP 的 μh 来自
TOF，场强和温度未核实；σh 是文献表中的 TSL 值，没有原始出处，可信度都是 B 级)。

文献中同类模拟 (同一组 12 种主体材料，DFT 多极 + 极化) 给 mCP 的是 σh 127 meV、IE 6.14 eV、μh 2.4e-4，见
`bench-ref --dataset mondal2021`。

## 9 偏差从哪里来，怎样改进

按对结果的影响排序：

1. **转移积分没有校准**。EHT 和 DFT 之间有一个比例系数 k，μ ∝ k²；四种并苯晶体的基准是 k_h = 2.87，TAPC、NPB 的二聚体
   校准是 1.67、1.94。用
   `film-couplings ... --export-dimers calib --calib-pairs 20` 写出 20 个代表性二聚体的 Gaussian 输入，算完后
   `film-couplings ... --pairs mcp_cpl_pairs.csv --calibrate calib` 定 k。k 在 1.7–2.9 之间时，μ 会升高 3–8 倍。
   不要把这当成“补上差距”：TAPC 和 NPB 校准后迁移率都比实验高 (NPB 高约 40 倍)，缺的是构象无序 (第 3 条)。
   最终偏差要把第 1–3 条都做完再看。
2. **λ 只是估计**。用第 2 步的 Gaussian 作业得到真正的四点法 λ。λh 从 0.09 换到 0.15 eV，μ 降约 30%。
3. **σ 偏小 23 meV，且没有构象无序**。μ 对 σ 是指数敏感的 (σ 从 117 升到 140 meV，按 GDM 公式 μ 会再降一个数量级以上)。可能的原因：只有 4 帧、
   盒子只有 250 个分子、两个 N–C 软二面角用的是通用势垒 (用 `torsion-gen` / `torsion-fit` 拟合后重跑 MD)、没有极化率
   作业 (12) 而用了内置 Thole 值，以及没有构象项 (`site-conf`，教程 11)。第 1 条和这一条方向相反，要一起做才知道最终的
   偏差。
4. **速率与外重组能是简化的**。案例用 Marcus 速率、λ_out = 0；正式计算用有限温度 MLJ 和 `film-lambda` 算出的 λ_out
   (见第 1 节的表)。
5. **尺寸外推波动大**。更大的 MD 盒子 (≥ 1000 个分子) 和更多帧会让 μ∞ 更稳定。
6. **IE 低 0.2 eV**。主要来自 B3LYP 的气相 IP；用 `omega-gen --eps 3` 做 ω 调优，或加 `--r-dd 0` 算精确的绝对能级。

只用软件内的方法和单点 DFT，μ 与实验差 2–6 倍、σ 差 20%、IE 差 0.2 eV。这个“接近”部分来自简化之间的抵消，做完第 1–4 条后再与实验比较才有意义。

## 10 换成自己的分子

1. 把优化好的结构放在 `mol/`，第 2 步的 `--name` 改成自己的分子名，在 Gaussian 中算完后把输出放进同名文件夹。
2. 第 3 步 `ff-build --name`、`bulk-setup --n`；盒子至少 250 个分子，更大更好 (第 6 步的有限尺寸)。
3. 第 4–6 步只需改 `--species 名称=文件夹`；分子有两个或多个弱耦合的生色团时用 `--orbitals 2`。
4. `bench-ref --dataset exp4` 只收录 TAPC、NPB、CBP、mCP；其它分子把实测值写进一个 csv，用 `bench-ref --results` 对比。

## 检查点

| 步骤 | 应该看到 |
|---|---|
| `case open` | `mcp_case` 中有 `mol/`、`mCP/`、`md/`、`reference/` 和 `case.json` |
| `shape` | 手绘结构 L3 = 2.9 Å，优化结构 6.2 Å |
| `film-couplings` | 4601 个近邻对；空穴 rms J = 6.4 meV |
| `site-disorder` | σh 117 meV (静态 110，动态 47)；IE 起始值 5.72 eV |
| `film-kmc` / `film-network` | 300 K 面内 2.3e-4 cm²/Vs，有效占据位点数 3；μ∞ 8.8e-5 (1–4×，提示未收敛) |
| `case compare` | 三行对照：μh、σh、IE；实验值 5.0e-4 cm²/Vs、0.14 eV、5.9 eV |
