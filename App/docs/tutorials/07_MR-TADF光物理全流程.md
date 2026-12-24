# 07 MR-TADF 光物理全流程 (Gaussian，Windows)

> **前置**：教程 04 (TVCF 的输入与输出含义)。**外部程序**：Gaussian 🔴；第 5 步 ORCA STEOM-DLPNO-CCSD 🟡 (可选)。
> **产出给后续教程**：`tadf.json` → 教程 10 `outcouple --tadf`、`rolloff`；`energies.json`、`soc_S1geom.csv` → 教程 08 `optoel`。
> 本教程按 Windows 写 (`run_ht.bat` 等)；计算文件夹用英文、无空格的路径。

本教程从 Gaussian 输出开始，依次得到发射光谱与 FWHM、k_r、k_IC、k_ISC、k_RISC (含 T2/T3 与 Herzberg–Teller)，
并按实验的提取方法给出可以与文献直接比较的 k_RISC。

## 1. 第一批 Gaussian 计算

每个分子 S0、S1、T1 的 opt + freq (例如 B3LYP-D3(BJ)/6-31G(d))，算完 `formchk` 得到 fchk。
S1 的 TD 频率作业默认同时计算 S0–S1 非绝热耦合 (NAC)，k_IC 直接从这个输出读取。

## 2. SOC

最简单的是用 ORCA：在 S1 结构上做 TDA 单点，`%tddft` 中写 `dosoc true`，然后

```
..\..\Tools\MobilisCLI.bat orca-soc S1geom_soc.out --out soc_S1geom.csv
```

T2、T3 的垂直能量也在这个输出中；绝热能量可取 E(T1, 绝热) + [E(Tn) − E(T1)] (T1 结构上的垂直差)。用 Gaussian 时，在 S1 结构上
做一次垂直激发并保留 rwf，再用读取 rwf 的 SOC 程序写出同样的表格：

```
%oldchk=S1.chk
%chk=S1geom_soc.chk
%rwf=S1geom_soc.rwf
#p td(50-50,nstates=10) b3lyp/6-31g(d) em=gd3bj 6d 10f gfinput geom=check guess=read
```

## 3. 光谱与 FWHM

```
..\..\Tools\MobilisCLI.bat spectrum --s0 S0.fchk --s1 S1.fchk --t1 T1.fchk --exp-fl PL.txt --temps 300 --out em
```

输出吸收、荧光、磷光的峰位与 FWHM (nm、meV)、Stokes 位移，与实验 PL 的峰位差、FWHM 差和形状重叠，
以及 `em_300K.png` (叠图)。溶液或薄膜中的非均匀展宽用 `--broaden 30` (FWHM / meV) 加入；
`--shift` 把计算谱平移到实验峰位后比较形状。

## 4. Herzberg–Teller 导数 (可选，ISC 往往由它决定)

```
..\..\Tools\MobilisCLI.bat ht-gen --fchk S1.fchk --kind soc --top 40 --out ht_soc
```

`ht_soc` 中有 81 个输入 (参考结构 + 40 个模 × ±δ) 和运行脚本。修改脚本开头的程序路径后运行，全部算完后：

```
..\..\Tools\MobilisCLI.bat ht-read ht_soc --pair S1,T1
```

得到 `ht_soc/ht_soc.csv`，并列出贡献最大的促进模。跃迁偶极的 HT 导数同理 (`--kind dipole`，一般只对弱发射重要)。

## 5. 高精度能量 (ΔE_ST)

TD-DFT 的 ΔE_ST 对 MR-TADF 常偏大 0.1–0.5 eV，k_RISC 对它是指数依赖。在 S0 (或 S1) 结构上各做一次 Gaussian TD (50-50)
和 ORCA STEOM-DLPNO-CCSD：

```
..\..\Tools\MobilisCLI.bat hl-gen --geom S0.fchk --out S0_steom.inp
..\..\Tools\MobilisCLI.bat hl-energies --dft-vert S0_td.out --hl-vert S0_steom.out --s0 S0.fchk --s1 S1.fchk --t1 T1.fchk --out energies.json
```

`energies.json` 中是校正后的 S1、T1、T2、T3 绝热能量，第 7 步用 `--energies energies.json` 读入。其他方法的结果可以写成表格
(每行 `S1 2.84`、`T1 2.70`) 作为 `--hl-vert`。

## 6. 自旋–振动耦合 (经 T2)

第 4 步的 SOC 作业同时给出各位移结构上的 T1、T2 能量。`ht-read` 由它们求 T1–T2 的线性振动耦合 λ_k，并写出
`ht_soc/ht_sv.csv` (二阶耦合 V(S1,T2) λ_k / ΔE)；`tadf --ht-sv ht_soc/ht_sv.csv` 把它加到 S1–T1 耦合中。
只用能量时，它与直接耦合的相对符号不能确定，程序用多组随机符号给出平均值与范围。

**确定符号 (v2.11)**：生成作业时加 `--overlap` (Gaussian 额外写 fchk；ORCA 用 `--program orca`，写 TDA + DOSOC 输入并在脚本中
转出 Molden 文件)，读取时加 `--overlap`：

```
..\..\Tools\MobilisCLI.bat ht-gen --fchk S1.fchk --kind soc --top 40 --program orca --overlap --out ht_soc
..\..\Tools\MobilisCLI.bat ht-read ht_soc --pair S1,T1 --overlap
```

程序把每个位移结构的 T1、T2 波函数与参考结构做行列式重叠，得到带符号的 λ_k；ORCA 给出 SOC 的复数分量时，还把二阶耦合分成
与 ⟨S1|H_SO|T1⟩ 平行 (与直接耦合干涉) 和垂直 (只相加) 两部分。`ht_sv.csv` 第一行标有 `signs=fixed`，`tadf` 读到后给出确定的
k_ISC、k_RISC，而不是范围。只有 SOC 模长时 (`coherence=unknown`)，各模之间的相对符号已确定，只剩一个整体符号，程序给出两种
情况。

## 6b. ORCA 双杂化能量、倒置能隙与跨构型态匹配 (v2.11)

- `orca-read 输出.out --out energies.json`：检查 ORCA 输出 (TDA 激发态、双杂化 TDA 加 (D) 校正后的能量、基态总能量、SOC、
  .hess 的虚频与零点能)，并把竖直激发能写成 energies.json。
- `dh-energies --at-s0 S0_sp.out --at-s1 S1_sp.out --at-t1 T1_sp.out --out energies.json`：绝热能量按定义 B 组合：
  E_X = min over S1/T1 结构 [E0(g) − E0(S0)] + ω_X(g)，并列出三个结构上的对照值；`--zpe-s0/--zpe-s1/--zpe-t1` (fchk 或 .hess)
  另外给出 E00。tadf 用电子绝热能量 (默认)，因为速率计算本身已包含零点能。
- `orca-soc 输出.out`：DOSOC 结果 → `--soc-file` 表 (各分量平方和开根号，同时保留复数分量)。
- `state-match --a-wfn S0.molden --a-states S0.out --b-wfn T1.molden --b-states T1.out`：不同结构上的激发态按波函数重叠
  一一对应 (也可用跃迁密度或 NTO)，发现态的顺序交换；结果可给 `orca-soc --map`，把 SOC 表的态标签换成参考结构的标签。
- ΔE_ST < 0 (倒置能隙) 时，`tadf` 的 RISC 取自关联函数 (放热)，ISC 按细致平衡 (吸热)；三重态按能量从低到高排序；
  同时输出“倒置能隙下的延迟荧光”诊断：平衡常数、光激发与电激发下的发光产率、三重态收集效率、S1/T1 预平衡与 Marcus 活化能。
  `--balance on` 在正常能隙时也用细致平衡给出吸热方向。

## 7. 速率与动力学

```
..\..\Tools\MobilisCLI.bat tadf --s0 S0.fchk --s1 S1.fchk --t1 T1.fchk --fosc 0.64 --soc-file soc_S1geom.csv --nac S1.out --energies energies.json --ht-soc ht_soc/ht_soc.csv --ht-sv ht_soc/ht_sv.csv --unc-gap 0.05 --unc-soc 0.3 --unc-ktt 1e10,1e12 --temps 300 --out tadf.json
```

输出：

* 各通道速率：k_r、k_IC、S1→Tn 的 k_ISC、Tn→S1 的 k_RISC (FC 与 HT 两种结果)；
* 多态动力学：瞬时 / 延迟寿命、量子产率、各三重态在 RISC 通量中的份额、三重态预平衡的 k_RISC；
* 按实验方法 (τ、Φ 两态模型) 提取的 k_r、k_ISC、k_RISC：这是文献报道的 k_RISC 的定义，
  与实验比较时用这一行。

三重态之间的内转换速率 `--k-tt` 默认 10¹¹ s⁻¹；输出对它不敏感时 (T2 份额不随它变化)，结论是稳健的。
`--unc-*` 给出 ΔE_ST、SOC、Tn − T1 与 k_TT 的不确定度传播到 k_RISC、τ_延迟、PLQY 的中位数与 68% / 95% 区间。

## 8. 低频模的检查

```
..\..\Tools\MobilisCLI.bat modes --initial S1.fchk --final S0.fchk --nac S1.out
```

列出大振幅低频模 (外围苯基、均三甲苯基的扭转)、逐一去掉每个候选模后的 k_IC，以及按内坐标计算的 λ。
k_IC 主要来自这类模时，用 `tadf --curvilinear` (内坐标位移) 或 `--freeze-below 100` (固态中受阻) 比较，
最可靠的做法是第 9 步的晶体环境计算。

## 9. 晶体环境

```
..\..\Tools\MobilisCLI.bat oniom-gen --cif crystal.cif --charges S0_resp.chg --out oniom
```

对 `oniom` 中的 S0/S1/T1 输入做 opt + freq，然后 `tadf` / `spectrum` 加 `--qm-atoms N` (N 为输出给出的 QM 原子数)，
得到晶体中的速率与光谱。聚集与掺杂浓度对光谱的影响见教程 08。

## 10. 计算量

TVCF 的耗时随模数增长：150 个模约 10 s、300 个模约 30 s、480 个模约 2 min (2 核) 每个关联函数，内存约 0.5 GB。
`tadf` 带 T2、T3 与 HT 时约需 6–8 个关联函数。

## 检查点

这一篇没有演示文件。下面几条可以判断一个分子的结果是否可信：

| 检查 | 正常情况 | 异常时先查 |
|---|---|---|
| 第 3 步光谱 | 计算峰位与实验 PL 相差 ≲ 0.2 eV；FWHM 在加 `--broaden` 后接近实验 | 峰位偏差大：泛函的 S1 能量；FWHM 过宽：低频模 (第 8 步) |
| 第 7 步 k_r | 与 τ、Φ 两态模型提取的实验 k_r 相差在 2–3 倍以内 | 振子强度 (`--fosc` 取 S1 结构上的值) |
| 第 7 步 k_RISC 的 FC 与 HT 两种结果 | HT 结果 ≥ FC 结果；两者相差很大时 HT 是主导通道 | 第 4 步的 HT 作业是否全部完成 |
| `--k-tt` 敏感性 | T2 份额不随 k_TT 变化 (结论稳健) | T2 份额随 k_TT 变化：k_RISC 取决于三重态之间的弛豫，报告时给出范围 |
| `--unc-*` 区间 | 实验 k_RISC 落在 95% 区间内 | ΔE_ST (第 5 步)；k_RISC 对 ΔE_ST 指数依赖，0.05 eV 的误差约等于 7 倍的速率 |
| 第 8 步 `modes` | 去掉单个低频模后 k_IC 变化不大 | k_IC 由一两个扭转模决定：用 `--freeze-below 100` 或第 9 步的晶体环境 |

与实验比较时用“按实验方法提取的 k_r、k_ISC、k_RISC”一行；多个分子时更看重秩相关 (教程 09 第 4 步的 `series`)。

## 系列论文：多泛函对照与复现图（2.25）

适用于同一系列多个分子、两种以上双杂化泛函的比较。每一步都会写 `_run.json`，记录命令、参数和输入校验值。

1. **提交前检查**　`dh-check ORCA输入文件夹 --scratch 临时盘 --ref-output 本机已完成的输出`。先改掉标为“错误”的项。
2. **整理 ORCA 输出**　每个分子、每种泛函准备 S0、S1、T1 三个构型的单点，命名为 `分子_S0geom_方法.out` 等，SOC 输出命名为 `分子_S1geom_soc.out`，放进一个文件夹。
3. **生成清单**　`dh-energies --methods 文件夹 --out cmp.json` 写出 `cmp_table.csv`。在表中补实验值：`dest_exp`（eV）、`k_exp`（s⁻¹）和 `series`。
4. **对照**　`dh-energies --methods cmp_table.csv --figure --out cmp.json`。得到 ΔE_ST 计算–实验图 `cmp_gap.png`、能级图 `cmp_levels.png`（表中第一种方法为实线，第二种为虚线）和 `cmp.md` 中的误差表。先看“倒置能隙的可靠性”一节：只在部分泛函下倒置时，不能写成该分子具有倒置能隙。
5. **倒置来源**　`dh-decomp cmp_table.csv --geometry S1 --out dd`。看 S1 与 T1 的差值落在哪一项。
6. **排序**　`risc-rank --methods cmp.json --series A --shift 0 0.3 0.05 --noise 0.02 --figure --exclude 分子=原因 --out rank`。`--noise` 可取第 4 步中两种泛函差值的标准差。只有 3 个分子时，完全随机也有 1/6 的概率得到 ρ = 1，应在正文写明分子数。
7. **两个三重态极小点**　`triplet-minima --mol 名称 UKS优化 TD优化 UKS构型单点 TD构型单点`。两种优化的总能量属于不同方法，不能直接相减。
8. **其余图**　`spin-frag 阴离子=文件 阳离子=文件`；`carrier-fig 表.csv --template` 生成空表，填好后去掉 `--template` 再运行；`eqe-series *_outcouple.json --waterfall`；`state-track 优化输出 --color-overlap`。

常见问题：

| 现象 | 处理 |
|---|---|
| 归属标为“不确定” | H→L 成分分散在两个三重态或权重低于 30%。同时报告两套能量，并用 `--wfn-s1`、`--wfn-t1` 做波函数重叠核对（单分子模式） |
| 按 ΔE_ST 的 ρ 在平移扫描中不变 | 必然如此，不能作为稳健性的证据。看 k_RISC 的 ρ 和随机误差一列 |
| SOC 对应提示重叠低 | SOC 计算所用泛函的三重态与双杂化的不同，该通道占比只能作参考 |
