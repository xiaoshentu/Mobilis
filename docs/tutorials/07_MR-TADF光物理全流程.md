# 07 MR-TADF 光物理全流程 (Gaussian，Windows)

> **前置**：教程 04 (TVCF 的输入与输出含义)。**外部程序**：Gaussian 🔴、PySOC 🟡；第 5 步 ORCA STEOM-DLPNO-CCSD 🟡 (可选)。
> **产出给后续教程**：`tadf.json` → 教程 10 `outcouple --tadf`、`rolloff`；`energies.json`、`soc_S1geom.csv` → 教程 08 `optoel`。
> 本教程按 Windows 写 (`run_ht.bat` 等)；Linux / macOS 与路径、编码的注意事项见教程 01 第 6 节。

本教程从 Gaussian 输出开始，依次得到发射光谱与 FWHM、k_r、k_IC、k_ISC、k_RISC (含 T2/T3 与 Herzberg–Teller)，
并按实验的提取方法给出可以与文献直接比较的 k_RISC。

## 1. 第一批 Gaussian 计算

每个分子 S0、S1、T1 的 opt + freq (例如 B3LYP-D3(BJ)/6-31G(d))，算完 `formchk` 得到 fchk。
S1 的 TD 频率作业默认同时计算 S0–S1 非绝热耦合 (NAC)，k_IC 直接从这个输出读取。

## 2. SOC (PySOC)

在 S1 结构上做一次垂直激发并保留 rwf：

```
%oldchk=S1.chk
%chk=S1geom_soc.chk
%rwf=S1geom_soc.rwf
#p td(50-50,nstates=10) b3lyp/6-31g(d) em=gd3bj 6d 10f gfinput geom=check guess=read
```

然后 `pysoc S1geom_soc.log -c > soc_S1geom.csv`。T2、T3 的垂直能量也在这个输出中；
绝热能量可取 E(T1, 绝热) + [E(Tn) − E(T1)] (T1 结构上的垂直差)。

## 3. 光谱与 FWHM

```
python -m mobility_tool spectrum --s0 S0.fchk --s1 S1.fchk --t1 T1.fchk --exp-fl PL.txt --temps 300 --out em
```

输出吸收、荧光、磷光的峰位与 FWHM (nm、meV)、Stokes 位移，与实验 PL 的峰位差、FWHM 差和形状重叠，
以及 `em_300K.png` (叠图)。溶液或薄膜中的非均匀展宽用 `--broaden 30` (FWHM / meV) 加入；
`--shift` 把计算谱平移到实验峰位后比较形状。

## 4. Herzberg–Teller 导数 (可选，ISC 往往由它决定)

```
python -m mobility_tool ht-gen --fchk S1.fchk --kind soc --top 40 --out ht_soc
```

`ht_soc` 中有 81 个 Gaussian 输入 (参考结构 + 40 个模 × ±δ) 和 `run_ht.bat`。修改 bat 开头的 G16DIR 后双击运行；
每个作业算完后脚本调用 PySOC 写出 `作业名_soc.csv` 并删除 rwf。全部算完后：

```
python -m mobility_tool ht-read ht_soc --pair S1,T1
```

得到 `ht_soc/ht_soc.csv`，并列出贡献最大的促进模。跃迁偶极的 HT 导数同理 (`--kind dipole`，一般只对弱发射重要)。

## 5. 高精度能量 (ΔE_ST)

TD-DFT 的 ΔE_ST 对 MR-TADF 常偏大 0.1–0.5 eV，k_RISC 对它是指数依赖。在 S0 (或 S1) 结构上各做一次 Gaussian TD (50-50)
和 ORCA STEOM-DLPNO-CCSD：

```
python -m mobility_tool hl-gen --geom S0.fchk --out S0_steom.inp
python -m mobility_tool hl-energies --dft-vert S0_td.out --hl-vert S0_steom.out --s0 S0.fchk --s1 S1.fchk --t1 T1.fchk --out energies.json
```

`energies.json` 中是校正后的 S1、T1、T2、T3 绝热能量，下一步用 `--energies energies.json` 读入。其他程序 (如 Turbomole
SCS-CC2) 的结果可以写成表格 `S1 2.84` / `T1 2.70` 作为 `--hl-vert`。

## 6. 自旋–振动耦合 (经 T2)

第 4 步的 SOC 作业同时给出各位移结构上的 T1、T2 能量。`ht-read` 由它们求 T1–T2 的线性振动耦合 λ_k，并写出
`ht_soc/ht_sv.csv` (二阶耦合 V(S1,T2) λ_k / ΔE)；`tadf --ht-sv ht_soc/ht_sv.csv` 把它加到 S1–T1 耦合中。
它与直接耦合的相对符号不能由能量确定，程序用多组随机符号给出平均值与范围。

## 7. 速率与动力学

```
python -m mobility_tool tadf --s0 S0.fchk --s1 S1.fchk --t1 T1.fchk --fosc 0.64 --soc-file soc_S1geom.csv --nac S1.out --energies energies.json --ht-soc ht_soc/ht_soc.csv --ht-sv ht_soc/ht_sv.csv --unc-gap 0.05 --unc-soc 0.3 --unc-ktt 1e10,1e12 --temps 300 --out tadf.json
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
python -m mobility_tool modes --initial S1.fchk --final S0.fchk --nac S1.out
```

列出大振幅低频模 (外围苯基、均三甲苯基的扭转)、逐一去掉每个候选模后的 k_IC，以及按内坐标计算的 λ。
k_IC 主要来自这类模时，用 `tadf --curvilinear` (内坐标位移) 或 `--freeze-below 100` (固态中受阻) 比较，
最可靠的做法是第 9 步的晶体环境计算。

## 9. 晶体环境

```
python -m mobility_tool oniom-gen --cif crystal.cif --charges S0_resp.chg --out oniom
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
