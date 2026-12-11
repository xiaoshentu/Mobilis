# 04 激发态速率与 TADF

> **前置**：教程 01。**外部程序**：用 `examples/tvcf_demo` 时第 2–4 步全部 🟢，不需要任何外部程序；真实分子需要 Gaussian 的 fchk (🔴)，
> SOC 与 NAC 可来自 ORCA / PySOC (🟡) 或 Gaussian (🔴)。
> **产出给后续教程**：`tadf.json` → 教程 10 的 `outcouple --tadf` 与 `rolloff --tadf`。真实 MR-TADF 分子的完整流程 (PySOC 表格、
> HT、自旋–振动耦合、高精度 ΔE_ST、T2/T3) 见教程 07。路径与编码的注意事项见教程 01 第 6 节。

热振动关联函数 (TVCF) 方法在谐振近似下计算激发态衰减速率，包括频率变化与 Duschinsky 转动：

| 过程 | 需要的耦合 | 命令选项 |
|---|---|---|
| 辐射 k_r 与发射光谱 | 跃迁偶极 (或振子强度)，可加 Herzberg–Teller 导数 | `--mu` / `--fosc`，`--ht-dipole` |
| 内转换 k_IC | S1–S0 非绝热耦合矢量 | `--nac` |
| 系间窜越 k_ISC / 反系间窜越 k_RISC | 旋轨耦合 (可加振动导数) | `--soc`，`--ht-soc` |

## 1. 准备 Gaussian 计算

每个态做 opt + freq，并保存 fchk：

```
# S0:  #p B3LYP/6-31G(d) opt freq
# S1:  #p B3LYP/6-31G(d) TD(nstates=5,root=1) opt freq
# T1:  #p B3LYP/6-31G(d) opt freq   (多重度 3，或 TD(triplets,root=1))
formchk S0.chk S0.fchk
```

振子强度取 S1 优化结构上的 TD 输出；S1–T1 旋轨耦合可用 ORCA (`%tddft dosoc true end`) 或 PySOC 计算；
非绝热耦合可用 ORCA (`%tddft nacme true end`) 或 Gaussian 16 的 `TD(NAC)`，每个原子一行 x y z (bohr⁻¹)。
fchk 中的总能量给出绝热能隙，也可以用 `--de` 指定。

## 演示文件覆盖到哪一步

`tvcf_demo` 中有 S0、S1、T1 三个态的 freq fchk 和一个 S1–S0 非绝热耦合文件 (苯的**模型力场**与随机数，不是量子化学结果)，
覆盖本教程第 2、3、4 步的全部命令；第 1 步 (准备 Gaussian 计算) 只对真实分子才需要。演示中 SOC 与振子强度用命令行给的数值
(`--soc 0.8`、`--fosc`)。PySOC 表格 (`--soc-file`)、高精度能量 (`--energies`) 与 Herzberg–Teller 导数 (`ht-gen` / `ht-read`)
不在演示范围内，它们在教程 07 中用真实计算的文件。

## 2. 单个过程：S1 → S0 的辐射与内转换

演示文件 (见 `tvcf_demo/README.md`) 可以直接运行：

```
python -m mobility_tool tvcf --initial tvcf_demo/s1.fchk --final tvcf_demo/s0.fchk --fosc 0.05 --nac tvcf_demo/nac.txt --temps 77,300 --out bz
```

输出每个温度的 k_r、发射峰与 k_IC，`bz_rates.csv` 与 `bz_spectrum.csv` (可直接用 Origin 作图)。

## 3. 单个过程：系间窜越

```
python -m mobility_tool tvcf --initial tvcf_demo/s1.fchk --final tvcf_demo/t1.fchk --soc 0.8 --temps 300
python -m mobility_tool tvcf --initial tvcf_demo/t1.fchk --final tvcf_demo/s1.fchk --soc 0.8 --triplet-initial --temps 300
```

第二条是反系间窜越 (T1 → S1，能隙为负，对三个子能级平均)。

## 4. 完整的 S1 / T1 动力学

```
python -m mobility_tool tadf --s0 tvcf_demo/s0.fchk --s1 tvcf_demo/s1.fchk --t1 tvcf_demo/t1.fchk --fosc 0.02 --soc 0.8 --soc-t1s0 0.3 --temps 300 --out tadf.json
```

一次算出 k_r、k_IC、k_ISC、k_RISC、T1 的非辐射衰减，再求解 S1/T1 速率方程，给出瞬时与延迟荧光寿命以及量子产率。

## 5. 注意

- 低于约 50 cm⁻¹ 的大振幅模式不满足谐振近似，可用 `--floor-cm 50` 把它们抬高。
- `--damping-fs` 控制展宽 (默认 500 fs，σ ≈ 2 meV)；大分子的结果对它不敏感，小分子的内转换速率可能敏感。
- 方法与验证：`tests/test_v52.py` 把 FC、HT 与促进模式的结果与精确的态求和对比 (含频率变化与 Duschinsky 转动)，
  并检验正反速率的细致平衡。

## 检查点

用演示文件在 Mobilis 1.68.0 上实测 (TVCF 是确定性计算，数字应相同)。这些数字只说明程序工作正常，没有物理意义。

| 命令 | 关键输出 |
|---|---|
| 第 2 步 `tvcf` S1 → S0 | 30 个振动模式，ΔE (绝热) = 3.0000 eV；77 K：k_r = 1.668e+07 s⁻¹，发射峰 434 nm，k_IC = 4.202e+03 s⁻¹；300 K：k_r = 1.660e+07 s⁻¹，发射峰 435 nm，k_IC = 1.725e+03 s⁻¹ |
| 第 3 步 ISC (S1 → T1) | ΔE = 0.1500 eV，300 K：k_ISC = 4.429e+06 s⁻¹ |
| 第 3 步 RISC (T1 → S1) | ΔE = −0.1500 eV，300 K：速率 7.828e+04 s⁻¹ (输出中仍标为 k_ISC，方向是 T1 → S1) |
| 第 4 步 `tadf` | ΔE_ST = 150 meV；k_r = 6.64e+06、k_ISC = 4.43e+06、k_RISC = 7.83e+04 s⁻¹；τ_瞬时 = 90.1 ns，τ_延迟 = 21.4 μs，PLQY = 1.000 (瞬时 0.600，延迟 0.400) |

自查：k_r 与振子强度成正比，第 4 步 (`--fosc 0.02`) 的 k_r 应是第 2 步 (`--fosc 0.05`) 的 0.4 倍 (6.64e6 / 1.66e7 = 0.40)；
k_ISC、k_RISC 与 SOC 的平方成正比，把 `--soc` 加倍时两者都应变为 4 倍。真实分子的结果应落在实验常见的范围：MR-TADF 的
k_r 约 10⁷–10⁸ s⁻¹，k_RISC 约 10³–10⁶ s⁻¹；偏离几个数量级时先查 ΔE_ST (教程 07 第 5 步)。
