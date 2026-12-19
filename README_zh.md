# Mobilis · 迁跃

[v2.17.2 全晶体输运网络自动审计](docs/AUDIT_2172_zh.md)

把 CIF 文件夹拖到 Audit_Network.bat，可生成可搜索的离线报告和逐键对照。

[v2.17.1 输运网络与晶胞不变性修复](docs/TRANSPORT_2171_zh.md)

修复 DNTT 自动选轴漏键。解压后可双击 Check_Transport.bat 离线自检。

[v2.17.0 多分子耦合与周期网络诊断](docs/NETWORK_217_zh.md)

在原诊断中自动检查多方向路径，可导出离线报告。新增已算 DFT 二聚体的几何匹配与替换对照。

[v2.16.1 模型选择对照与复核](docs/ROUTE_AUDIT_zh.md)

[v2.16.0 科学计算基准验证与不确定性量化指南](docs/RELEASE_2.16.0_zh.md)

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

> **Mobilis 2.0 (2026-12)**：非晶薄膜从分子到测量的全流程成为主线；迁移率在盒子太小时自动给出区间，构象项可在环境中计算。
> 见 [docs/Mobilis_2.0_更新说明.md](docs/Mobilis_2.0_更新说明.md)。

## 安装与启动

```bash
pip install mobilis-2.17.0-py3-none-any.whl   # 或在源码文件夹中 pip install . (pip install ".[fast]" 同时安装 numba)
conda env create -f environment.yml           # conda 环境；packaging/conda/meta.yaml 是 conda-build 配方
mobilis --version                             # 命令行 (等同 python -m mobility_tool)
mobilis-gui                                   # 图形界面 (等同 python run_gui.py；Windows 下也可双击 Mobilis.bat)
```

分步教程 (含演示文件) 见 [docs/tutorials](docs/tutorials/README.md)。

界面按计算流程组织：主窗口显示结构 (文件 → 打开结构)，模型在“构建”菜单中处理，计算从 **Gaussian → 运行 Gaussian…**、
**ADF → 运行 ADF…** 和“迁移率”菜单 (软件内计算) 开始，任务在“计算作业 → 任务管理器”中排队运行，结果在“分析”菜单中读取。
多步计算可用 **计算作业 → 新建流程…** (流程图) 串成一个任务：例如 优化 → 重组能 → 近邻二聚体 → 晶体转移积分 → 迁移率。

界面使用 Python 自带的 tkinter。Windows/macOS 官方 Python 已包含；Linux 需要 `sudo apt install python3-tk`。
直接读取 ADF 的二进制结果文件需要 PLAMS（用 AMS 自带的 `$AMSBIN/amspython run_gui.py` 启动即可，
或 `pip install plams`）。

## 从哪里开始

- **五分钟纯内置体验**：不装任何外部程序，五条命令走完“晶体 → 迁移率 → 激发态速率 → 器件出光”，见
  [docs/tutorials/README.md](docs/tutorials/README.md) 第 0 节。
- **按任务找教程**：

| 我想…… | 教程 |
|---|---|
| 算一个晶体的空穴 / 电子迁移率 | [02 晶体的电荷迁移率](docs/tutorials/02_晶体电荷迁移率.md) (EHT 耦合几秒钟；精确计算用 Gaussian / ADF 的二聚体) |
| 得到重组能、黄昆因子、量子隧穿速率 | [03 重组能与量子核隧穿](docs/tutorials/03_重组能与量子核隧穿.md) |
| 算 TADF 分子的 k_r、k_IC、k_ISC、k_RISC | [04 激发态速率与 TADF](docs/tutorials/04_激发态速率与TADF.md) → [07 MR-TADF 光物理全流程](docs/tutorials/07_MR-TADF光物理全流程.md) |
| 带 MD 动态无序的晶体迁移率 | [09 溶剂化晶体、GROMACS MD 与动态无序跳跃](docs/tutorials/09_溶剂化晶体MD与动态无序跳跃.md) |
| 预测 OLED 的 Θ、出光效率与 EQE | [10 水平偶极比 Θ、出光效率与 EQE](docs/tutorials/10_水平偶极比与EQE.md) |
| 算无定形薄膜的迁移率、TOF 与 SCLC | [11 无定形薄膜迁移率全流程](docs/tutorials/11_无定形薄膜迁移率全流程.md) (`film-workflow` 一键批处理) |

- **哪些命令不需要外部程序**：[命令依赖等级](docs/tutorials/命令依赖等级.md) (🟢 纯内置 / 🟡 免费程序 / 🔴 商业程序)。
- **全部命令与参数**：[docs/COMMANDS_zh.md](docs/COMMANDS_zh.md) (程序自动生成)、[docs/USER_MANUAL.md](docs/USER_MANUAL.md)，或 `python -m mobility_tool <命令> -h`
  (中文输出加 `--lang zh`)。
- **版本更新记录**：[CHANGELOG_zh.md](CHANGELOG_zh.md) (完整，中文)；英文摘要见 [CHANGELOG.md](CHANGELOG.md)。

## 结果可信吗：基准与验证

主要方法都与精确解、DFT 或实验对照过，汇总在 [docs/tutorials/基准与验证.md](docs/tutorials/基准与验证.md)。几个代表性的数字：

| 检验 | 结果 |
|---|---|
| KMC 与 12 个精确解 (`kmc-validate`) | 全部在 3 倍统计误差内 (平均偏差约 2–3%) |
| 内置 EHT 耦合与 B3LYP 二聚体投影 (4 种并苯类晶体、26 组二聚体) | 乘比例因子后空穴 r = 0.99、电子 r = 0.89 |
| EHT 比例因子 (v2.14.1，19 个晶体：45 个校准二聚体 + 上述 26 组) | 空穴 2.27、电子 2.67；J_DFT 绝对值 ≥ 20 meV 时按晶体留一的误差倍数空穴 2.1、电子 2.2 |
| 并五苯 Δ-学习耦合曲面 (400 个 MD 快照的直接 ADF 计算作检验集) | 每个近邻对 16 个 DFT 点即可使耦合 RMSE < 1 meV，12 个点使 TLT 迁移率误差 < 5%；自动收敛时 σ_V 误差 ≤ 1.3% |
| TVCF 激发态速率与精确的振动态求和 | 偏差 1e-13 至 3e-5 (含频率变化、Duschinsky 转动、HT) |

`python examples/test_run/run_test.py` 在约 40 s 内重现程序论文的表 2 与图 3–7，并逐项与 `expected_output/` 比较。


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
  （λ1 用中性态模式，λ2 用离子态模式），给出 λ_i、黄昆因子 S_i、Duschinsky 矩阵、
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

# 论文式角分辨迁移率（CSV: name,d,theta,Ve,Vh 为二维；name,x,y,z,Ve,Vh,count 为三维；V 为 eV）
python -m mobility_tool mobility --table examples/Ir-BB_table3.csv --lam-e 0.130 --lam-h 0.225 --temp 300 --plot fig6.png

# 激发态 / RMSD / 轨道组成 / 本机运行高斯
python -m mobility_tool excited-gen IrBB.xyz -o exc --basis "6-311G(d,p)" --sp-basis def2-TZVP --solvent dichloromethane
python -m mobility_tool excited-read exc IrBB
python -m mobility_tool rmsd S0.log T1.log
python -m mobility_tool orbcomp IrBB_neutral.fchk --method mulliken
python -m mobility_tool run exc --gaussian C:\G16W

# 软件内 EHT / 三种方法对比 / 晶体近邻图 KMC / 应变扫描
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
