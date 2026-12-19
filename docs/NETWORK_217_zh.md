# Mobilis 2.17.0 多分子耦合与周期网络

## 单晶诊断

在“基准/诊断”中打开“诊断传输机制”，选择 CIF，填写空穴和电子重组能（eV），运行后点“导出网络报告”。旧 JSON 可以查看原来的诊断，若缺少周期边需重新运行。Windows 仍从 Mobilis.bat 启动。命令行示例在源码目录执行。

```
python -m mobility_tool diagnose tests/data/naphthalene_benchmark.cif --lam-h 0.185 --lam-e 0.259 --no-phonons --uq --json nap.json --qc-out nap
```

输出的 carriers 下每个载流子新增 collective。periodic_edges 记录全部有向路径，按源位点、目标位点、笛卡尔向量、晶胞平移、二聚体组排列。位点从 0 编号。网络复核不改变 regime 或迁移率。若启用声子，原有动态无序结果单独显示。

## 批处理与复核

```
python -m mobility_tool.network_review examples/network_panel.csv structure report --table calib_results_upload/dft_J_table.csv
python tools/c8_reference_check.py > sensitivity.csv
```

第一条需要作者原有 structure 和 calib_results_upload 两个目录。也可用自己的 CSV，列名 name,carrier,lam，name 对应同名 CIF，carrier 为 hole 或 electron。批处理只保留指定载流子，使用默认 EHT、主构象、300 K 和 4 Å，不运行声子。可用 --temp 和 --cutoff 调整。第二条仅用源码自带的表 S6 舍入数据。输出文件如已存在会被替换，请选择新的前缀。

--table 可省略。指定时表头为 name,xyz,n_a,J_hole,J_electron，XYZ 位于表所在目录或其子目录，坐标为 Å，片段 A 的 n_a 个原子在前，耦合单位 meV。按片段元素组成及排序后的跨片段距离匹配，最大绝对偏差需小于 0.03 Å，不接受歧义和重复。仍需作者确保所用轨道、载流子和方法一致。替换组使用 DFT 绝对值，未替换组沿用 EHT。报告保存每组替换值、文件摘要、阈值与位点明细。此功能不启动 Gaussian 或 ADF。

## 指标与局限

对每个中心分子独立统计所有出边，每个实际邻居只计一次。Jrss = √ΣJ²，有效邻居数 N = (ΣJ²)²/ΣJ⁴。方向矩阵为 ΣJ² uuᵀ/ΣJ²，u 为各路径的单位向量。其归一化特征值按降序排列。周期维数是连通分量中闭合路径的净晶胞平移所张成空间的秩。有限簇可以有不同方向的局部接触，但周期维数为 0。

按全晶胞 Jmax 的 35%、50%、70% 分别筛选强边。主筛选使用 50%，要求同一位点所属分量周期维数至少为 2，第二方向份额至少为 10%。在 2Jmax/λ < 0.6 时，若此位点 Jrss > 2kBT，记录网络提示。若同时满足 Jmax > 2kBT，优先显示 K 并保留网络标志。Jrss 与 λ 均换算为 meV。所有新增阈值为探索性筛查设置，未拟合实验迁移率。

启用 --uq 时，同一抽样中所有路径共用原 EHT 最大耦合的对数缩放误差，λ 独立抽样。默认 20000 次，种子 0。报告的是触发规则的比例，无路径间独立误差、轨道相位、退相干或完整动态无序建模。Jrss 不是带宽、离域长度或输运机制的测量值。部分替换后不沿用纯 EHT 误差模型。

单晶案例应核查阈值敏感性、次强路径、晶型、温度和器件测量条件。15 个示例结构与校准集重叠，不能用其变化率宣称预测精度提高。
