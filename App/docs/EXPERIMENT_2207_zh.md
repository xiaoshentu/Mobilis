# Mobilis 2.20.7 实验迁移率数据库与独立预测验证

这里处理非晶薄膜的 TOF 和 SCLC 迁移率。单个测量点占一行，温度或电场曲线也按点录入。输入单位可用 cm2/Vs、m2/Vs 或其上标形式。软件按 cm²/(V s) 归一。能量无序、Tg、光电子谱和其他观测量不适用本表。

## 图形界面

在“汇总与对比 → 实验数据库与独立验证”下依次打开三个窗口。也可按 Ctrl+K 搜索命令。使用演示时在导入和冻结两页分别点击“载入演示数据”并运行，验证页点击“使用本次生成的文件”再运行。按钮取本次程序会话最近生成的数据库与冻结文件，跨项目操作前请检查路径。

1. **实验迁移率导入与质检**　选择 measurements.csv。可以指定旧 mobility.sqlite，把新增行合并到新的快照。旧文件不变。修正已有记录时请从原始 CSV 重建，勿向旧库重复追加。
2. **冻结材料分组与预测**　选择 registry.csv、predictions.csv，填写模型版本。模型文件可选，提供后存储 SHA256。三种绝对容差在此预先确定。保留整个结果目录，其中包含 frozen.json、summary.json 和 manifest.json。
3. **留出验证与误差分析**　选取 frozen.json 和 mobility.sqlite。查看匹配数与误差，打开输出目录核对排除理由，检查 PNG、PDF 和 CSV。

双击 Examples/Experiment_Demo.bat 可执行合成演示。三个 CSV 模板位于 mobility_tool/cases/experiment，复制到项目目录后再修改。演示包含 1 个开发材料与 3 个留出材料。9 个预测点的材料等权 MAE 约为 0.104798 dex，9 个区间中有 6 个覆盖演示观测。合成数据只检测程序。

![合成例图](../examples/experiment/validation.png)

## 文献数据怎样进入数据库

请从原始论文和补充材料核对材料身份、载流子、成膜条件、厚度、温度、电场及测量定义。曲线可先数字化再导入 CSV。当前版本不会自动识别论文图片或核验 DOI 内容。每个文件用 UTF-8，保留模板的全部列，列序可变。未知数值字段留空，切勿用零表示未知。没有充分条件的记录会保留在库中供复核。

|字段|含义与约束|
|---|---|
|point_id|唯一测量点编号，冻结表与实测表用同一个编号|
|material_id|稳定材料编号，与登记表一致。跨文件统一别名和结构|
|carrier、method|hole 或 electron，TOF 或 SCLC。不同测量方法不配对|
|preparation|可复现的成膜条件代码。建议在项目字典中编码沉积、掺杂、方向、衬底和退火历史|
|temperature_K、field_V_cm、thickness_nm|温度 K、电场幅值 V/cm、膜厚 nm。0.1 MV/cm 应写 100000|
|mobility、unit|正的迁移率及其单位。预测和测量可使用不同单位|
|uncertainty|对称绝对误差，单位同 mobility。未报道时留空，勿将其当零误差|
|doi、location|原始来源及图表、页码或曲线位置。不同重复测量应有独立定位|
|extraction|reported 为直接报告，digitized 为曲线读数且须给出正的读图误差。synthetic 仅供演示，使用保留的 10.0000/ 前缀，不能与真实记录混用|

导入后 normalized.csv 的 qc 标记缺失条件。sources.csv 汇总文献，mobility.sqlite 的 measurements 表可只读检索。prediction_template.csv 只含条件可用的行，移除 DOI、位置和实验数值，所有点均不可用时不生成。项目负责人应先选定留出材料，仅把对应模板发给建模者，确保 point_id 不含实验答案。准备描述符或拟合时已经查阅过的材料均应登记为 development。

## 独立性与冻结

registry.csv 每行一个材料。material_id、name、structure_id 需分别唯一。采用统一标准结构标识，例如核对过的 InChIKey。scaffold 是项目统一分配的骨架编号，role 填 development 或 holdout。两组必须同时存在，禁止骨架交叉。程序以登记表为准，无法自动验证结构、分子别名或实际模型训练历史。开发集无需在预测表中出现。所有留出材料必须有预测。

predictions.csv 仅含前述条件列及 mobility、unit、low、high。预测上下限可以同时留空。如填写，应在模型说明中写明区间含义。封存时记录输入摘要、规范化预测、分组和容差。先由独立保管者留存冻结目录与摘要，再揭示实测值。文件摘要用于检出意外改动，不能证明研究人员此前未接触文献数据，也无法防止同时重写清单和预测。已见数据的历史复核应标注为回顾性验证。

## 匹配与解释

point_id 一一匹配，材料、载流子、协议、制膜方式逐项核对。温度、电场、厚度默认零容差。即使放宽电场容差，零场与非零场仍不配对。当前不自动插值或将 SCLC 换算为 TOF。协议代码应对应模拟的目标观测量。体相零场计算不能直接贴上器件测量标签。

- matched.csv 给出实验值、预测值、误差与来源。excluded.csv 列出计划内缺测或不合格的点。unused.csv 为计划外实验点。空表省略。只要有计划点被排除，manifest.json 的状态为 partial，误差仅覆盖已匹配子集。没有匹配时不生成评分与图。
- 对数误差为 log10(预测值/实验值)。先在每个材料内计算平均绝对误差、均方误差和有符号误差，再对材料等权平均，均方误差最终开方。by_material.csv 和 by_protocol.csv 提供材料和协议分解。混合协议总分需结合分组读。
- 至少 3 个已匹配材料时按材料重采样，给出宏平均 MAE 的 2.5% 和 97.5% 分位数。少量材料的区间仅作描述。它不包含实验误差传播。point_coverage 按有预测区间的点统计。图中横线为输入的实验绝对误差，下界不为正时略去，竖线为预测区间。
- 独立结论还需审计同一文献的复用、骨架依赖、取样偏差和遗漏记录。方法与制膜标签没有标准化时应先整理代码表。

## 命令行示例

    Tools\MobilisCLI.bat exp-db measurements.csv
    Tools\MobilisCLI.bat exp-freeze registry.csv predictions.csv --model-id model-v1
    Tools\MobilisCLI.bat exp-validate FREEZE_DIR/frozen.json DB_DIR/mobility.sqlite --draws 2000 --seed 42

将 FREEZE_DIR 与 DB_DIR 替换为相应命令打印的真实路径。默认存入 Test_Results 的独立归档。可用环境变量 MOBILIS_RESULTS 指向项目根目录。Check/Check_Experiment.bat 执行专项测试，Check/Check_Experiment_GUI.bat 在有图形桌面的环境验收三个窗口。
