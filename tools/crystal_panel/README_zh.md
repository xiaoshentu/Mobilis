# 10 套晶体结构的双程序转移积分测试

本包来自原软件 CIF。structures.csv 记录文件名及 SHA-256，原始数据的引用信息请保留。jobs.csv 记录 71 组任务及本地 EHT 对照。按第一个参考分子的最短原子距离 ≤4 Å 分组，按质心距离排序。各组代表几何用于程序交叉检查，不保证覆盖全部非等价分子。室温与 90 K 标签指并五苯的结构来源，未做温度动力学模拟。

## 首轮试算

Linux 服务器解压后进入本目录。在有相应授权的计算节点分别加载 Gaussian 16 和 AMS/ADF 环境。两个命令可在独立的节点执行。保证工作目录共享，或合并两边相同任务号下的程序子目录。

```bash
bash run.sh gaussian 1
bash run.sh adf 1
python collect.py
```

- Gaussian 需要 g16 和 formchk 在 PATH 中。单个任务依次执行 A、B、AB 三个单点，B3LYP/6-31G(d)，每步 8 线程、8 GB Gaussian 内存，调度器请额外预留开销。
- ADF 使用 AMS 风格，需要 AMSBIN 下的 ams 和 dmpkf。PW91/TZP、全电子、Good 精度。每任务 2 个片段加 1 个整体。按本机环境设置并行核数。
- 先确认两边均有 DONE，汇总表对应行两边均已解析。若仅有一个程序，也可单独回传。如首例失败，请传该组的 run.log、Gaussian 的 .log 或 AMS 的 ams.log 末段及版本，不要直接启动全部任务。失败重试使用新解压目录，保留旧日志。
- 如用 Slurm 数组，依照站点模板申请资源、加载程序后，将末尾数字换成 "$SLURM_ARRAY_TASK_ID"。试算成功后从 2 到 71 按授权并发上限分批提交，避免重复提交 1。大分子可单独安排长队列。完整两套共 426 次单点或片段步骤。
- collect.py 仅需在安装 Mobilis 2.16.0 的分析环境运行。如服务器没有 Python 环境，可将结果目录传回本地再执行。补充 versions.txt 记录程序版本及改动，回传 return_panel.zip。该包只包含汇总与元数据，请在本地保留 .log、.fchk、.rkf 和 .txt 用于复核。请检查回传信息并去除无关的机器路径或个人信息。
- 如果无法运行汇总，请先发 01_naphthalene/G1 的 Gaussian 三个 .fchk、三个 .log，以及 ADF 的 G1_full.txt 和 run.log。必要时再补 G1_full.results/adf.rkf。

## 解读

Gaussian 取投影法 J_eff，ADF 取片段法 V，单位 meV。轨道相位可改变符号，表中差异采用绝对值之差的绝对值。不同泛函、基组、轨道定义和简并均可能引起偏差。parsed 仅代表已解析，须复核收敛及轨道对应。此表是耦合数据，不能当作迁移率实验表传给 validate-uq。无量化计算结果时，不应填零或替换成 EHT 值。
