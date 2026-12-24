# Mobilis 2.19.0 | 大规模稀疏矩阵与三维输运

## 运行方式

打开 Check/Check_Sparse.bat 检查稀疏求解器。将 CIF 拖到 Tools/Sparse_TLT.bat 执行。也可在主目录运行以下命令，对比同一萘网络的两种方法。

    Tools\MobilisCLI.bat periodic-tlt examples/teaching/network.json --carrier hole --size 4 --realizations 1 --mode full --engine dense --out dense_demo
    Tools\MobilisCLI.bat periodic-tlt examples/teaching/network.json --carrier hole --size 4 --realizations 1 --mode full --engine sparse --probes 12 --out sparse_demo

原命令默认 dense。auto 对超过 1500 个位点的超胞选 sparse，多尺寸扫描以最大尺寸决定整个序列的引擎。sparse 强制使用稀疏法。稀疏模式保留全网，只有层外键权重严格为零时才允许标记为等价层。compare 输出使用相同无序和探针的配对结果。改变探针数不改变无序构型。

## 数值方法与质量检查

从周期键直接构建 CSR 哈密顿量 H 和三个反对称算子 Vᵢ，逐元素 Vᵢ = H ⊙ Dᵢ。D 保留跨周期边界的实际键位移。传播阶段不创建 N×N 稠密哈密顿量或 N×N×3 位移数组。

令 γ = ℏ/τ，s = γt/ℏ。以 Gershgorin 区间缩放 H，在独立随机正负向量上先施加半玻尔兹曼权重，再用 Chebyshev 递推计算传播算子的位移导数。将三个导数向量的 Gram 矩阵按 exp(−s) 积分，并除以热向量范数平方和。无限积分对应原 TLT 核 2/(γ²+ΔE²)。展开系数使用 Bessel 函数，实虚部按偶奇次项分离，时间积分采用 Gauss–Legendre 求积，默认截断 s=16。迁移率沿用原有单位换算、电子和空穴符号。

- probes 默认 12，至少 2。trace_se_mu 是按探针删一法估计的张量 Frobenius 标准误，单位 cm² V⁻¹ s⁻¹。比值估计存在有限样本偏差。单构型误差不包含无序构型间变异。尺寸扫描的分块误差已包含随机迹涨落，二者不重复相加。
- 尺寸扫描中，若拟合窗口内任一点两倍迹标准误超过容差乘以该点 μ₁，则拒绝平台和外推。原有模型与窗口检查继续生效。精确法可用于低位点数复核。对关键体系可提高探针数，并将 tail 从 16 增至 20 或 24 单独检查截断。
- 小体系或谱宽较大的网络可能更适合精确法。强局域、低温或热权重集中时需增加探针，检查热滤波稳定性。主值接近简并时不宜比较单条主轴。
