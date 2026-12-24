# 每次 Mobilis 更新的同步要求

每次发布同步更新中英文使用说明书、更新日志、README、图形界面功能和帮助菜单的新功能导览。界面必须提供实际参数输入、执行及结果入口。通用案例随公开版发布，研究数据和完整测试结果包单独归档。

## 2.20.6 验收记录

Linux 定向回归通过 test_cli_docs、test_conf_sampling、test_film_design、test_film_network、test_film_tail、test_film_time、test_reference204、test_result_archive。时间模块包含七项测试，检查连续与返回、置换期望、常量序列、分解与不变性、非法参数、表格及无窗口 GUI 调用。174 个菜单命令核对通过。当前环境无可用显示服务，含真实窗口的 test_gui_menus 在创建主窗口时中止，菜单表单独核对通过。Windows 和可视化布局尚未实测。

## 2.20.7 验收记录 · 2026-12-22

8 个定向脚本 test_cli_docs、test_conf_sampling、test_experiment、test_film_design、test_film_tail、test_film_time、test_reference204、test_result_archive 通过。旧测试把新功能首位固定为 2.20.6 的 film-time，改为检查该版本的导览条目仍在，完整重跑以上 8 个脚本通过。8 项新增测试覆盖单位、组间泄漏、条件、来源和数字化误差、材料等权、不可变快照、冻结改动与零匹配、无窗口界面调用。177 个菜单命令与版本条目通过检查。当前环境无图形显示服务，未验收 Windows 实际窗口和批处理，请在有桌面的环境用 Check/Check_Experiment_GUI.bat 验证。

## 2.20.8 验收记录 · 2026-12-22

定向脚本 test_film_field、test_film_network、test_cli_docs、test_v146、test_v152、test_reference204 和窗口测试 test_gui_v2208、test_gui_v200 在 Linux 通过。test_film_field 核对迭代求解与直接求解一致 (相对误差小于 1e-6)、零无序时低场等于零场、近距离相关系数大于 1 的拟合、mCP 场强参考值、双语命令行输出和旧命令名。test_v50 在 2.20.7 中已不通过 (147 条中文、265 条英文缺少翻译)，本版本数目不变，没有新增缺失。Windows 批处理未实测。

## 2.21.0 验收记录 · 2026-12-22

定向脚本 test_film_experiment、test_tof_film、test_v86、test_v87、test_v102、test_v151、test_film_kmc_mc、test_film_kmc_bipolar、test_film_field、test_film_network、test_cli_docs 和窗口测试 test_gui_v2210、test_gui_v2208、test_gui_v1971 在 Linux 通过。test_film_experiment 核对：低场下有限浓度迁移率等于平衡解 (每位点 1e-6 到 0.4)，高场占据数与主方程时间积分一致，浓度公式与空间电荷分布平均值一致，组合模型在 60 组合成数据中为真值的 1.02 倍 (直接求 σ 为 1.18 倍)。test_v50 的缺失翻译数目不变 (147/265)。Windows 批处理未实测。
