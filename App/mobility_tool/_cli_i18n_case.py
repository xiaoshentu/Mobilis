# -*- coding: utf-8 -*-
"""Translations of the built-in example cases (v1.98.0): command `case` (English source → Chinese) and the window
文件 → 打开示例案例… with the texts of case.json (Chinese source → English)."""

EN_ZH_CASE = {
    "Built-in example cases with real molecules: copy the input files, run the built-in steps, compare the results "
    "with measured values": "内置示例案例 (真实分子)：复制输入文件、运行软件内步骤、与实验值对比",
    "list: the cases; info: the steps; open: copy a case into a working folder; run: the built-in steps in that folder; "
    "compare: results vs measured values":
        "list：列出案例；info：列出步骤；open：把案例复制到工作文件夹；run：在该文件夹中运行软件内步骤；compare：结果与实验值对比",
    "case name, e.g. mcp": "案例名，例如 mcp",
    "open: target folder (default: the case's folder name in the current folder)":
        "open：目标文件夹 (默认：当前文件夹下以案例命名的文件夹)",
    "open: refresh the bundled files of an existing folder": "open：刷新已有文件夹中的案例文件 (保留你自己的输出)",
    "run / compare: the working folder of the case (default: the current folder when it is a copy of the case, else "
    "the case's folder name)": "run / compare：案例的工作文件夹 (默认：当前文件夹是该案例的副本时用当前文件夹，否则用案例的文件夹名)",
    "run: only these steps (comma-separated step names)": "run：只运行这些步骤 (步骤名，逗号分隔)",
    "run: continue after a failed step": "run：某一步失败后继续运行后面的步骤",
    "run: do not print the output of the steps": "run：不显示各步骤的输出",
    "compare: use the bundled reference results": "compare：使用案例附带的参考结果",
    "compare: also write the results as a csv for bench-ref": "compare：同时把结果写成 bench-ref 可读的 csv",
    "info / run / compare: demo (fast teaching route, default for run and compare), formal (production inputs, "
    "compared at the measuring conditions) or all":
        "info / run / compare：demo 演示版 (快速教学路线，run 与 compare 的默认值)、formal 正式版 (生产级输入，按实验测量条件对比) 或 all 全部",
    "no example cases are installed": "没有安装示例案例",
    "Built-in example cases:": "内置示例案例：",
    "tutorial: ": "教程：",
    "Open one: python -m mobility_tool case open <name>": "打开一个案例：python -m mobility_tool case open <案例名>",
    "Example case ": "示例案例 ",
    " copied to: ": " 已复制到：",
    "Steps (run them in this folder; the built-in ones all at once with 'case run'):":
        "步骤 (在该文件夹中运行；软件内步骤可用 'case run' 一次完成)：",
    "Next: cd ": "下一步：cd ",
    ": folder not found (copy the case first: case open ": "：找不到文件夹 (先复制案例：case open ",
    "no built-in step named ": "没有这个软件内步骤：",
    "; steps: ": "；可用步骤：",
    ": skipped, missing input ": "：跳过，缺少输入 ",
    ": done in ": "：完成，用时 ",
    ": failed in ": "：失败，用时 ",
    "steps not completed: ": "未完成的步骤：",
    "All built-in steps finished. Compare with experiment: python -m mobility_tool case compare ":
        "全部软件内步骤已完成。与实验对比：python -m mobility_tool case compare ",
    "no results to compare yet (run the steps first, or use --reference)":
        "还没有可对比的结果 (先运行各步骤，或加 --reference 使用附带的参考结果)",
    ": calculation vs measurement (bench-ref exp4)": "：计算与实验对比 (bench-ref exp4)",
    "  [bundled reference results of this release]": "  [本版本附带的参考结果]",
    "  [results in ": "  [结果所在文件夹：",
    "              from ": "              来自 ",
    "calc/exp = ": "计算/实验 = ",
    "calc − exp = ": "计算 − 实验 = ",
    " calc ": " 计算 ",
    " exp ": " 实验 ",
    "Written: ": "已写出：",
    " (for bench-ref --dataset exp4 --results ": " (用于 bench-ref --dataset exp4 --results ",
    "unknown action ": "未知操作 ",
    "unknown example case: ": "未知的示例案例：",
    " (available: ": " (可用：",
    ": folder exists and is not empty (use --force to refresh the bundled files)":
        "：文件夹已存在且不为空 (加 --force 刷新案例文件)",
    "bundled result: ": "附带的结果：",
    "built-in": "软件内",
    "needs GROMACS": "需要 GROMACS",
    "needs Gaussian": "需要 Gaussian",
    ", about ": "，约 ",
    " min]": " 分钟]",
    "run as: python -m mobility_tool case ...": "用法：python -m mobility_tool case ...",
}

ZH_EN_CASE = {
    # window
    "示例案例": "Example cases",
    "打开示例案例…": "Open example case…",
    "示例案例 (mCP 等)…": "Example cases (mCP …)…",
    "真实分子的完整算例 (mCP)：复制输入文件，逐步打开已填好参数的命令，与实验值对比":
        "Complete worked example of a real molecule (mCP): copy the inputs, open each step with its fields filled in, "
        "compare with measured values",
    "示例案例：真实分子完整算例": "Example case: complete calculation of a real molecule",
    "内置 mCP 示例案例：输入、每步参考结果与实验值齐全；文件 → 打开示例案例":
        "Built-in mCP example case: inputs, reference results of every step and measured values; File → Open example case",
    "list 列出 / open 复制到文件夹 / run 运行软件内步骤 / compare 与实验对比":
        "list / open (copy to a folder) / run (built-in steps) / compare (with experiment)",
    "案例名，例如 mcp": "case name, e.g. mcp",
    "案例的工作文件夹 (open 复制到的位置)": "working folder of the case (where open copied it)",
    "真实分子的完整算例：输入文件、每一步的参考结果和实验值都已附带。复制到一个文件夹后，"
    "可以逐步打开命令窗口 (参数已填好)，或一次运行全部软件内步骤，再与实验值对比。":
        "Complete calculations of real molecules: input files, the reference result of every step and the measured "
        "values are included. Copy a case into a folder, then open each step in its command window (fields filled in) "
        "or run all built-in steps at once, and compare with the measured values.",
    "软件内": "built-in",
    "需要 GROMACS": "needs GROMACS",
    "需要 Gaussian": "needs Gaussian",
    "工作文件夹": "Working folder",
    "选择…": "Choose…",
    "复制案例到此文件夹": "Copy the case here",
    "运行全部软件内步骤": "Run all built-in steps",
    "与实验值对比": "Compare with experiment",
    "打开教程": "Open tutorial",
    "选择存放案例的文件夹": "Choose the folder for the case",
    "先点“复制案例到此文件夹”": "First click 'Copy the case here'",
    "已复制到": "Copied to",
    "工作目录已切换到该文件夹；点每一步的“打开”进入命令窗口，参数已填好。":
        "The working directory is now this folder; click 'Open' of a step to get its command window with the fields "
        "filled in.",
    "这一步需要外部程序；案例中已附带它的结果": "This step needs an external program; its result is included in the case",
    "个参数已填好": "fields filled in",
    "开始运行全部软件内步骤": "Running all built-in steps",
    "计算与实验对比 (实验值来自 bench-ref exp4)": "Calculation vs experiment (measured values from bench-ref exp4)",
    "计算/实验": "calc/exp",
    "计算−实验": "calc−exp",
    "附带的参考结果": "bundled reference result",
    "计算值": "calc",
    "实验值": "exp",
}
