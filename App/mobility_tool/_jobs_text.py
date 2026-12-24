# -*- coding: utf-8 -*-
"""Messages of the job packages and of the speed test in both languages: key → (Chinese, English)."""

TEXT = {
    # speed test and guard (mdguard)
    "test_start": ("测速（{stage}）：依次试 {cand} 个线程，每次约 10 秒", "speed test ({stage}): {cand} threads, about 10 s each"),
    "test_row": ("  {nt} 线程：{v} ns/天", "  {nt} threads: {v} ns/day"),
    "test_none": ("  {nt} 线程：没有测出速度", "  {nt} threads: no speed measured"),
    "test_failed": ("没有测出速度，按 {nt} 线程运行", "no speed measured, running with {nt} threads"),
    "test_choice": ("选用 {nt} 线程（{v} ns/天）", "using {nt} threads ({v} ns/day)"),
    "too_slow": ("太慢，已停止：{atoms} 个原子、{nt} 线程只有 {v} ns/天，远低于正常机器。请先关闭其他计算，或用 --nt 换一个线程数，再重新运行；已完成的部分会保留",
                 "Too slow, stopped: {v} ns/day for {atoms} atoms with {nt} threads, far below a working machine. Close other calculations or give another --nt, then run again; finished parts are kept"),
    "eta": ("预计剩余时间：{t}", "estimated time left: {t}"),
    "eta_rough": ("预计剩余时间：约 {t}（体系还没有压实，之后会变慢，熔体阶段再测一次）", "estimated time left: about {t} (the box is still loose; it becomes slower and is tested again in the melt)"),
    "eta_long": ("预计还要 {t}，超过上限 {limit}，已停止。确实要算，就用 --max-hours 提高上限（0 = 不限）", "About {t} left, more than the limit of {limit}: stopped. Raise --max-hours to run it anyway (0 = no limit)"),
    "minutes": ("{n} 分钟", "{n} min"), "hours": ("{n} 小时", "{n} h"), "days": ("{n} 天", "{n} days"),
    "progress": ("{label}：{pct}%，这一步还要 {t}", "{label}: {pct} %, {t} left in this stage"),
    "slow_retry": ("{stage}：速度降到测速值的十分之一以下，从检查点改用 {nt} 线程继续", "{stage}: slower than a tenth of the tested speed, continuing from the checkpoint with {nt} threads"),
    "slow_stop": ("{stage}：减少线程后仍然很慢（{nt} 线程），已停止。电脑可能被其他程序占满；空闲后再运行一次，会从检查点继续",
                  "{stage}: still very slow with fewer threads ({nt}), stopped. Other programs may be using the machine; run again when it is free, it continues from the checkpoint"),
    "resume": ("{stage}：从上次的检查点继续", "{stage}: continuing from the last checkpoint"),
    "restart": ("{stage}：上次的检查点与现在的输入不匹配或无法使用，本阶段重新开始；旧文件在 {folder}", "{stage}: the last checkpoint does not match the inputs or cannot be used, the stage starts again; old files in {folder}"),
    "stopped": ("已按要求停止；再次运行会接着算", "Stopped on request; run again to continue"),
    "gmx_failed": ("gmx {cmd} 出错，请查看 {log}", "gmx {cmd} failed (see {log})"),
    "in_use": ("{files} 正被别的程序占用，多半是上次没有退出的 gmx.exe。请在任务管理器里结束它（或运行 tasklist | findstr gmx 查看），再重新运行",
               "{files}: in use by another program, probably a gmx.exe left over from an earlier run. End it in the Task Manager "
               "(tasklist | findstr gmx shows it), then run again"),
    "no_gro": ("{stage} 没有算完（没有 {stage}.gro）；再次运行会接着算", "{stage} did not finish (no {stage}.gro); run again to continue"),
    # site energies
    "sd_eta": ("预计 {t}（{n} 个位点，{w} 个进程，按单个位点的用时估算）", "estimated {t} ({n} sites, {w} processes, from the time of one site)"),
    # package
    "pk_none": ("请给出要打包的内容：--md、--gaussian 或 --command", "Nothing to pack: give --md, --gaussian or --command"),
    "pk_exists": ("{path} 已存在且不是空文件夹，请换一个 --out", "{path} exists and is not empty, choose another --out"),
    "pk_md": ("{path} 中没有 bulk.json 或 film.json，请先运行 bulk-setup 或 film-setup", "{path} has no bulk.json or film.json; run bulk-setup or film-setup first"),
    "pk_frames": ("{path}：生产段 {ps} ps 不够取 {n} 帧（间隔 {dt} ps）", "{path}: {ps} ps of production are too short for {n} frames every {dt} ps"),
    "pk_gjf": ("{path} 中没有 .gjf 或 .com 输入", "{path} has no .gjf or .com inputs"),
    "pk_input": ("找不到输入文件 {path}", "input not found: {path}"),
    "pk_out": ("命令 {cmd} 要写明 --out（或 --outdir、--json），才能检查结果", "the command {cmd} needs --out (or --outdir, --json) so that its results can be checked"),
    "pk_cmd": ("命令无效：{cmd}", "invalid command: {cmd}"),
    "pk_nested": ("{cmd} 不能放进作业包", "{cmd} cannot be part of a package"),
    "pk_same": ("两个文件夹同名：{name}", "two folders have the same name: {name}"),
    "pk_done": ("已生成作业包 {path}：{n} 个步骤，{mb} MB", "job package written to {path}: {n} steps, {mb} MB"),
    "pk_next": ("在计算用的电脑上解压，先运行 1_check.bat（体检与测速），再运行 2_run.bat。算完后传回 {up}",
                "Unpack it on the computer that runs it, start 1_check.bat (check and speed test), then 2_run.bat. Send back {up}"),
    "pk_relative": ("输入文件路径中的 {path} 已复制到 {to}", "input {path} copied to {to}"),
    # preflight
    "ck_head": ("体检：{name}", "Check: {name}"),
    "ck_env": ("Mobilis {v}，Python {py}，{cpu} 个逻辑处理器，空闲内存 {ram} GiB，空闲磁盘 {disk} GiB", "Mobilis {v}, Python {py}, {cpu} logical processors, {ram} GiB memory free, {disk} GiB disk free"),
    "ck_version": ("这个作业包需要 Mobilis {need} 或更新版本，现在是 {have}", "this package needs Mobilis {need} or newer, this is {have}"),
    "ck_missing": ("缺少输入文件：{files}", "missing inputs: {files}"),
    "ck_changed": ("这些输入在打包后改过，按现在的内容计算：{files}", "these inputs were changed after packing and are used as they are now: {files}"),
    "ck_gmx": ("找不到 GROMACS（{gmx}）。请设置环境变量 GMX 为 gmx.exe 的完整路径，或用 --gmx 指定", "GROMACS not found ({gmx}). Set the variable GMX to the full path of gmx.exe or give --gmx"),
    "ck_gmxv": ("GROMACS {v} 太旧，需要 2021 或更新版本", "GROMACS {v} is too old, 2021 or newer is needed"),
    "ck_g16": ("找不到 Gaussian。请设置环境变量 G16DIR 为 g16.exe 所在文件夹，或用 --gaussian-dir 指定", "Gaussian not found. Set the variable G16DIR to the folder of g16.exe or give --gaussian-dir"),
    "ck_path": ("路径含中文、空格等字符，Windows 版 Gaussian 可能无法运行，建议把文件夹移到 D:\\calc 这样的路径", "the path has non-ASCII characters or spaces and Gaussian for Windows may fail; move the folder to a path such as D:\\calc"),
    "ck_disk": ("空闲磁盘只有 {n} GiB", "only {n} GiB of free disk"),
    "ck_mem": ("{job}：%mem={mem} 超过空闲内存 {ram} GiB", "{job}: %mem={mem} is more than the {ram} GiB of free memory"),
    "ck_source": ("{job}：缺少 {chk}，也没有能提供结构的输出，不能计算", "{job}: {chk} is missing and no output gives the structure, it cannot run"),
    "ck_link": ("{job}：含 --Link1-- 或原始内坐标，保持原样提交", "{job}: has --Link1-- sections or internal coordinates, submitted as it is"),
    "ck_ok": ("体检通过", "Check passed"),
    "ck_fail": ("体检未通过，没有开始计算", "Check failed, nothing was started"),
    "ck_running": ("{job}.{ext} 正在被另一个 Gaussian 写入，请等它结束", "{job}.{ext} is being written by another Gaussian run; wait until it ends"),
    # steps
    "st_head": ("===== {k}/{n}  {title} =====", "===== {k}/{n}  {title} ====="),
    "st_skip": ("已完成并核对过，跳过", "finished and verified, skipped"),
    "st_ok": ("结果检查通过：{what}", "results verified: {what}"),
    "st_fail": ("这一步没有完成：{why}", "this step did not finish: {why}"),
    "st_blocked": ("前面的步骤没有完成，这一步不能运行", "an earlier step did not finish, this one cannot run"),
    "st_exit": ("命令返回错误码 {code}，最后几行：\n{tail}", "the command returned error code {code}; last lines:\n{tail}"),
    "rs_missing": ("没有写出 {file}", "{file} was not written"),
    "rs_empty": ("{file} 是空的", "{file} is empty"),
    "rs_json": ("{file} 不是完整的 JSON", "{file} is not a complete JSON file"),
    "rs_rows": ("{file} 只有 {n} 行数据，应为 {want}", "{file} has {n} rows instead of {want}"),
    "rs_nan": ("{file} 有 {n} 处空值或 NaN", "{file} has {n} empty or NaN values"),
    "rs_frames": ("{file} 有 {n} 帧，应为 {want}", "{file} has {n} frames instead of {want}"),
    "rs_atoms": ("{file} 有 {n} 个原子，应为 {want}", "{file} has {n} atoms instead of {want}"),
    "rs_density": ("密度 {d} g/cm³ 不合理", "density {d} g/cm³ is not plausible"),
    "rs_outer": ("{file} 中没有合理的外重组能", "{file} has no plausible outer reorganization energy"),
    "rs_status": ("MD 没有算完（状态 {s}）", "the MD is not finished (status {s})"),
    # Gaussian
    "ga_run": ("{k}/{n}  {job}", "{k}/{n}  {job}"),
    "ga_nochk": ("  缺少 {chk}，改用 {src} 中的结构", "  {chk} is missing, structure taken from {src}"),
    "ga_guess": ("  原来从 chk 读取初猜，现在重新生成；开壳层体系请核对 SCF 能量", "  the starting orbitals came from the chk and are generated again; check the SCF energy of open-shell systems"),
    "ga_cont": ("  上次优化没有算完，从最后一个结构继续", "  the last optimization was interrupted, continuing from its last structure"),
    "ga_nproc": ("  %nprocshared {a} → {b}（这台电脑的上限）", "  %nprocshared {a} → {b} (limit of this computer)"),
    "ga_state": ("  {state}  {why}  用时 {t}", "  {state}  {why}  {t}"),
    "ga_quiet": ("  提醒：{job} 的输出已有 {t} 没有更新，请检查内存和磁盘", "  note: the output of {job} has not grown for {t}; check memory and disk"),
    "ga_fail": ("{n} 个作业没有正常结束：{jobs}", "{n} jobs did not end normally: {jobs}"),
    "ga_imag": ("有虚频：{jobs}", "imaginary frequencies: {jobs}"),
    "ga_title": ("Gaussian 作业 {name}（{n} 个）", "Gaussian jobs {name} ({n})"),
    "md_title": ("MD {name}", "MD {name}"),
    # end
    "end_ok": ("全部完成并通过检查。请传回 {zip}（{mb} MB）", "All finished and verified. Send back {zip} ({mb} MB)"),
    "end_fail": ("没有全部完成：{steps}。没有生成结果包；需要帮助时请发 {zip}（只含日志）", "Not finished: {steps}. No result package was written; for help send {zip} (logs only)"),
    "end_stop": ("已停止，再次运行会接着算", "Stopped; run again to continue"),
    "end_check": ("可以开始计算了：运行 2_run.bat（Linux 用 run.sh）", "Ready: start 2_run.bat (run.sh on Linux)"),
    "no_job": ("{path} 中没有 job.json，请选择 job-pack 生成的文件夹", "{path} has no job.json; choose a folder written by job-pack"),
    "busy": ("这个文件夹里的作业正在运行", "the jobs in this folder are already running"),
    # window
    "w_title": ("作业包：体检、测速与运行", "Job package: check, speed test and run"),
    "w_folder": ("作业包文件夹", "Package folder"), "w_browse": ("选择…", "Browse…"),
    "w_check": ("体检与测速", "Check and speed test"), "w_run": ("运行 / 续算", "Run / continue"), "w_stop": ("停止", "Stop"),
    "w_open": ("打开文件夹", "Open folder"), "w_new": ("生成作业包…", "New package…"),
    "w_step": ("步骤", "Step"), "w_state": ("状态", "State"), "w_note": ("说明", "Note"),
    "w_nt": ("MD 线程数", "MD threads"), "w_max": ("最长时间 / 小时", "Limit / h"),
    "w_gmx": ("GROMACS 路径", "GROMACS path"),
    "w_hint": ("线程数填 auto 时先测速再选；最长时间填 0 表示不限。", "auto: the thread count is chosen by the speed test; limit 0: no limit."),
    "w_stopping": ("正在停止，等待写出检查点…", "stopping, waiting for the checkpoint…"),
    "w_exit": ("进程结束，返回码 {code}", "process ended, exit code {code}"),
    "w_close": ("计算还在运行。停止并关闭？已完成的部分会保留。", "The jobs are still running. Stop them and close? Finished parts are kept."),
    "w_pack": ("打包成作业", "Pack as job"),
    "w_packed": ("已生成：{path}", "Written: {path}"),
    "s_waiting": ("等待", "waiting"), "s_running": ("运行中", "running"), "s_done": ("完成", "done"),
    "s_failed": ("未完成", "not finished"), "s_stopped": ("已停止", "stopped"),
    "sg_done": ("完成", "done"), "sg_imag": ("完成，有虚频", "done, imaginary frequencies"), "sg_error": ("出错", "error"),
    "sg_stopped": ("中断", "interrupted"), "sg_running": ("中断", "interrupted"), "sg_pending": ("没有输出", "no output"),
    # README.md of a package (always both languages)
    "r_steps": ("""1. 双击 `1_check.bat`：检查 Mobilis 版本、输入文件、程序和磁盘，并给 MD 测速。
2. 通过后双击 `2_run.bat`。关机或中断后再双击一次，会跳过已完成的步骤，MD 从检查点继续。
3. 看到“全部完成并通过检查”后，传回 `{up}`。没有全部完成时不会生成这个文件。

需要 Mobilis {v} 或更新版本；脚本会自动寻找，找不到时把环境变量 `MOBILIS_DIR` 设为 Mobilis 的文件夹。""",
                """1. Start `1_check.bat`: it checks the Mobilis version, the inputs, the programs and the disk, and tests the MD speed.
2. When it passes, start `2_run.bat`. After an interruption start it again: finished steps are skipped and MD continues from its checkpoint.
3. After "All finished and verified", send back `{up}`. The file is not written while anything is missing.

Mobilis {v} or newer is needed. It is found automatically; otherwise set the variable `MOBILIS_DIR` to its folder."""),
    "r_gmx": ("- GROMACS：gmx 不在 PATH 时，先设置环境变量 `GMX` 为 gmx.exe 的完整路径。线程数由测速决定；要固定就运行 `2_run.bat --nt 32`。",
              "- GROMACS: if gmx is not in PATH, set the variable `GMX` to the full path of gmx.exe. The speed test chooses the thread count; `2_run.bat --nt 32` fixes it."),
    "r_gau": ("- Gaussian：不在 C:\\G16W 时，先设置环境变量 `G16DIR` 为 g16.exe 所在的文件夹。Windows 上请把本文件夹放在不含中文和空格的路径下。",
              "- Gaussian: if it is not in C:\\G16W, set the variable `G16DIR` to the folder of g16.exe. On Windows keep this folder in a path without spaces or non-ASCII characters."),
}


def msg(key, **kw):
    from . import i18n
    zh, en = TEXT[key]
    return (zh if i18n.CLI_LANG == "zh" else en).format(**kw)


def gui_msg(key, **kw):
    """The same table in the language of the interface."""
    from . import i18n
    return TEXT[key][0 if i18n.LANG == "zh" else 1].format(**kw)
