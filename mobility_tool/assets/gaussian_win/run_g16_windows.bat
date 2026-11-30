@echo off
setlocal enabledelayedexpansion
rem ===== 请把高斯安装目录填到下面，或修改 G16DIR =====
if not defined G16DIR set G16DIR=C:\G16W
cd /d %~dp0
set GAUSS_EXEDIR=%G16DIR%
set GAUSS_SCRDIR=%~dp0scratch
if not exist "%GAUSS_SCRDIR%" mkdir "%GAUSS_SCRDIR%"
set PATH=%G16DIR%;%PATH%
where g16 >nul 2>nul || (echo [错误] 找不到 g16.exe，请修改本文件开头的 G16DIR & pause & exit /b 1)
echo 当前目录: %CD%
echo 注意: 路径中如含中文或空格，Windows 版高斯可能无法运行，请把文件夹放到如 D:\calc\ 这样的路径下
rem 用法: 双击运行全部分子；或在命令行输入  run_g16_windows.bat CNBN PTZBN1  只依次运行这些分子
rem 多个任务同时算: 开几个命令行窗口，每个窗口运行不同的分子 (同一个分子不要在两个窗口里同时运行)
rem 已正常结束的作业会跳过，中断后可直接重新运行

if "%~1"=="" (
    for /d %%M in (*) do call :molecule "%%M"
) else (
    for %%M in (%*) do call :molecule "%%~M"
)
echo 全部计算结束
pause
exit /b

:molecule
if not exist "%~1\*.gjf" exit /b
echo ==== %~1 ====
pushd "%~1"
for %%F in (*.gjf) do call :job "%%~nF"
popd
exit /b

:job
set NAME=%~1
set NEED=1
findstr /i /r /c:"^#.*opt.*freq" "%NAME%.gjf" >nul && set NEED=2
set CNT=0
if exist "%NAME%.out" for /f %%C in ('find /c "Normal termination" ^< "%NAME%.out"') do set CNT=%%C
if !CNT! GEQ !NEED! (
    echo ---- 跳过 %NAME% ^(已完成^) ----
    exit /b
)
echo ---- 计算 %NAME%.gjf ----
g16 "%NAME%.gjf" "%NAME%.out"
set CNT=0
if exist "%NAME%.out" for /f %%C in ('find /c "Normal termination" ^< "%NAME%.out"') do set CNT=%%C
if !CNT! GEQ !NEED! (
    if exist "%NAME%.chk" formchk "%NAME%.chk" "%NAME%.fchk"
) else (
    echo [错误] %NAME% 没有正常结束，%NAME%.out 的最后几行：
    if exist "%NAME%.out" powershell -NoProfile -Command "Get-Content '%NAME%.out' -Tail 12"
)
exit /b
