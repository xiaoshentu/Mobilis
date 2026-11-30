@echo off
rem ===== 统一修改所有 gjf 的核数与内存 =====
rem 用法: set_resources.bat 36 120GB          (所有分子)
rem       set_resources.bat 36 120GB NBNBN-2B  (只改一个分子的文件夹)
if "%~2"=="" (echo 用法: set_resources.bat 核数 内存 [分子文件夹] & pause & exit /b 1)
cd /d %~dp0
set TARGET=%~3
if "%TARGET%"=="" set TARGET=.
powershell -NoProfile -Command "Get-ChildItem -Path '%TARGET%' -Recurse -Filter *.gjf | ForEach-Object { $t = Get-Content $_.FullName; $t = $t -replace '^%%nprocshared=.*', '%%nprocshared=%~1' -replace '^%%mem=.*', '%%mem=%~2'; Set-Content -Path $_.FullName -Value $t -Encoding Ascii }"
echo 已把 %TARGET% 中的 gjf 改为 %%nprocshared=%~1、%%mem=%~2
pause
