@echo off
chcp 65001 >nul
cd /d %~dp0
echo ==== 1/3 自动测试 (tests\run_all.py --quick) ====
python ..\..\tests\run_all.py --quick
if errorlevel 1 echo [失败] 自动测试有失败项，见上方输出
echo.
echo ==== 2/3 论文结果复现 (examples\test_run) ====
cd /d %~dp0..\test_run
python run_test.py
if errorlevel 1 echo [失败] 论文结果与 expected_output 不一致
echo.
echo ==== 3/3 新功能检查 (examples\check_v132) ====
cd /d %~dp0
python run_check.py
if errorlevel 1 echo [失败] 新功能检查有失败项，日志在 output 文件夹
echo.
pause
