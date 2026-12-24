@echo off
setlocal
cd /d "%~dp0..\App" || exit /b 1
call "%~dp0..\App\select_runtime.cmd"
"%MOBILIS_RUNTIME%" -m mobility_tool sampling-audit examples/reference204/levels.csv examples/reference204/sample.csv --draws 2000 --seed 42
set "rc=%errorlevel%"
pause
exit /b %rc%
