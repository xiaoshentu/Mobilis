@echo off
setlocal
cd /d "%~dp0..\App" || exit /b 1
call "%~dp0..\App\select_runtime.cmd"
"%MOBILIS_RUNTIME%" tests/run_all.py --only test_reference204.py
set "rc=%errorlevel%"
pause
exit /b %rc%
