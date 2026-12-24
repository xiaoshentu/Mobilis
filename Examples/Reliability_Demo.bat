@echo off
setlocal
cd /d "%~dp0..\App" || exit /b 1
call "%~dp0..\App\select_runtime.cmd"
set MPLBACKEND=Agg
"%MOBILIS_RUNTIME%" examples\reliability\run_demo.py
set rc=%errorlevel%
pause
exit /b %rc%
