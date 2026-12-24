@echo off
setlocal EnableExtensions DisableDelayedExpansion
set "PYTHONPATH=%~dp0..\App;%PYTHONPATH%"
if exist "App\run_gui.py" cd /d "%~dp0..\App"
set "PYTHONUTF8=1"
call "%~dp0..\App\select_runtime.cmd"
"%MOBILIS_RUNTIME%" -m mobility_tool %*
set "rc=%errorlevel%"

exit /b %rc%
