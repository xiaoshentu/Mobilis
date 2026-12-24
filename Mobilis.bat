@echo off
setlocal EnableExtensions DisableDelayedExpansion
pushd "%~dp0App" || exit /b 1
set "PYTHONUTF8=1"
call "%~dp0App\select_runtime.cmd"
"%MOBILIS_RUNTIME%" run_gui.py
set "rc=%errorlevel%"
popd
if not "%rc%"=="0" (
 echo Startup failed. See Manuals and Tools.
 pause
)
exit /b %rc%
