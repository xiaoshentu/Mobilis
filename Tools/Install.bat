@echo off
setlocal EnableExtensions DisableDelayedExpansion
set "PYTHONUTF8=1"
set "APPDIR=%~dp0..\App"
call "%APPDIR%\select_runtime.cmd"
if not "%~1"=="" set "MOBILIS_RUNTIME=%~1"
"%MOBILIS_RUNTIME%" -u "%~dp0verify_install.py" "%APPDIR%"
set "rc=%errorlevel%"
if not "%rc%"=="0" echo [FAIL] Check the interpreter and messages above.
echo Exit code %rc%
if not defined MOBILIS_NO_PAUSE pause
exit /b %rc%
