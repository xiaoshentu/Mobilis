@echo off
setlocal EnableExtensions DisableDelayedExpansion
set "PYTHONUTF8=1"
set "PYTHONPATH="
set "APPDIR=%~dp0..\App"
call "%APPDIR%\select_runtime.cmd"
set "QTENV=%LOCALAPPDATA%\Mobilis\QtPreview-2.30.1"
set "QTPY=%QTENV%\Scripts\python.exe"
if not exist "%QTPY%" "%MOBILIS_RUNTIME%" -m venv "%QTENV%"
if not exist "%QTPY%" goto fail
"%QTPY%" -I -c "from PySide6 import QtWidgets; from mobility_tool import qt_preview; assert qt_preview.__version__=='2.30.1'" >nul 2>&1
if not errorlevel 1 goto ready
echo Installing optional Qt preview in a separate environment. Internet required.
"%QTPY%" -I -m pip install "PySide6-Essentials>=6.6,<7" "%APPDIR%\dist\mobilis-2.30.1-py3-none-any.whl"
if errorlevel 1 goto fail
:ready
"%QTPY%" -I -m mobility_tool.qt_preview
if errorlevel 1 goto fail
exit /b 0
:fail
echo [FAIL] Qt preview only. Use Mobilis.bat for the main application.
pause
exit /b 1
