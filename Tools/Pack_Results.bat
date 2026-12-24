@echo off
setlocal EnableExtensions DisableDelayedExpansion
if "%~1"=="" (echo Drag one project or run folder here. & pause & exit /b 1)
set "SRC=%~f1"
pushd "%~dp0..\App" || exit /b 1
call "%~dp0..\App\select_runtime.cmd"
set "PYTHONUTF8=1"
set "OPENBLAS_NUM_THREADS=1"
set "MKL_NUM_THREADS=1"
"%MOBILIS_RUNTIME%" tools/archive_package.py --results "%SRC%"
set "rc=%errorlevel%"
popd
echo Exit code: %rc%
pause
exit /b %rc%
