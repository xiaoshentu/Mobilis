@echo off
setlocal EnableExtensions DisableDelayedExpansion
if "%~1"=="" (
 echo Drag a CIF file, CIF folder, inputs.json or CSV manifest here.
 pause
 exit /b 1
)
set "SRC=%~f1"
pushd "%~dp0..\App" || exit /b 1
call "%~dp0..\App\select_runtime.cmd"
set "OUT=%CD%\size_results"
if not defined MOBILIS_WORKERS set "MOBILIS_WORKERS=4"
set "PYTHONUTF8=1"
set "OPENBLAS_NUM_THREADS=1"
set "MKL_NUM_THREADS=1"
set "OMP_NUM_THREADS=1"
"%MOBILIS_RUNTIME%" -m mobility_tool size-scan "%SRC%" --workers "%MOBILIS_WORKERS%" --out "%OUT%"
set "rc=%errorlevel%"
echo Results in "%OUT%" - see the printed report.html path.
popd
echo Exit code: %rc%
pause
exit /b %rc%
