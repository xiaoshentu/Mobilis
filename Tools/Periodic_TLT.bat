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
set "OUT=%CD%\transport_%RANDOM%_%RANDOM%"
set "PYTHONUTF8=1"
set "OPENBLAS_NUM_THREADS=1"
set "MKL_NUM_THREADS=1"
"%MOBILIS_RUNTIME%" -m mobility_tool periodic-tlt "%SRC%" --out "%OUT%"
set "rc=%errorlevel%"
if exist "%OUT%\transport.html" start "" "%OUT%\transport.html"
popd
echo Exit code: %rc%
pause
exit /b %rc%
