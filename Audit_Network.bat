@echo off
setlocal EnableExtensions DisableDelayedExpansion
if "%~1"=="" (
 echo Drag a CIF file or a folder containing CIFs onto this file.
 pause
 exit /b 1
)
set "SRC=%~f1"
pushd "%~dp0" || exit /b 1
set "OUT=%CD%\audit_%RANDOM%_%RANDOM%"
set "PYTHONUTF8=1"
set "OPENBLAS_NUM_THREADS=1"
set "MKL_NUM_THREADS=1"
python -m mobility_tool network-audit "%SRC%" --out "%OUT%"
set "rc=%errorlevel%"
if exist "%OUT%\audit.html" start "" "%OUT%\audit.html"
popd
echo Exit code: %rc%
pause
exit /b %rc%
