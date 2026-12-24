@echo off
setlocal EnableExtensions DisableDelayedExpansion
set "SRC=%~f1"
pushd "%~dp0..\App" || exit /b 1
call "%~dp0..\App\select_runtime.cmd"
set "PYTHONUTF8=1"
set "OPENBLAS_NUM_THREADS=1"
set "MKL_NUM_THREADS=1"
set "OMP_NUM_THREADS=1"
if not defined SRC (
 echo Drag the job folder containing conformers.csv here
 pause
 exit /b 1
)
if not defined G16DIR set "G16DIR=C:\G16W"
if not defined MOBILIS_IP_WORKERS set "MOBILIS_IP_WORKERS=4"
"%MOBILIS_RUNTIME%" -m mobility_tool film-ip "%SRC%" --g16 "%G16DIR%\g16.exe" --workers "%MOBILIS_IP_WORKERS%"
set "rc=%errorlevel%"
popd
echo Exit code: %rc%
pause
exit /b %rc%
