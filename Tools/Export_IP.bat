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
 echo Drag a multi-frame GRO file onto Export_IP.bat
 pause
 exit /b 1
)
set "RES="
set /p "RES=GRO residue name: "
set "SP="
set /p "SP=Absolute species folder path with fitted charges, no quotes: "
if not defined RES exit /b 1
if not defined SP exit /b 1
set "BOX="
set /p "BOX=Bulk 3D periodic? Enter Y for bulk, otherwise slab: "
set "MODE="
if /I "%BOX%"=="Y" set "MODE=--bulk"
set "OUT=ip_%RANDOM%_%RANDOM%"
echo New job folder: %OUT%
"%MOBILIS_RUNTIME%" -m mobility_tool film-ip-export --gro "%SRC%" --species "%RES%=%SP%" --export "%OUT%" %MODE%
set "rc=%errorlevel%"
popd
echo Exit code: %rc%
pause
exit /b %rc%
