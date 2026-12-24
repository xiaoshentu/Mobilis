@echo off
setlocal EnableExtensions DisableDelayedExpansion
set "SRC=%~f1"
pushd "%~dp0..\App" || exit /b 1
call "%~dp0..\App\select_runtime.cmd"
set "PYTHONUTF8=1"
set "OPENBLAS_NUM_THREADS=1"
set "MKL_NUM_THREADS=1"
set "OMP_NUM_THREADS=1"
"%MOBILIS_RUNTIME%" tests/run_all.py --only test_film_design.py,test_film_network.py,test_result_archive.py
set "rc=%errorlevel%"
popd
echo Exit code: %rc%
pause
exit /b %rc%
