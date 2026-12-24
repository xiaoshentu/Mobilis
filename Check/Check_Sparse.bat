@echo off
setlocal EnableExtensions DisableDelayedExpansion
pushd "%~dp0..\App" || exit /b 1
call "%~dp0..\App\select_runtime.cmd"
set "PYTHONUTF8=1"
set "OPENBLAS_NUM_THREADS=1"
set "MKL_NUM_THREADS=1"
"%MOBILIS_RUNTIME%" tests/run_all.py --only test_sparse_tlt.py,test_size_scan.py,test_periodic_tlt.py %*
set "rc=%errorlevel%"
popd
echo Exit code: %rc%
pause
exit /b %rc%
