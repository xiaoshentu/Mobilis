@echo off
setlocal
pushd "%~dp0" || exit /b 1
set "PYTHONUTF8=1"
set "OPENBLAS_NUM_THREADS=1"
set "MKL_NUM_THREADS=1"
python tests\test_network_audit.py && python tests\test_periodic_layer.py
set "rc=%errorlevel%"
popd
echo Exit code: %rc%
pause
exit /b %rc%
