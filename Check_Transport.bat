@echo off
setlocal
pushd "%~dp0" || exit /b 1
python tests\test_periodic_layer.py %*
set "rc=%errorlevel%"
popd
echo Exit code: %rc%
if "%~1"=="" pause
exit /b %rc%
