@echo off
setlocal
pushd "%~dp0..\App" || exit /b 1
call "%~dp0..\App\select_runtime.cmd"
"%MOBILIS_RUNTIME%" tests/run_all.py --only test_periodic_layer.py %*
set "rc=%errorlevel%"
popd
echo Exit code: %rc%
if "%~1"=="" pause
exit /b %rc%
