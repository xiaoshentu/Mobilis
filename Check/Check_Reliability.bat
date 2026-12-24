@echo off
setlocal
cd /d "%~dp0..\App" || exit /b 1
call "%~dp0..\App\select_runtime.cmd"
"%MOBILIS_RUNTIME%" tests/test_film_reliability.py
set "rc=%errorlevel%"
echo Exit code %rc%
pause
exit /b %rc%
