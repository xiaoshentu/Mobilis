@echo off
setlocal
cd /d "%~dp0..\App" || exit /b 1
call "%~dp0..\App\select_runtime.cmd"
"%MOBILIS_RUNTIME%" -m mobility_tool film-time mobility_tool/cases/mcp/reference/mcp_sd_sites.csv
set "rc=%errorlevel%"
echo Exit code %rc%
pause
exit /b %rc%
