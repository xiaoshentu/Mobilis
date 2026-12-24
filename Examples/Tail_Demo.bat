@echo off
setlocal
cd /d "%~dp0..\App" || exit /b 1
call "%~dp0..\App\select_runtime.cmd"
"%MOBILIS_RUNTIME%" -m mobility_tool film-tail mobility_tool/cases/mcp/reference/mcp_sd_sites.csv mobility_tool/cases/mcp/reference/mcp_cpl_pairs.csv --lam 0.15 --draws 100
set "rc=%errorlevel%"
pause
exit /b %rc%
