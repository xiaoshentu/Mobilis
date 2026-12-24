@echo off
if not defined MOBILIS_RUNTIME if defined MOBILIS_PYTHON set "MOBILIS_RUNTIME=%MOBILIS_PYTHON%"
if defined MOBILIS_RUNTIME exit /b 0
if defined VIRTUAL_ENV if exist "%VIRTUAL_ENV%\Scripts\python.exe" set "MOBILIS_RUNTIME=%VIRTUAL_ENV%\Scripts\python.exe"
if defined MOBILIS_RUNTIME exit /b 0
if exist "%LocalAppData%\Programs\Python\Python313\python.exe" set "MOBILIS_RUNTIME=%LocalAppData%\Programs\Python\Python313\python.exe"
if not defined MOBILIS_RUNTIME set "MOBILIS_RUNTIME=python"
exit /b 0
