@echo off
setlocal
echo JuSpace Python setup
echo Please keep this window open until setup finishes.
echo.
if exist "%~dp0.venv\Scripts\python.exe" (
    "%~dp0.venv\Scripts\python.exe" "%~dp0scripts\setup.py" %*
    goto finished
)
where py >nul 2>nul
if errorlevel 1 (
    python "%~dp0scripts\setup.py" %*
) else (
    py -3 "%~dp0scripts\setup.py" %*
)
:finished
set "setup_exit=%errorlevel%"
echo.
if not "%setup_exit%"=="0" (
    echo Setup failed. See the error above. Python 3.12 or newer is required.
) else (
    echo Setup completed. You can now open launch.bat.
)
if "%~1"=="" pause
exit /b %setup_exit%
