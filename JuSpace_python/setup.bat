@echo off
where py >nul 2>nul
if errorlevel 1 (
    python "%~dp0scripts\setup.py" %*
) else (
    py -3 "%~dp0scripts\setup.py" %*
)
if errorlevel 1 (
    echo Setup failed. Python 3.12 or newer must be installed.
    exit /b 1
)
