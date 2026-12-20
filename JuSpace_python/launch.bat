@echo off
if not exist "%~dp0.venv\Scripts\python.exe" (
    echo Run setup.bat first to install JuSpace.
    exit /b 1
)
"%~dp0.venv\Scripts\python.exe" -m juspace %*
exit /b %errorlevel%
