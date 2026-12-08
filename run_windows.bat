@echo off
REM Double-click this file to start the Sanger clone screen.
REM The first run sets things up and needs an internet connection;
REM after that, only fetching a new gene reference needs internet.

cd /d "%~dp0"
echo ==============================================
echo   Sanger clone screen - starting up
echo ==============================================
echo.

set "PY="
py -3 --version >nul 2>&1 && set "PY=py -3"
if not defined PY (
    python --version >nul 2>&1 && set "PY=python"
)
if not defined PY (
    echo Python 3 is not installed on this computer.
    echo.
    echo   1. Go to  https://www.python.org/downloads/
    echo   2. Download Python 3 for Windows
    echo   3. IMPORTANT: tick "Add python.exe to PATH" in the installer
    echo   4. Double-click this file again
    echo.
    pause
    exit /b 1
)
for /f "delims=" %%v in ('%PY% --version') do echo Using %%v

if not exist ".venv" (
    echo First run: creating a private Python environment ^(about a minute^)...
    %PY% -m venv .venv
    if errorlevel 1 (
        echo Could not create it.
        pause
        exit /b 1
    )
)
call .venv\Scripts\activate.bat

python -c "import flask, Bio" >nul 2>&1
if errorlevel 1 (
    echo Installing the two packages this tool needs:
    python -m pip install --upgrade pip --progress-bar on
    python -m pip install -r requirements.txt --progress-bar on
    if errorlevel 1 (
        echo.
        echo Installation failed. Are you connected to the internet?
        pause
        exit /b 1
    )
)

echo.
python 20261202_sanger_screen_web.py
echo.
echo The tool has stopped.
pause
