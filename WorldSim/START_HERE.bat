@echo off
rem Jericho WorldSim: double-click to run tests, the Earth and Moon model, the south-pole
rem sunlight check (downloads NASA maps once, about 0.2 GB) and open the results page.
cd /d "%~dp0"
title Jericho WorldSim
where py >nul 2>nul
if %errorlevel%==0 (
  py -3 start.py %*
  goto done
)
where python >nul 2>nul
if %errorlevel%==0 (
  python start.py %*
  goto done
)
echo Python 3.10 or newer was not found.
echo Install it from https://www.python.org/downloads/ and tick "Add python.exe to PATH",
echo then double-click START_HERE.bat again.
start "" https://www.python.org/downloads/
:done
echo.
pause
