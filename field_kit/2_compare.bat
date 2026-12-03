@echo off
chcp 65001 >nul
cd /d "%~dp0"
set "PY=python"
where python >nul 2>nul || set "PY=py -3"
set "PYTHONPATH=%~dp0lib"
rem Step 2: the newest measurement of every case (results\<condition>\<rpm>rpm\measure_*, newest by runs.txt)
rem against the simulation at the same crank angles -> ...\measure_...\compare.
rem Cases with compare_model false (no model orbit at their pressures) are skipped.
rem Optional arguments: only these speeds or conditions, e.g.  2_compare.bat 4800
%PY% -m bench.field compare-cases "%~dp0results" "%~dp0settings.json" %*
echo.
pause
