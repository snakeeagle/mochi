@echo off
chcp 65001 >nul
cd /d "%~dp0"
set "PY=python"
where python >nul 2>nul || set "PY=py -3"
set "PYTHONPATH=%~dp0lib"
%PY% -m bench.field_check "%~dp0sample_bmp" "%~dp0sample_truth.csv" "%~dp0results"
echo.
pause
