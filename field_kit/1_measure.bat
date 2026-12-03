@echo off
chcp 65001 >nul
cd /d "%~dp0"
set "PY=python"
where python >nul 2>nul || set "PY=py -3"
set "PYTHONPATH=%~dp0lib"
rem Step 1: images -> crank angle, 9 DOF and the four clearances, for every case folder
rem under bmp_input\ (any folder, any depth, that holds images; the speed from the folder names:
rem "2700 RPM", "45Hz 2700 RPM", "30Hz (1800 rpm)"; the frame rate from the camera .cihx) -> the
rem same path under results\ (measure_<frames>f_<tracker>_<inset>; manual_<frames>f_<inset> when
rem the folder holds an ImageJ RoiSet*.zip; dates in runs.txt). Crank angle: first frame 0 deg,
rem constant speed (settings crank_mode "nominal"), nothing from the model.
rem Optional arguments: only these speeds or folder names, e.g.  1_measure.bat 2700  or  1_measure.bat SEER_A
%PY% -m bench.field measure-cases "%~dp0bmp_input" "%~dp0results" "%~dp0settings.json" %*
echo.
pause
