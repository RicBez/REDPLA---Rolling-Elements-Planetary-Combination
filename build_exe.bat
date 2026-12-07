@echo off
setlocal
cd /d "%~dp0"
title Build REDPLA_design_tool.exe
echo === Building REDPLA_design_tool.exe (2-5 minutes, needs internet) ===
echo.

set "PY="
where py >nul 2>nul && set "PY=py -3"
if not defined PY (
    where python >nul 2>nul && set "PY=python"
)
if not defined PY goto :nopython
%PY% -c "import sys; assert sys.version_info >= (3, 8)" >nul 2>nul || goto :nopython
%PY% -c "import tkinter" >nul 2>nul || goto :notk

echo [1/3] Creating a separate build environment (your own Python packages are not changed)...
%PY% -m venv build_env || goto :fail
set "VPY=build_env\Scripts\python.exe"

echo [2/3] Installing PyInstaller, numpy and matplotlib into it...
"%VPY%" -m pip install --upgrade pip >nul
"%VPY%" -m pip install pyinstaller numpy matplotlib || goto :fail

echo [3/3] Packing the tool into one .exe...
"%VPY%" -m PyInstaller --noconfirm --onefile --console --name REDPLA_design_tool --hidden-import matplotlib.backends.backend_tkagg REDPLA_design_tool_v1.1.py || goto :fail

copy /y "dist\REDPLA_design_tool.exe" . >nul || goto :fail
rmdir /s /q build dist build_env 2>nul
del /q REDPLA_design_tool.spec 2>nul
echo.
echo Done: REDPLA_design_tool.exe is in this folder.
echo It runs on any 64-bit Windows PC without Python: copy just that file.
pause
exit /b 0

:nopython
echo Python 3.8 or newer was not found.
echo Install it from https://www.python.org/downloads/ (tick "Add python.exe to PATH") and run this file again.
pause
exit /b 1

:notk
echo This Python has no tkinter, which the plot windows need.
echo Install Python from https://www.python.org/downloads/ (tkinter is included by default) and run this file again.
pause
exit /b 1

:fail
echo.
echo Build failed - see the messages above.
pause
exit /b 1
