@echo off
REM One-time build of PD2Rectifier.exe on a Windows PC that has Python 3.9+.
REM The finished .exe runs on any Windows PC without Python.
cd /d "%~dp0"
python -m pip install --upgrade numpy matplotlib pyinstaller || goto :err
python -m PyInstaller --noconfirm --onefile --windowed --name PD2Rectifier --add-data "references;references" pd2_rectifier.py || goto :err
if exist release rmdir /s /q release
mkdir release
copy /y dist\PD2Rectifier.exe release\ >nul
copy /y README_app.txt release\README.txt >nul
xcopy /y /i references release\references >nul
echo.
echo Self-check: rectifying tests\B1_086.pd2 ...
start /wait "" release\PD2Rectifier.exe --watch tests --out selfcheck_out --once
if exist selfcheck_out\B1_086_sync_corrected.pd2 (echo Self-check passed.) else (echo Self-check FAILED - see selfcheck_out\rectifier.log & goto :err)
echo.
echo Done. Copy the "release" folder to any PC and double-click PD2Rectifier.exe.
pause
exit /b 0
:err
echo Build failed.
pause
exit /b 1
