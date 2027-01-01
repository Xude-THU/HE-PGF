@echo off
setlocal
cd /d "%~dp0"
python -B -X utf8 run_all.py
if errorlevel 1 (
  echo Run in this folder with Python 3.12 and the packages in requirements.txt.
  echo Installation command: python -m pip install -r requirements.txt
  pause
  exit /b 1
)
pause
