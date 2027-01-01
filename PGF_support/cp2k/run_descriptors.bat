@echo off
setlocal
cd /d "%~dp0"
set OPENBLAS_NUM_THREADS=1
set MKL_NUM_THREADS=1
set OMP_NUM_THREADS=1
set opt=
if exist "..\model\machine_learning\Training.xlsx" set opt=--check
python -B -X utf8 extract.py %opt%
if errorlevel 1 (
  echo Check the error above. To install dependencies run: python -m pip install -r requirements.txt
  pause
  exit /b 1
)
echo Done. See the results folder.
pause
