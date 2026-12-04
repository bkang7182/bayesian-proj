@echo off
setlocal
pushd "%~dp0" || exit /b 1
python -m unittest test_project.py && python project.py
set "result=%errorlevel%"
if "%result%"=="0" echo Results are in "%CD%\results"
popd
pause
exit /b %result%
