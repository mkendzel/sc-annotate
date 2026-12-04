@echo off
rem Starts sc-annotate in the web browser. Close this window to stop the app.

cd /d "%~dp0"

set "RSCRIPT="
for /f "delims=" %%i in ('dir /b /ad /o-n "%ProgramFiles%\R\R-*" 2^>nul') do (
  if not defined RSCRIPT if exist "%ProgramFiles%\R\%%i\bin\Rscript.exe" set "RSCRIPT=%ProgramFiles%\R\%%i\bin\Rscript.exe"
)
for /f "delims=" %%i in ('dir /b /ad /o-n "%LOCALAPPDATA%\Programs\R\R-*" 2^>nul') do (
  if not defined RSCRIPT if exist "%LOCALAPPDATA%\Programs\R\%%i\bin\Rscript.exe" set "RSCRIPT=%LOCALAPPDATA%\Programs\R\%%i\bin\Rscript.exe"
)
if not defined RSCRIPT for /f "delims=" %%i in ('where Rscript 2^>nul') do if not defined RSCRIPT set "RSCRIPT=%%i"

if not defined RSCRIPT (
  echo R was not found. Install R from https://cran.r-project.org, then try again.
  pause
  exit /b 1
)

"%RSCRIPT%" launch\start_app.R
pause
