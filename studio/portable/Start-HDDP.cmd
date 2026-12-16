@echo off
setlocal
pushd "%~dp0" || exit /b 1
if not defined JULIA_EXE set "JULIA_EXE=julia.exe"
if not exist "%JULIA_EXE%" where.exe /q "%JULIA_EXE%" || goto :missing
"%JULIA_EXE%" --startup-file=no --project=. --threads=2,1 --gcthreads=1 launch.jl %*
set "status=%errorlevel%"
popd
if not "%status%"=="0" pause
exit /b %status%

:missing
echo Please install Julia 1.12 or later from https://julialang.org/install/
echo Then reopen this launcher. You can also set JULIA_EXE to the full path of julia.exe.
popd
pause
exit /b 1
