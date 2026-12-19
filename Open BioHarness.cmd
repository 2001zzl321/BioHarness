@echo off
powershell.exe -NoProfile -File "%~dp0deploy\start.ps1" %*
if errorlevel 1 pause
