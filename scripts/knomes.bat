@echo off
rem Launcher for Windows. Expects knomes.jar next to this script.
where java >nul 2>nul || (echo knomes: Java 21 or newer is required 1>&2 & exit /b 1)
java -jar "%~dp0knomes.jar" %*
