@echo off
rem Windows: double-click to open the RAD simulator in your browser (needs Node.js).
cd /d "%~dp0"
where node >nul 2>nul || (echo Node.js is not installed. Install it from https://nodejs.org, or open web\index.html in Chrome. & pause & exit /b 1)
node cli\serve.js --open
pause
