@echo off
cd /d "%~dp0"
start "" http://localhost:8765
python -m ampfit serve --port 8765
