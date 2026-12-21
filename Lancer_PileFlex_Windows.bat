@echo off
cd /d "%~dp0"

rem Choix de Python : lanceur "py" s'il existe, sinon "python"
set "PY=py"
where py >nul 2>nul || set "PY=python"

if not exist .venv (
  echo Creation de l'environnement Python...
  %PY% -m venv .venv
  if errorlevel 1 (
    echo.
    echo Python est introuvable. Installez Python 3.10 ou plus recent depuis python.org
    echo en cochant "Add python.exe to PATH", puis relancez ce fichier.
    pause
    exit /b 1
  )
)

call .venv\Scripts\activate
python -m pip install --upgrade pip
pip install -r requirements.txt
if errorlevel 1 (
  echo.
  echo L'installation des bibliotheques a echoue. Verifiez la connexion Internet.
  pause
  exit /b 1
)

python -m streamlit run app.py
pause
