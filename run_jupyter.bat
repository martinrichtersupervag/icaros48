@echo off
title Jupyter Server
echo Spousteni Jupyter Serveru...

:: Pokud pouzivate virtuální prostredi (venv/conda), odkomentujte a upravte radek dole:
:: call "C:\cesta\k\venv\Scripts\activate.bat"
:: call conda activate moje_prostredi

jupyter lab
pause