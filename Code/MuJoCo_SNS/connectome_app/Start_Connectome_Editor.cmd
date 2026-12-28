@echo off
setlocal
set "RUNTIME=D:\Users\%USERNAME%\ConnectomeEditorRuntime"
set "EDITOR_PYTHON=%RUNTIME%\Scripts\pythonw.exe"
if defined CONNECTOME_EDITOR_PYTHON (
  set "EDITOR_PYTHON=%CONNECTOME_EDITOR_PYTHON%"
) else if not exist "%EDITOR_PYTHON%" (
  rem easteregg2 keeps the Qt WebEngine packages separate from the myo environment.
  if exist "%RUNTIME%\isolated_6_8_3\PySide6\QtWebEngineWidgets.pyd" (
    set "CONDA_PREFIX=D:\Anaconda\envs\myo"
    set "PYTHONPATH=%RUNTIME%\isolated_6_8_3"
    set "EDITOR_PYTHON=D:\Anaconda\envs\myo\pythonw.exe"
  )
)
if not exist "%EDITOR_PYTHON%" (
  echo Connectome Editor runtime was not found.
  echo Set CONNECTOME_EDITOR_PYTHON to a Python environment with requirements.txt installed.
  pause
  exit /b 1
)
start "Connectome Editor" "%EDITOR_PYTHON%" "%~dp0app.py" %*
