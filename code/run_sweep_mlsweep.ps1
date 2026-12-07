$env:CUDA_VISIBLE_DEVICES = "-1"
Set-Location "<PROJECT_ROOT>"
& ".\.venv\Scripts\python.exe" ".\sweep_mlsweep_2026-12-03.py" *>&1 | Tee-Object -FilePath ".\outputs\2026-12-03-ml-sweep-run.log"
