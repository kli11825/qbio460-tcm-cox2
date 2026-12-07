"""Resume fixed diagnostics, then refresh and execute the findings notebook."""
from pathlib import Path
import ctypes
import os
import nbformat
from nbclient import NotebookClient
from followup import DEST, prepare, diagnose, report

kernel = ctypes.windll.kernel32 if os.name == 'nt' else None
lock = (DEST / 'worker.lock').open('a+b')
lock.seek(0, os.SEEK_END)
if lock.tell() == 0:
    lock.write(b'0'); lock.flush()
lock.seek(0)
if os.name == 'nt':
    import msvcrt
    try:
        msvcrt.locking(lock.fileno(), msvcrt.LK_NBLCK, 1)
    except OSError as exc:
        lock.close()
        raise RuntimeError('Another follow-up worker holds the checkpoint lock') from exc
if kernel and not kernel.SetThreadExecutionState(0x80000001):
    print('Could not request an idle-sleep inhibitor; checkpointing remains enabled.', flush=True)
try:
    prepare()
    diagnose()
    report()
    path = DEST / 'followup_analysis.ipynb'
    notebook = nbformat.read(path, as_version=4)
    NotebookClient(notebook, timeout=120, kernel_name='python3', resources={'metadata': {'path': str(Path(__file__).resolve().parent)}}).execute()
    nbformat.validate(notebook)
    nbformat.write(notebook, path)
    print('Completed diagnostics, refreshed findings, and executed notebook.', flush=True)
finally:
    if kernel:
        kernel.SetThreadExecutionState(0x80000000)
    if os.name == 'nt':
        lock.seek(0); msvcrt.locking(lock.fileno(), msvcrt.LK_UNLCK, 1)
    lock.close()
