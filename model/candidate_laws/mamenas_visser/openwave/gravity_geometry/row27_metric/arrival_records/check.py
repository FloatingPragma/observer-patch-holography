"""Verify the shared, heralded and always-active receiver records offline."""

from pathlib import Path
import subprocess
import sys

HERE = Path(__file__).resolve().parent

for study in ("verify.py", "verify_herald.py", "verify_active.py"):
    subprocess.run([sys.executable, "-I", "-B", str(HERE / study)], cwd=HERE, check=True)
