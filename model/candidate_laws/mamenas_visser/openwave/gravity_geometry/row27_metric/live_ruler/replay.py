"""Replay every frozen numerical receipt and finite proof in this study."""

from pathlib import Path
import subprocess
import sys

here = Path(__file__).resolve().parent
for script in [
    "experiment.py",
    "certify.py",
    "timing.py",
    "exterior.py",
    "certify_exterior.py",
    "audit.py",
    "check_proof.py",
]:
    subprocess.run([sys.executable, "-B", str(here / script)], cwd=here, check=True)
