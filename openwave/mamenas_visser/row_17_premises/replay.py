"""Replay the bundled scientific source in a new offline temporary directory."""
import argparse
import json
import os
from pathlib import Path
import subprocess
import sys
import tarfile
import tempfile

root = Path(__file__).resolve().parent
p = argparse.ArgumentParser(description=__doc__)
group = p.add_mutually_exclusive_group()
group.add_argument("--full", action="store_true", help="also run the full source and joint meter checks")
group.add_argument("--mutate", action="store_true", help="feed the first changed instrument into the native gate")
group.add_argument("--cross-review", action="store_true", help="run the separately authored calculation")
args = p.parse_args()
jobs = json.loads((root / "COMMANDS.json").read_text())
if args.mutate:
    commands = jobs["mutations"][:1]
elif args.cross_review:
    commands = jobs["cross_review"]
else:
    commands = jobs["headline"] + (jobs["full"] if args.full else [])
with tempfile.TemporaryDirectory() as folder:
    with tarfile.open(root / "source.tar.gz") as archive:
        archive.extractall(folder, filter="data")
    env = dict(os.environ, PYTHONPATH="", PYTHONDONTWRITEBYTECODE="1", OPENBLAS_NUM_THREADS="1",
               OMP_NUM_THREADS="1", VECLIB_MAXIMUM_THREADS="1")
    for argv in commands:
        proc = subprocess.run([sys.executable, "-B", *argv], cwd=folder, env=env)
        if proc.returncode:
            raise SystemExit(proc.returncode)
