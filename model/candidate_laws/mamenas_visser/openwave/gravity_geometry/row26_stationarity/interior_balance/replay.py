"""Replay every frozen numerical receipt and finite proof in this study."""

from hashlib import sha256
import json
import os
from pathlib import Path
import subprocess
import sys

here = Path(__file__).resolve().parent
env = os.environ.copy()
archive = Path(env.setdefault("MV_ARCHIVE", str(here / "level_zero_input")))
manifest = (archive / "manifest.json").read_bytes()
archive_digest = json.loads((here.parents[1] / "inputs.json").read_bytes())[
    "archive_manifest_sha256"
]
assert sha256(manifest).hexdigest() == archive_digest
files = json.loads(manifest)["files"]
for name in ("protocol.json", "L0.gates", "L0.internal", "L0.external"):
    data = (archive / name).read_bytes()
    assert (
        len(data) == files[name]["bytes"]
        and sha256(data).hexdigest() == files[name]["sha256"]
    )
for script in [
    "measure.py",
    "held_tags.py",
    "spectral_stress.py",
    "audit.py",
    "check_lean.py",
]:
    subprocess.run(
        [sys.executable, "-B", str(here / script)], cwd=here, env=env, check=True
    )
