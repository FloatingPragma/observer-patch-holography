"""Change a measured property while preserving the number of original starts."""

import gzip
import json
import subprocess
import sys
import tempfile
from pathlib import Path

HERE = Path(__file__).resolve().parent


def main():
    raw = json.loads(gzip.decompress((HERE / "COUNTS.json.gz").read_bytes()))
    table = raw["labs"][0]["4"]["reverse"]["native"]["11"]
    for first in table:
        for level in first:
            level[2] += level[0]
            level[0] = 0
    with tempfile.TemporaryDirectory() as folder:
        changed = Path(folder) / "counts.json.gz"
        changed.write_bytes(gzip.compress(json.dumps(raw).encode(), mtime=0))
        observed = subprocess.run(
            [
                sys.executable,
                "-I",
                "-B",
                str(HERE / "headline.py"),
                "--counts",
                str(changed),
            ],
            capture_output=True,
            text=True,
            check=False,
        )
    reason = "terminal mean contradicts the booked service"
    if observed.returncode == 0 or reason not in observed.stderr:
        raise SystemExit("scientific challenge did not trigger the expected rejection")
    print("Changed original-start-preserving measurement rejected:", reason)


if __name__ == "__main__":
    main()
