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
    banks = raw["labs"][0]["1"]["pair_warm"]
    for x_and_y in banks:
        for table in x_and_y:
            table[0][0], table[1][0] = table[1][0], table[0][0]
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
    reason = "terminal quadrature contradicts the calibrated phase law"
    if observed.returncode == 0 or reason not in observed.stderr:
        raise SystemExit("scientific challenge did not trigger the expected rejection")
    print("Changed original-start-preserving measurement rejected:", reason)


if __name__ == "__main__":
    main()
