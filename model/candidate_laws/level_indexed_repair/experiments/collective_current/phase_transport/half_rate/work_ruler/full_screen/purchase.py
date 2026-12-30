"""Make the held three-buyer purchases using the reference-law settlement counts."""

import argparse
import gzip
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
EXPOSE = run_path(str(HERE.parent / "collars/acquire.py"))["exposure"]

if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("budget", type=int)
    parser.add_argument("radius", type=int)
    parser.add_argument("--record", action="store_true")
    args = parser.parse_args()
    assert __debug__ and args.budget in (4096, 16384, 2097152)
    result = EXPOSE(args.radius, doses=(args.budget,))
    raw = json.dumps(result, sort_keys=True, separators=(",", ":")).encode()
    target = HERE / f"purchase-{args.budget}-{args.radius}.json.gz"
    if args.record and not target.exists():
        with target.open("xb") as out:
            out.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(target.read_bytes()) == raw
    print(
        {
            key: (col["artificial"], col["lastFiredShell"], col["payments"])
            for key, col in result["runs"].items()
        }
    )
