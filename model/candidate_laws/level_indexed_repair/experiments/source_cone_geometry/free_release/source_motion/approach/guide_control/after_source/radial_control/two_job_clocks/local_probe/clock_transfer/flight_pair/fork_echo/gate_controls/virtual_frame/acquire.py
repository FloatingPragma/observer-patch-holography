"""Repeat the marked-reply range purchase with O's pilot payer enrolled."""

import argparse
import gzip
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
PORTS = run_path(str(HERE.parent / "ports.py"))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("gate", type=int, choices=(21, 39))
    parser.add_argument("--record", action="store_true")
    args = parser.parse_args()
    if not __debug__:
        raise SystemExit("Enable assertions.")
    rows = PORTS["acquire"](args.gate, include_pilot=True)
    assert len(rows) == 32
    body = json.dumps(rows, sort_keys=True, separators=(",", ":")).encode()
    path = HERE / f"five-{args.gate}.json.gz"
    if args.record:
        with path.open("xb") as stream:
            stream.write(gzip.compress(body, mtime=0))
    assert gzip.decompress(path.read_bytes()) == body
    print("Five enrolled stations on", len(rows), "preparations at gate", args.gate)
