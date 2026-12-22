"""Replay the first Smart-route acquisitions against their frozen record."""

import argparse
import gzip
import json
from pathlib import Path

from . import colour, continuity, field, motion, pressure
from .records import digest

HERE = Path(__file__).resolve().parent
EXPERIMENTS = {
    "22": colour,
    "02": motion,
    "20": field,
    "24": continuity,
    "26": pressure,
}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--write", action="store_true", help="Save the calculated detector banks"
    )
    parser.add_argument("--row", choices=EXPERIMENTS)
    args = parser.parse_args()
    rows = [args.row] if args.row else EXPERIMENTS
    for row in rows:
        experiment = EXPERIMENTS[row]
        result = {
            "design_sha256": digest(HERE / "DESIGN.md"),
            "candidate_sha256": digest(HERE.parents[2] / "candidate.py"),
            "acquisition_sha256": digest(Path(experiment.__file__)),
            "records_code_sha256": digest(HERE / "records.py"),
            "result": experiment.acquire(),
        }
        payload = (
            json.dumps(result, separators=(",", ":"), allow_nan=False) + "\n"
        ).encode()
        path = HERE / f"ow-{row}.json.gz"
        if args.write:
            path.write_bytes(gzip.compress(payload, mtime=0))
        elif gzip.decompress(path.read_bytes()) != payload:
            raise SystemExit(f"OW-{row} replay differs from the saved records")
        print(f"OW-{row} {'saved' if args.write else 'replayed'}", flush=True)


if __name__ == "__main__":
    main()
