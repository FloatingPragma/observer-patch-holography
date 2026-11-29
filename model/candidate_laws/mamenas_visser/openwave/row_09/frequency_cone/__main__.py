"""Reproduce the two independently seeded station acquisitions and their signed readout."""
import argparse
import json
from pathlib import Path

from .experiment import acquire
from .arrivals import acquire_arrivals
from .readout import reduce_all, reduce_arrivals

HERE = Path(__file__).resolve().parent


def main():
    p = argparse.ArgumentParser(__doc__)
    mode = p.add_mutually_exclusive_group(required=True)
    mode.add_argument("--check", action="store_true")
    mode.add_argument("--write", action="store_true")
    args = p.parse_args()
    raw = [acquire(seed) for seed in (929773, 929797)]
    summary = reduce_all(raw)
    arrivals = [acquire_arrivals(seed) for seed in (929809, 929821)]
    for name, value in (("records.json", raw), ("summary.json", summary), ("arrivals.json", arrivals),
                        ("arrival_summary.json", reduce_arrivals(arrivals, raw))):
        body = json.dumps(value, indent=2 if "summary" in name else None, allow_nan=False) + "\n"
        path = HERE/name
        if args.write:
            path.write_text(body)
        elif body != path.read_text():
            raise SystemExit(f"replay diverged in {name}")
    print("Both acquisition banks and the independent signed readout match.")


if __name__ == "__main__":
    main()
