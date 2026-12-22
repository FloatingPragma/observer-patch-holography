"""Repeat the complete Level 1 experiments and check their delivered readings."""

import argparse
from hashlib import sha256
import json
from pathlib import Path

from model.executable_model.carrier import federation
from model.executable_model.validation import registered_seam_digest

from . import candidate, readings


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--seed", type=int, choices=candidate.SEEDS, help="default: all four"
    )
    args = parser.parse_args(argv)
    board = federation(1)
    print("Level 1 seams", registered_seam_digest(board, 1), flush=True)
    data = Path(__file__).with_name("measurements.json").read_bytes()
    print("Measurements", sha256(data).hexdigest(), flush=True)
    expected = json.loads(data)
    seeds = candidate.SEEDS if args.seed is None else [args.seed]
    for seed in seeds:
        pages = candidate.run(seed)
        result = readings.compare(board, pages, seed)
        if result != expected[str(seed)]:
            raise ValueError(f"Delivery or readings differ for {seed}: {result}")
        print(seed, "verified", json.dumps(result, sort_keys=True), flush=True)
        del pages


if __name__ == "__main__":
    main()
