"""Report both detector copies at each depth. Use --raw for every count."""

import argparse
import json

import numpy as np

from . import guide, read


def replay():
    rng = np.random.default_rng(1907)
    trials = [read.sample(n, spin, rng) for n in guide.DEPTHS for spin in (0, 1)]
    return [read.infer(row) for row in trials], trials


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--raw", action="store_true")
    args = parser.parse_args()
    reports, hits = replay()
    print(json.dumps(dict(summary=reports, records=hits) if args.raw else reports, indent=2))
