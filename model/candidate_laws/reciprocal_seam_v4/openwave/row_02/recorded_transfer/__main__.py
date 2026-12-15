"""Replay both fields. Add --raw for the complete synthetic count tables."""

import argparse
import json

import numpy as np

from . import detector, read


def replay():
    rng = np.random.default_rng(detector.SEED)
    panels = [detector.panel(field, rng) for field in (0, -1)]
    return [read.assess(p) for p in panels], panels


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--raw", action="store_true")
    args = parser.parse_args()
    reports, data = replay()
    output = dict(summary=reports, tags=[[read.tag_margin(p, i) for i in range(2)] for p in data],
                  margins=[[read.rank_margin(x, i) for i in range(2)] for x in reports])
    if args.raw:
        output["records"] = data
    print(json.dumps(output,
                     default=lambda x: x.tolist(), indent=2))
