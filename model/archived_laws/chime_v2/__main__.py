"""Acquire one thermal history and read it at a chosen home."""

import argparse
import json
from .candidate import run

parser = argparse.ArgumentParser(description=__doc__)
parser.add_argument("--level", type=int, default=1)
parser.add_argument("--observer", type=int, default=0)
args = parser.parse_args()
result = run(args.level, observer=args.observer)
print(
    json.dumps(
        {k: result[k] for k in ("header", "receipt", "analysis")},
        indent=2,
        allow_nan=False,
    )
)
