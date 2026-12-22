"""Run a fresh small Chime sphere and print one observer's report."""

import argparse
import json
from .candidate import run

parser = argparse.ArgumentParser(description=__doc__)
parser.add_argument("--level", type=int, choices=range(4), default=1)
parser.add_argument("--seed", type=int)
parser.add_argument("--meter-seed", type=int)
parser.add_argument("--observer", type=int, default=0)
args = parser.parse_args()
if not 0 <= args.observer < 20 * 4**args.level:
    parser.error("observer outside this sphere")
out = run(**vars(args))
print(
    json.dumps(
        dict(
            passes=out["log"]["passes"],
            receipt=out["receipt"],
            analysis=out["analysis"],
        ),
        indent=2,
        allow_nan=False,
    )
)
