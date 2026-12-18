"""Reproduce the local particle comparisons on a pinned Collider checkout."""

import argparse
import json
from pathlib import Path

from . import detectors, forecast, journals, motion, pairs, pulse

FILE = Path(__file__).with_suffix(".json")


def readings(root):
    records = detectors.read(root)
    return dict(ldc=detectors.LDC, manifest=detectors.stream.PIN,
                openings=journals.report(), sky=pairs.sky(root), pairs=pairs.two_ends(root),
                ordinary=forecast.assess(records), shifted=pulse.assess(records),
                motion=motion.replay(root))


def compact(data, field=""):
    if isinstance(data, dict):
        return {str(k): compact(v, k) for k, v in data.items()}
    if isinstance(data, list):
        return [compact(x, field) for x in data]
    if isinstance(data, float):
        # Dividing a residual by a small radius amplifies platform rounding.
        return round(float(data), 6 if field == "max_ratio" else 10)
    return data


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("collider", type=Path)
    cli.add_argument("--write", action="store_true")
    args = cli.parse_args()
    text = json.dumps(compact(readings(args.collider)), indent=2, allow_nan=False)
    if args.write:
        FILE.write_text(text+"\n", encoding="utf-8", newline="\n")
    else:
        print(text)
