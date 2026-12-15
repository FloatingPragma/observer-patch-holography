"""Run the blind link inference and compare with independent pulse and point records."""

import argparse
import json

import numpy as np

from ..electric.__main__ import encode
from . import CONTROL_SEED, SEED, compare, reader, source


def run(raw=False):
    rng = np.random.default_rng(SEED)
    control = np.random.default_rng(CONTROL_SEED)
    panels = {}
    for name, law in source.cases().items():
        panel = {}
        for bank in ("L", "R"):
            costs = {}
            data = source.release(law, rng, control, costs)
            fit = reader.recover({k: data[k] for k in ("near", "far", "taps")})
            entry = dict(report=reader.report(fit, data["held"]),
                         matching=reader.matching(data))
            if raw:
                entry.update(data=data, costs=costs)
            panel[bank] = entry
        panels[name] = panel
    return dict(panels=panels, checks=compare.audit(panels))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--raw", action="store_true")
    print(json.dumps(run(parser.parse_args().raw), default=encode, indent=2, allow_nan=False))
