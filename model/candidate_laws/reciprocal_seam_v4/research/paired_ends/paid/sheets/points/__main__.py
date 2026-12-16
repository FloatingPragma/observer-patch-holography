"""Reproduce the point measurements with counters or only the resulting intervals."""

import argparse
import json

import numpy as np

from .. import bench
from ..electric.__main__ import encode
from . import SEED, SPIN_SEED, compare, emitter


def cases():
    ordinary = bench.Array()
    return (
        ("common", ordinary, "common"),
        ("weaker", bench.Array(coupling=.75), "common"),
        ("slow", ordinary, "slow"),
        ("flip", ordinary, "flip"),
        ("ladder", ordinary, "ladder"),
        ("shifted", bench.Array(period=132, shift=(42, -27), separation=36, fee=-.055), "common"),
    )


def run(seed=SEED, raw=False, spin_seed=SPIN_SEED):
    rng = np.random.default_rng(seed)
    spin_rng = np.random.default_rng(spin_seed)
    panels = {}
    for name, array, change in cases():
        panel = {}
        for bank, side in (("L", 1), ("R", -1)):
            data = emitter.sample(array, change, side, rng, spin_rng)
            survey = bench.survey(array, rng)
            report = compare.compare(data, survey, side)
            panel[bank] = dict(data=data, survey=survey, report=report) if raw else report
        panels[name] = panel
    return panels


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--raw", action="store_true")
    print(json.dumps(run(raw=parser.parse_args().raw), default=encode, indent=2, allow_nan=False))
