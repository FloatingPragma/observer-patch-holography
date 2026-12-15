"""Reproduce the two independent measurements and the changed guides."""

import argparse
import json

import numpy as np

from .. import bench
from . import SEED, read, source


def run(seed=SEED, raw=False):
    rng = np.random.default_rng(seed)
    panels = {}
    ordinary = bench.Array()
    for name, array, change in (
        ("common", ordinary, "common"),
        ("slow", ordinary, "slow"),
        ("flip", ordinary, "flip"),
        ("weaker", bench.Array(coupling=.75, fee=-.09), "common"),
        ("other", bench.Array(132, (-57, 33), 92), "common"),
    ):
        records = source.release(array, rng, change)
        report = {}
        for bank, side in (("L", 1), ("R", -1)):
            data = records[bank]
            result = read.infer(data)
            result["check"] = read.check(data, result, side)
            report[bank] = result
        panels[name] = dict(records=records, report=report) if raw else report
    return panels


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--raw", action="store_true")
    print(json.dumps(run(raw=parser.parse_args().raw), allow_nan=False,
                     default=np.ndarray.tolist, indent=2))
