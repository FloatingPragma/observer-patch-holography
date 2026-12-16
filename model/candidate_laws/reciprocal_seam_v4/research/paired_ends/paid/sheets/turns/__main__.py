"""Compare the order of two planes against the independent static readings."""

import argparse
import json

import numpy as np

from ...read import Unresolved, intersects
from .. import bench
from ..winding.__main__ import run as measure
from . import SEED, pair, read, source


def run(seed=SEED, raw=False):
    rng = np.random.default_rng(seed)
    reference = measure()
    solo = {}
    results = {}
    for change in ("common", "slow", "flip", "scalar"):
        reports = {}
        for bank, side in (("L", 1), ("R", -1)):
            data = source.expose(bench.Array(), rng, side, change)
            if change == "common":
                solo[bank] = data["counts"]
            try:
                result = read.infer(data["counts"])
            except Unresolved as exc:
                result = dict(unresolved=str(exc))
            else:
                scale = reference.get(change, reference["common"])[bank]
                result["matches"] = {key: bool(intersects(scale[key], result[key]))
                                     for key in ("rest", "speed")}
            reports[bank] = dict(data=data, report=result) if raw else result
        results[change] = reports
    results["pair"] = pair.replay(solo, raw)
    return results


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--raw", action="store_true")
    print(json.dumps(run(raw=parser.parse_args().raw), default=np.ndarray.tolist,
                     indent=2, allow_nan=False))
