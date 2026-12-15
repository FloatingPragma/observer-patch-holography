"""Run the two-contact measurement and then compare independent work data."""

import argparse
import json

import numpy as np

from ...read import Unresolved, intersects
from .. import bench
from . import SEED, read, records


def cases():
    ordinary = bench.Array()
    return (
        ("common", ordinary, "common", .5),
        ("weaker", bench.Array(coupling=.75), "common", .5),
        ("slow", ordinary, "slow", .5),
        ("scalar", ordinary, "scalar", .5),
        ("fee", bench.Array(fee=-.055), "common", .5),
        ("visitor", ordinary, "common", 1.),
    )


def run(seed=SEED, raw=False):
    rng = np.random.default_rng(seed)
    panels = {}
    for name, array, motion, splitting in cases():
        rows, result = {}, {}
        for bank, side, radius in (("L", 1, 1), ("R", -1, 2)):
            rows[bank] = records.release(array, side, radius, rng, motion, splitting)
            try:
                result[bank] = read.infer(rows[bank])
            except Unresolved as exc:
                result[bank] = dict(unresolved=str(exc))
        if all("rest" in r for r in result.values()):
            average = np.mean([r["direct"] for r in result.values()], axis=0)
            result["agreement"] = bool(intersects(average, result["L"]["rest"],
                                                   result["R"]["rest"]))
        panels[name] = dict(rows=rows, report=result) if raw else result
    return panels


def encode(value):
    if isinstance(value, np.ndarray):
        return value.tolist()
    if isinstance(value, np.generic):
        return value.item()
    raise TypeError("Unexpected record type")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--raw", action="store_true")
    print(json.dumps(run(raw=parser.parse_args().raw), default=encode, indent=2, allow_nan=False))
