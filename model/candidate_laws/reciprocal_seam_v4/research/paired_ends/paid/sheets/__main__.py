"""Replay both independent signs, with the charged controls blinded to each reader."""

import argparse
import json

import numpy as np

from ..read import Unresolved
from . import bench, clocks, delivery, echo, independent, reader, store


def run(seed=bench.SEED, raw=False):
    out = {}
    for change in bench.CHANGES:
        out[change] = {}
        for label, side in (("L", 1), ("R", -1)):
            # Coupled seeds keep the neutral samples fixed across controls.
            rng = np.random.default_rng([seed, side+1])
            records = bench.release(bench.Array(), rng, side, change)
            extra = independent.records(bench.Array(), rng, side, change)
            try:
                result = reader.infer(records)
            except Unresolved as exc:
                result = dict(unresolved=str(exc))
            try:
                free = independent.weigh(extra, side)
                frame = reader.geometry(records["survey"])
                free["speeds"] = independent.speeds(free, frame)
                result["independent"] = free
            except Unresolved as exc:
                result["independent"] = dict(unresolved=str(exc))
            if raw:
                result["records"] = records
                result["independent"]["records"] = extra
            out[change][label] = result
    rng = np.random.default_rng([seed, 9])
    array = bench.Array()
    wave = echo.returns(array, rng)
    for label, side in (("L", 1), ("R", -1)):
        bank = out["common"][label]
        if "unresolved" in bank:
            continue
        data = delivery.records(array, rng, side)
        bank["signature"] = delivery.infer(data, bank["frame"], bank["fit"])
        check, gates = store.replay(array, np.random.default_rng([seed, 22+side]),
                                    side, bank["frame"])
        bank["store"] = check
        if raw:
            bank["signature"]["records"] = data
            bank["store"]["records"] = gates
        if label == "L":
            bank["echo"] = echo.infer(wave, bank["frame"])
            if raw:
                bank["echo"]["records"] = wave
    comparison, times = clocks.replay(np.random.default_rng(seed+4))
    out["clocks"] = comparison
    if raw:
        comparison["records"] = times
    return out


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--seed", type=int, default=bench.SEED)
    parser.add_argument("--raw", action="store_true")
    args = parser.parse_args()
    print(json.dumps(run(args.seed, args.raw), indent=2, allow_nan=False))
