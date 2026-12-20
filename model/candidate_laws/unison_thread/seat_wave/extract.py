"""Portable copy of the five measured components at each origin label."""

import json
import sys
from itertools import chain
from pathlib import Path

import numpy as np

from .. import window
from . import read, sequential, settle


def extract(target):
    rows = {}
    first = settle.verified(settle.FUTURE, settle.RESERVED, settle.reserve_pin())
    second = settle.verified(settle.FILTER, settle.CHECKS, settle.filter_pin())
    for key, h, t in chain(settle.records(), first, second):
        values = sequential.inputs(h, t)
        for name, value in zip(
            ("opening", "transfer", "loop", "covariance"), values, strict=True
        ):
            rows[f"{key}_{name}"] = value
        if "projection" not in rows:
            mesh = read.arrangements(h, t["lab"])[0]
            c = read.circuits(mesh)[1]
            rows.update(
                incidence=c.astype("i1"),
                edges=mesh.pair,
                projection=list(read.bands(c))[-1][-1],
            )
    np.savez_compressed(target, **rows)


if __name__ == "__main__":
    if "--mix" in sys.argv:
        columns = {}
        for key, h, t in settle.verified(settle.JOINT, settle.MIX, settle.mix_pin()):
            head, cols = window.through(h, t, 24)
            columns[key + "_head"] = np.array(json.dumps(head, sort_keys=True))
            columns[key + "_offers"] = cols["lo"][0] - cols["hi"][0]
            columns[key + "_orders"] = cols["lab"]
            columns[key + "_loops"] = t["rate"][:24]
        np.savez_compressed(Path(sys.argv[1]), **columns)
    else:
        extract(Path(sys.argv[1]))
