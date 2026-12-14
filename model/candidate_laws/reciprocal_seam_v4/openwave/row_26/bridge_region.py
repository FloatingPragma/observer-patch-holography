"""Regional entropy at fixed visit prices on six registered bridges."""

from hashlib import sha256
import json
from math import log, sqrt
from pathlib import Path

import numpy as np

from ...dynamics import RATE
from ..rest_reference import field_blind as guide

WIDTH = 48
UNIT = 10**10


def directions(ranks):
    """Stationary mixtures in the calibrated order of the guide's lines."""
    _, _, modes = guide.recoil.modes(ranks)
    rays = np.column_stack([np.ones(6) / sqrt(6), modes])
    reference = np.full(6, 1 / 12)
    reference[0] += 0.5
    change = np.array([-2, 0, 1 + sqrt(7), 0, 1 - sqrt(7), 0])
    pilot = np.array([-1, 0, 0, 1, 0, 0])
    return rays, reference, change, pilot


def read():
    raw = Path(guide.__file__).with_suffix(".json").read_bytes()
    src = json.loads(raw)
    _, s, ix, layers, ranks, links, _ = guide.setup()
    assert ranks == src["ranks"] and links == src["links"]
    assert layers == [[1, 3], [0, 2, 4]]
    rays, reference, change, pilot = directions(ranks)
    native = np.empty_like(rays)
    native[ix] = rays
    rows = []
    for stop in range(4):
        col = np.column_stack([s.evolve(stop, v) for v in native.T])[ix]
        # Terminal questions on independent preparations. All five adjacent
        # odd signs are included, even when a visit would have to wait.
        sites = abs(col) ** 2
        signs = abs(np.diff(col, axis=0)) ** 2 / 2
        end = abs(col[0] - col[2]) ** 2 / 2
        uniform = abs(col[:3].sum(axis=0)) ** 2 / 3
        for name, shift in [("fixed", change), ("pilot", pilot)]:
            for n in [-1, 0, 1]:
                weights = reference + shift * n / WIDTH
                assert min(weights) > 0
                p, odd, z = sites @ weights, signs @ weights, float(end @ weights)
                predicted = odd[0] + p[0] - 1.5 * p[1] + p[2] / 2
                assert abs(z - predicted) < 1e-12
                cost = 2 * RATE * sum(odd[layers[stop % 2]])
                rows.append(
                    dict(
                        stop=stop,
                        trial=name,
                        step=n,
                        site=np.rint(p * UNIT).astype(int).tolist(),
                        adjacent=np.rint(odd * UNIT).astype(int).tolist(),
                        end=round(z * UNIT),
                        end_forecast=round(predicted * UNIT),
                        internal_uniform=round(float(uniform @ weights) * UNIT),
                        price=round(float(cost) * UNIT),
                    )
                )
    return dict(
        source={
            k: src[k]
            for k in (
                "release",
                "level",
                "seed",
                "manifest_sha256",
                "archive_sha256",
                "path",
                "links",
                "ranks",
                "layers",
            )
        },
        guide_receipt_sha256=sha256(raw).hexdigest(),
        probability_and_price_unit=1 / UNIT,
        step_unit=f"1/{WIDTH}",
        slopes=dict(fixed=log(4), pilot=4 * log(4) / 9),
        records=rows,
    )


if __name__ == "__main__":
    print(json.dumps(read(), indent=2))
