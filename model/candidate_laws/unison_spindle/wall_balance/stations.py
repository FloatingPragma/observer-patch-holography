"""Positive integration rule at the 320 station directions and conditional readings."""

from functools import lru_cache
from itertools import product
import json
from math import prod

from flint import arb, arb_mat, ctx
import numpy as np

from ...unison_loom import moment_map
from ..dipole_clock import pair
from . import power


def moment(exponents):
    if any(x % 2 for x in exponents):
        return arb(0)
    return arb(prod(prod(range(1, x, 2)) for x in exponents)) / prod(
        range(1, sum(exponents) + 2, 2)
    )


def quadrature(info):
    # Build Cartesian coordinates up to rotation from the chart Gram matrix.
    x = moment_map.bearings(info)
    a = 0
    b = int(np.argmin(abs(x @ x[a])))
    c = int(np.argmax(abs(x @ np.cross(x[a], x[b]))))
    dot = lru_cache(None)(pair.exact(info["faces"]))
    m = dot(a, b)
    s = (1 - m * m).sqrt()
    u = dot(a, c)
    v = (dot(b, c) - m * u) / s
    w = (1 - u * u - v * v).sqrt()

    def location(i):
        p = dot(a, i)
        q = (dot(b, i) - m * p) / s
        return p, q, (dot(c, i) - u * p - v * q) / w

    points = [location(i) for i in range(len(x))]
    terms = [e for e in product(range(9), range(9), range(2)) if sum(e) <= 8]
    A = arb_mat(
        [
            [
                prod(value**k for value, k in zip(point, e, strict=True))
                for point in points
            ]
            for e in terms
        ]
    )
    target = arb_mat([[moment(e)] for e in terms])
    adj = A.transpose()
    weights = adj * (A * adj).solve(target)
    if not all(
        weights[i, 0] > arb(1) / 1000 and weights[i, 0] < arb(1) / 100
        for i in range(len(x))
    ):
        raise ArithmeticError("positivity not certified")
    return dict(
        basis=len(terms),
        anchors=[a, b, c],
        weights=[float(weights[i, 0]) for i in range(len(x))],
    )


def readings(bands, beta):
    # The common coupling and normalization are factored out of both predictions.
    low, high = np.sum([bands[i]["power"] for i in ("1", "2")], axis=0)
    return dict(
        total=[low, high],
        volume_coefficient=[beta * low / 12, beta * high / 12],
        required=power.SHAPE * bands["2"]["power"][0],
    )


def run():
    raw = json.loads((power.HERE / "power.json").read_bytes())
    if raw["pins"] != power.PINS:
        raise ValueError("wrong preparations")
    beta = raw["calibration"]["model"]["beta"]
    with ctx.workprec(192):
        first = next(power.receipts("fresh"))
        weights = quadrature(first[1])
    panels = {}
    for name, group in raw["panels"].items():
        panels[name] = dict(
            cases={
                k: readings(row["bands"], beta) for k, row in group["cases"].items()
            },
            pool=readings(group["pool"], beta),
        )
    return dict(pins=power.PINS, quadrature=weights, panels=panels)


if __name__ == "__main__":
    out = run()
    (power.HERE / "stations.json").write_text(
        json.dumps(out, indent=2, allow_nan=False) + "\n"
    )
    print({k: r["pool"] for k, r in out["panels"].items()})
