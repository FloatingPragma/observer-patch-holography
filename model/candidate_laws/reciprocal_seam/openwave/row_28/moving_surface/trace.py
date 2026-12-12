"""Conditional area correction from signed rim comparisons, with entry errors."""

from fractions import Fraction as Q
from itertools import product
import json
from math import lcm, prod

from .read import HERE, PORT_HASH, det


def triangle(rows, error):
    """Return the sign and a lower bound on the absolute unit determinant."""
    scale = lcm(error.denominator, *(x.denominator for row in rows for x in row))
    radius = int(scale * error)
    assert radius >= 0
    variants = []
    sizes = []
    for row in rows:
        centre = [int(scale * x) for x in row]
        sizes.append(sum(map(abs, centre)) + 3 * radius)
        variants.append(
            [
                tuple(x + e for x, e in zip(centre, shift, strict=True))
                for shift in product((-radius, radius), repeat=3)
            ]
        )
    extremes = [det(*v) for v in product(*variants)]
    lo, hi = min(extremes), max(extremes)
    if lo <= 0 <= hi:
        return 0, Q(0)
    return (1 if lo > 0 else -1), Q(min(abs(lo), abs(hi)), prod(sizes))


def comparison(source, error=Q(1, 1000)):
    assert source["ports_sha256"] == PORT_HASH
    bounds = []
    for t, witness in enumerate(source["signs"]):
        assert witness["t"] == t
        readings = source["sums"][t]
        pair = witness["triangles"]
        a, b = [
            triangle([tuple(map(Q, readings[str(i)])) for i in corner], error)
            for corner in pair
        ]
        assert a[0] * b[0] < 0, (t, a[0], b[0])
        # Integral of the conformality defect is at least 2d, pi < 22/7.
        floor = min(a[1], b[1]) * Q(7, 132)
        bounds.append(
            dict(
                t=t,
                triangles=pair,
                signs=[a[0], b[0]],
                lower_fraction=str(floor),
                lower_ppb=int(floor * 10**9),
            )
        )
    assert len(bounds) == 23
    return dict(
        release=source["release"],
        manifests=source["manifests"],
        ports_sha256=PORT_HASH,
        error=str(error),
        bounds=bounds,
    )


if __name__ == "__main__":
    print(
        json.dumps(comparison(json.loads((HERE / "record.json").read_text())), indent=2)
    )
