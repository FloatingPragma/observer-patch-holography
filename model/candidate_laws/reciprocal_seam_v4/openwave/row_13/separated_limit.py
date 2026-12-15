"""Same terminal price, two tagged groups, free centre shifts and neutral ranks."""

from fractions import Fraction as Q
import json
from math import ceil
from pathlib import Path

from flint import arb, ctx
import numpy as np

from . import neutral_reach, shape_floor

OUT = Path(__file__).with_suffix(".json")
SIZES = (106, 223)
BRACKETS = {106: (710, 711), 223: (708, 709)}


def motion():
    # Directed charged hops in the relative graph. Swapping the lower
    # and a positive leaves the centre fixed and changes the lower rank.
    u, x, receipt = shape_floor.exact_data()
    ids = {tuple(t) + (i % 4,): i for i, t in enumerate(x)}
    for i, t in enumerate(x):
        assert u[i] == u[ids[(*(t[-1] - t[::-1]), 3 - i % 4)]]
    _, _, J, _, _ = shape_floor.shapes()
    i, j = J.nonzero()
    assert np.all(J.data == 1)
    hops = sum(
        int(u[a]) * int(u[b]) for a, b in zip(i, j, strict=True) if a % 4 == b % 4
    )
    assert 100 * hops < 615 * receipt["norm"]
    return hops


def neutral(n):
    with ctx.workprec(144):
        assert arb.pi() ** 2 < arb("9.87")
        f = [
            2 * (arb.pi() * (2 * j + 1) / (4 * n + 2)).cos() / arb(2 * n + 1).sqrt()
            for j in range(n)
        ]
        a = sum(f)
        z = (1 - sum(t**4 for t in f)) / 2
        assert a > 1 and z > arb(".49")
        h = [t * (a - t) / z.sqrt() for t in f]
        bounds = []
        for endpoint in BRACKETS[n]:
            u = arb(endpoint) / 1000
            v = (arb(12).sqrt() - (2 / z).sqrt() * (a * a - 1) * u) / (2 * a * a)
            w2 = 1 - u * u - v * v
            assert w2 > 0
            bounds.append(
                sum(
                    (u * j + arb(2).sqrt() * a * v * t) ** 2 + w2 * j * j
                    for j, t in zip(h, f, strict=True)
                )
            )
        assert bounds[0] > 4 and bounds[1] < 4


def report():
    holders, _ = neutral_reach.chart()
    out = dict(
        manifest=shape_floor.report()["manifest"], hop_product=motion(), trials=[]
    )
    for L in SIZES:
        neutral(L)
        W = L - 33
        left = L + 4
        right = 456 - left
        trial = dict(
            neutral_length=L,
            centre_width=W,
            root_in_thousandths=BRACKETS[L],
            empty_interval=[left, right - 1, holders[left], holders[right - 1]],
        )
        for side, base, order, mult in [
            ("N", 376592, 5, 1),
            ("P", 593823, 4, Q(100, 49)),
        ]:
            rate = 112200 * Q(987, 100)
            drift = rate * Q(615 * order, 3200 * W**2)
            upper = rate * mult / (2 * L + 1) ** 2
            trial[side + "_microprice_ceiling"] = ceil(base + drift + upper)
        out["trials"].append(trial)
    return out


if __name__ == "__main__":
    OUT.write_text(json.dumps(report(), indent=2) + "\n")
