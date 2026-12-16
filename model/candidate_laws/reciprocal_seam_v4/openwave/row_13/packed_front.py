"""First four occupied ranks beyond an outward cut, with no tests in flight."""

import json
from math import prod
from pathlib import Path

from flint import arb, ctx

from . import front_gap

HERE = Path(__file__).parent
OUT = HERE / "packed_front.json"
CHECKS = {445: [(1, 0), (5, 4), (32, 7), (442, 100)], 328: [(5, 4), (32, 7)]}
UNIT = 10**12


def route():
    data = json.loads((HERE / "front_gap.json").read_text())
    sites = data["holders"][1:]
    priority = data["priorities"][1:]
    ready = [0] * len(sites)
    times = [0] * len(priority)
    for i in sorted(range(len(priority)), key=priority.__getitem__):
        ready[i] = ready[i + 1] = times[i] = 1 + max(ready[i : i + 2])
    assert len(sites) == 456 and max(times) == 7
    return data, sites, times


def front(times, start):
    assert times[start - 1 : start + 8] == [2, 3, 4, 2, 1, 4, 3, 2, 1]
    first = [0]
    for visit in reversed(times[:start]):
        first.append(first[-1] + 1 + (visit - 1 - first[-1]) % 7)
    return first


def chance(f, a, b):
    """Transfer given the field just outside a,b. Different stock labels."""
    g = arb.pi() / 4
    delta = arb((f + a) ** 2 - (f + b) ** 2) / 216
    w = (g * g + delta * delta).sqrt()
    return (g * w.sin() / w) ** 2


def factors(side):
    e, a, b = {"N": (0, 0, -3), "P": (-3, -3, 0)}[side]
    p = chance
    # The second b can reach the neighbour of the first in two transfers.
    second = p(e + 5 + a + b, 1, b) * p(e + 4 + a + b, 1, b)
    stays = 1 - (1 - second) * p(e + 4 + a, b, 1)
    load = p(e + 2, a, 1) * stays * p(e + 3 + a, 1, b) * p(e + 3, a, b)
    onward = prod(p(e + j, 0, stock) for j, stock in enumerate([1, 1, 1, b]))
    return load, onward


def floor(ball):
    return int(ball.floor().unique_fmpz())


def scaled(value):
    exponent = 0
    while value < UNIT // 10:
        value *= 10
        exponent += 1
    return [floor(value), -exponent]


def example(sites, first, start, d, gap):
    assert 0 <= gap < d <= start - 3
    raw = front_gap.followers(7, first[: d + 1])[d - gap]
    upper = (UNIT * raw + front_gap.ONE - 1) // front_gap.ONE
    assert upper < UNIT
    floors = {}
    for side in "NP":
        load, onward = factors(side)
        joint = load * onward ** (d + 3) * 5 / 9
        floors[side] = scaled(joint * (UNIT - upper) / UNIT)
    return dict(
        d=d,
        threshold=sites[start - d],
        count=first[d] + 21,
        gap=gap,
        conditional_failure_ceiling=upper,
        joint_floors=floors,
    )


def receipt():
    data, sites, times = route()
    with ctx.workprec(160):
        return dict(
            manifest=data["manifest"],
            companion=data["holders"][0],
            unit=UNIT,
            floor_convention="joint_floors are [integer, exponent] in base 10",
            factors={side: [floor(v * UNIT) for v in factors(side)] for side in "NP"},
            launches=[
                dict(
                    start=x,
                    holders=sites[x : x + 9],
                    readings=[
                        example(sites, front(times, x), x, d, g) for d, g in checks
                    ],
                )
                for x, checks in CHECKS.items()
            ],
        )


if __name__ == "__main__":
    print(json.dumps(receipt(), indent=2))
