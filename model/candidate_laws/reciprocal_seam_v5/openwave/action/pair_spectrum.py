"""Transfer a two-link action calibration to the other 350 World pairs."""

import json
from dataclasses import dataclass
from math import acos, sin, sqrt

from ..row_04 import pair_sites, pair_window


@dataclass(frozen=True)
class Pair:
    homes: tuple
    q: int
    long: bool
    p: float
    y: float
    p103: float
    p257: float
    copied: float


def observations():
    rows = []
    for site, a in zip(pair_sites.cases(), pair_window.samples(), strict=True):
        assert site["homes"] + site["charges"] == a[:4]
        assert site["loads"] == [1, 1] and site["flux"] == 0
        # Recover the class from the first and fifth opening clocks alone.
        times, xyz = site["times"], site["coords"]
        dt = [y - x for x, y in zip(*times, strict=True)]
        long = dt[0] == dt[4]
        assert abs(dt[0]) == 1 and dt == [dt[0]] * 4 + [dt[0] if long else -dt[0]] * 3
        for n, (a0, a1) in enumerate(zip(*xyz, strict=True)):
            assert [x - y for x, y in zip(a0, a1, strict=True)] == [
                2 * dt[0] * long,
                (1 + n % 2) * dt[0],
                dt[0],
            ]
        rows.append(
            Pair(
                tuple(a[:2]),
                abs(a[2] - a[3]),
                long,
                *(k / pair_window.N for k in a[4:]),
            )
        )
    return rows


def calibration(rows):
    return tuple(
        min((r for r in rows if not r.long and r.q == q), key=lambda r: r.homes)
        for q in (1, 4)
    )


def gap2(p, y):
    return acos(y / (2 * p) - 1) ** 2


def fit(first, last):
    low, high = (gap2(r.p, r.y) for r in (first, last))
    return sqrt((256 * low - high) / 255) / 2, sqrt((high - low) / 255)


def predict(g, chi, q, n):
    gap = sqrt((2 * g) ** 2 + (chi * q * q) ** 2)
    return (2 * g / gap * sin(n * gap / 2)) ** 2


def ratio2(p, y, q):
    """Squared electric/exchange ratio, independent of exposure or gap lift."""
    return (1 - y - (1 - 2 * p) ** 2) / (q**4 * p * p)


def report():
    rows = observations()
    first, last = calibration(rows)
    g, chi = fit(first, last)
    held = [r for r in rows if r not in (first, last)]
    k = ratio2(last.p, last.y, last.q)
    return {
        "calibration": [first.homes, last.homes],
        "g": g,
        "chi": chi,
        "held": len(held),
        "max_late": max(
            abs(predict(g, chi, r.q, n) - v)
            for r in held
            for n, v in ((103, r.p103), (257, r.p257))
        ),
        "min_copied": min(abs(predict(g, chi, r.q, 257) - r.copied) for r in held),
        "single_reference_ratio": sqrt(k),
        "max_second": max(
            abs(4 * r.p * (1 - r.p) - r.p**2 * k * r.q**4 - r.y)
            for r in rows
            if r != last
        ),
        "counts_and_relative_ranges": [
            [long, q, len(group), min(group), max(group)]
            for long in (False, True)
            for q in (1, 3, 4)
            for group in [
                [
                    sqrt(ratio2(r.p, r.y, q) / k)
                    for r in rows
                    if r.long == long and r.q == q
                ]
            ]
        ],
    }


if __name__ == "__main__":
    print(json.dumps(report(), indent=2))
