"""How far can the light cones move while preserving the entire fitted order?"""

import json
from math import comb
from . import curvature

# Integer constants bound all geometries, independently of any fit parameters.
BAND = 5000
RATE = 10_000_000


def certify(chart, band=BAND):
    """Every speed 1/a(t,x) with |a-1| <= 1/band gives the same finite order.

    This uses a common time function in a convex cylinder, with paths contained
    there. Each ordered pair admits a straight causal segment even at the slowest
    speed. The fastest possible signal cannot connect any remaining pair.
    """
    if band <= 1:
        raise ValueError("nonpositive lower scale")
    scale = chart["grid"]
    coords = chart["coordinates"] + [[i * scale, 0, 0, 0] for i in range(1, 851)]
    if not len(coords) == chart["total"] or not all(
        -50 * scale < t < 900 * scale and sum(v * v for v in x) < (60 * scale) ** 2
        for t, *x in coords
    ):
        raise ValueError("outside chart")
    counts = [0, 0]
    margins = [None, None]
    for i, (t, x, y, z) in enumerate(coords):
        for j, (s, u, v, w) in enumerate(coords[:i]):
            r2 = (x - u) ** 2 + (y - v) ** 2 + (z - w) ** 2
            dt2 = (t - s) ** 2
            ordered = int(dt2 > r2)
            delta = band**2 * dt2 - (band + 2 * ordered - 1) ** 2 * r2
            gap = delta if ordered else -delta
            if gap <= 0:
                raise ValueError(f"insufficient separation {j} {i}")
            counts[ordered] += 1
            if margins[ordered] is None or gap < margins[ordered][0]:
                margins[ordered] = [gap, j, i]
    if sum(counts) != comb(chart["total"], 2):
        raise ValueError("incomplete pairs")
    return dict(
        incomparable=counts[0], directed=counts[1], minimum_integer_slack=margins
    )


def alternatives(rate=RATE, band=BAND):
    # Uniform rational inequalities for |h| <= 1/rate. For the power 2/3
    # raise both sides to the third power. For power 2 compare directly.
    for slope, power in [(3, 3), (1, 1)]:
        delta = slope * max(53 + 50, 900 - 53)
        if delta >= rate or not (
            (band - 1) ** power * rate**2 < band**power * (rate - delta) ** 2
            and band**power * (rate + delta) ** 2 < (band + 1) ** power * rate**2
        ):
            raise ValueError("outside cone budget")
    return dict(band_denominator=band, absolute_h_denominator=rate)


def report():
    tag = curvature.report()["chart"]
    chart = json.loads((curvature.HERE / "route.json").read_bytes())
    summary = certify(chart)
    claim = json.loads((curvature.HERE / "verified.json").read_bytes())["verified"][
        "route"
    ]
    for name in ("incomparable", "directed"):
        if summary[name] != claim[name]:
            raise ValueError("different order")
    return dict(chart=tag, **alternatives(), **summary)


if __name__ == "__main__":
    print(json.dumps(report(), indent=1))
