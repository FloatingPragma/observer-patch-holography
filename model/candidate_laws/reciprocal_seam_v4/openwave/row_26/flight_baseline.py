"""Bound a signed four-write contrast with independent, binned return clocks."""

from fractions import Fraction as F
from hashlib import sha256
import json
from math import hypot, pi, sin
from pathlib import Path

from . import pair_rim as rim

OUT = Path(__file__).with_suffix(".json")
BEACONS = OUT.parent.parent / "row_27" / "centre_beacons.json"
SCALE = F(1, 16)  # supplied delay units per central optical tick
ARMS = (115, 40)
TARGETS = (45, 47)


def bounds(data):
    """Interval proof in double distances on observer 346's clock."""
    centre = data["centre"][1]
    assert centre == 127
    periods = {x["interval_counts"] for x in data["beacons"]}
    assert periods == {64}
    period = periods.pop()
    rate = F(period + 1, period - 1)
    bins = {frozenset(p["ports"]): p["both_counts"] for p in data["pairs"]}
    assert all(bins[frozenset((centre, j))] == 4 for j in ARMS + TARGETS)
    signs = {}
    for target in TARGETS:
        counts = [bins[frozenset((target, i))] for i in ARMS]
        assert sorted(counts) == [2, 4]
        signs[str(target)] = 1 if counts[1] < counts[0] else -1
    near = 2 * rate
    far = 3 / rate

    def lower(z):
        return far**2 - (4 - z) ** 2 - F(4, 3) * near**2

    assert far**2 > 7 and lower(3) > 0
    projection = min(lower(z) / (16 * z) for z in (3, 4))
    lo = min(lower(z) / (4 * z**3 * SCALE**2) for z in (3, 4))
    hi = 4 / (9 * SCALE**2)
    return dict(
        signs=signs,
        rate=str(rate),
        radius=[float(i * SCALE / 2) for i in (3, 4)],
        projection_floor=float(projection),
        shape_bounds=[float(lo), float(hi)],
    )


def transfer():
    g = pi / 4
    w = hypot(g, 8 / 108)
    p = (g * sin(w) / w) ** 2
    return (p * (1 - p)) ** 2 / 8


def report():
    data = BEACONS.read_bytes()
    receipt = json.loads(data)
    limits = bounds(receipt)
    source = rim.source(0)
    blank = float(rim.sky.signs(0)[0])
    price = source["E"]
    scale = blank**2 * price / (32 * rim.N**2)
    shifts = {}
    for name, k in (("four", transfer()), ("balanced", 1 / 256)):
        shifts[name] = dict(
            k=k, absolute_bounds=[k * scale * a for a in limits["shape_bounds"]]
        )
    return dict(
        scope="Conditional contrast. No shared light and pulse instrument.",
        beacon_sha256=sha256(data).hexdigest(),
        manifest_sha256=receipt["source"]["manifest_sha256"],
        reference_arms=list(ARMS),
        delay_per_tick=str(SCALE),
        N=rim.N,
        E=price,
        blank=blank,
        bounds=limits,
        shifts=shifts,
    )


if __name__ == "__main__":
    OUT.write_text(json.dumps(report(), indent=2, allow_nan=False) + "\n")
