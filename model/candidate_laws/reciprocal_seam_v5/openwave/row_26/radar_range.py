"""Two integral checks from three knots on one synthetic radar clock."""

import json
from fractions import Fraction as F
from itertools import product
from math import ceil, floor
from pathlib import Path

from . import radar

OUT = Path(__file__).with_suffix(".json")
N = radar.PER_MARK
PANELS = 32
UNITS = 10**9


def observe(ticks, delta=radar.TICK):
    """Only the first 64 range increments, in the registration of radar.json."""
    stride = radar.STRIDE
    if len(ticks) != 2 * N or not all(type(t) is int and 0 < t < stride for t in ticks):
        raise ValueError("Require two outward timelike segments.")
    step = radar.STEP
    ev = F(18, 100) * step**2 / 3 + 8 * delta / step
    ep = ev * (2 + ev)
    es = N * (3 * F(11, 100) ** 2 * step**3 / 4 + 8 * delta)
    v = [F(3 * ticks[0] - ticks[1], 2 * stride)]
    v += [F(3 * ticks[i - 1] - ticks[i - 2], 2 * stride) for i in (N, 2 * N)]
    p = [1 - w**2 for w in v]
    chunks = (ticks[:N], ticks[N:])
    widths = [
        sum(t * (stride**2 - t**2) for t in q) * radar.TICK / stride**2 for q in chunks
    ]
    ranges = [sum(q) * radar.TICK for q in chunks]
    return p, widths, ranges, ep, es


def integral(a, b, c, shift, direction):
    """Bound the integral of 1/(Q+shift) in normalized segment coordinates."""
    m = min(a, b) + shift - abs(c) / 4
    if m <= 0:
        raise ValueError("Quadratic not certified positive.")
    d2 = 2 * (abs(b - a) + abs(c)) ** 2 / m**3 + 2 * abs(c) / m**2
    nodes = (F(2 * i + 1, 2 * PANELS) for i in range(PANELS))
    mid = sum(1 / (a + (b - a) * u + c * u * (u - 1) + shift) for u in nodes)
    return mid / PANELS + direction * d2 / (24 * PANELS**2)


def quadratic_range(p, widths, ep, es):
    """Bound the first segment. Reverse the three endpoints to use the second."""
    a, b, d = p
    y, z = widths
    if min(y, z) <= es:
        raise ValueError("Cannot order the knots.")
    r = y / z
    c = (r * (d - b) - (b - a)) * r / (1 + r)
    ends = ((y - es) / (z + es), (y + es) / (z - es))
    # Vary the two occurrences of r and the two differences independently.
    radius = max(
        abs((s * (d - b + l) - (b - a + k)) * t / (1 + t) - c)
        for s, t in product(ends, repeat=2)
        for l, k in product((-2 * ep, 2 * ep), repeat=2)
    )
    error = ep + radius / 4
    return (
        (y - es) * integral(a, b, c, error, -1),
        (y + es) * integral(a, b, c, -error, 1),
    )


def residuals(ticks, delta=radar.TICK):
    """Quadratic minus measured on AB, measured minus quadratic on BC."""
    p, widths, ranges, ep, es = observe(ticks, delta)
    out = []
    for i in (0, 1):
        lo, hi = quadratic_range(p, widths, ep, es)
        lo -= ranges[i] + 4 * delta
        hi -= ranges[i] - 4 * delta
        out.append((lo, hi) if i == 0 else (-hi, -lo))
        p, widths = p[::-1], widths[::-1]
    return out


def report():
    raw = json.loads(radar.OUT.read_bytes())
    assert (
        raw["time_tick"] == radar.TICK and raw["midpoint_stride_ticks"] == radar.STRIDE
    )
    records = {}
    for name, case in raw["cases"].items():
        data = case["delta_rho_ticks"][: 2 * N]
        records[name] = [
            [floor(lo * UNITS), ceil(hi * UNITS)] for lo, hi in residuals(data)
        ]
    return {
        "scope": "Synthetic. First 64 radar.json increments only.",
        "panels": PANELS,
        "interval_unit": "1e-9 radar units, rounded out",
        "order": ["AB quadratic minus measured", "BC measured minus quadratic"],
        "intervals": records,
    }


if __name__ == "__main__":
    OUT.write_text(json.dumps(report(), indent=2) + "\n")
