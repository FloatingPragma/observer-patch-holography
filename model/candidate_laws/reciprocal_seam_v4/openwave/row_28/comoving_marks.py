"""Comoving direct paths tested by marks, with no remote clock calibration."""

from fractions import Fraction as F
from hashlib import sha256
import json
from math import acos, ceil, exp, log1p
from pathlib import Path

from ..row_27 import direct_marks as d

OUT = Path(__file__).with_suffix(".json")


def gaps():
    data = d.OUT.read_bytes()
    read = json.loads(data)
    starts = read["launches_per_sender"]
    for bank in read["groups"].values():
        faces = bank["faces"]
        assert len(bank["tags"]) == 12
        for row in bank["tags"]:
            i, j = [faces.index(row[key]) for key in ("sender", "receiver")]
            assert row["first"] == (6 if abs(i - j) == 2 else 3)
    return data, read["source"], starts


def delay(n, arc, H):
    # Closed spatial metric with a(tau) = 1.8 exp(H tau).
    if H == 0:
        return 1.8 * arc
    return -log1p(-1.8 * H * arc * exp(H * n)) / H


def margin(h):
    # Signs of the two intervals' difference by rational exponential bounds.
    def bounds(t):
        x = h * t
        assert 0 <= x < 1
        s = a = F(1)
        for i in range(1, 15):
            a *= -x / i
            s += a
        return s - a * x / 15, s

    lo, hi = bounds(10)
    left, right = bounds(21)
    a, b = bounds(33)
    return 1 - hi - right + a, 1 - lo - left + b


def run():
    raw, source, starts = gaps()
    assert set(range(0, 24, 6)) | {5, 21, 27} <= set(starts)
    eps = F(1, 20)
    c = 3 * (1 + eps) / (5 * (1 - eps))
    assert 2 * c * c < (1 - F(1, 24)) ** 2
    assert 4 * (1 - eps) > F(22, 7)
    assert margin(F(8293, 10**6))[1] < 0 < margin(F(8294, 10**6))[0]
    examples = []
    for h in (0.0, 0.001):
        for key, angle, bin_id in (
            ("side", acos(0.05**2), 3),
            ("diagonal", acos(2 * 0.05**2 - 1), 6),
        ):
            values = [delay(n, angle, h) for n in starts]
            assert all(ceil(t) == bin_id for t in values)
            examples.append(
                dict(rate_per_tick=h, route=key, delay_range=[min(values), max(values)])
            )
    return dict(
        source=source,
        direct_marks_sha256=sha256(raw).hexdigest(),
        if_direct_closed_unit_sphere=dict(
            fractional_time_allowance=0.05, conformal_span_exceeds=3.8
        ),
        if_exponential_exact_comoving=dict(excluded_at_and_above=0.008294),
        illustrative_controls=examples,
        measured_expansion=None,
        horizon_area=None,
    )


if __name__ == "__main__":
    print(json.dumps(run(), indent=2, allow_nan=False))
