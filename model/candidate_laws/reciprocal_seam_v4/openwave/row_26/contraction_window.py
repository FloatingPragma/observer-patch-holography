"""Reverse the long timing comparison on the seven registered v4 journals."""

from fractions import Fraction as F
from hashlib import sha256
import json
from pathlib import Path

from ..row_28 import scale_window as sw

OUT = Path(__file__).with_suffix(".json")


def brackets(panel):
    d = panel["direct_records"][0][4]
    end, last = (panel["productive_ticks"][i] for i in (0, 4))
    assert d == panel["direct_records"][4][0]
    assert 0 < d < end - d + 1 <= last
    assert 2 < end - 2 * d + 2 < 2 * d < end
    return [[0, d, 2 * d], [end - 2 * d + 2, end - d + 1, end]]


def floor(stops, j, k):
    (_, _, right), (left, _, end) = stops
    assert end - left == right - 2
    q = min(j - 2, left - 2, end - k)
    if q <= 0 or j >= k:
        raise ValueError("two interior stops required")
    return F(q, q + 2)


def ramp(panel, increment):
    # f=1 until 9999, then a linear rise to 1+increment at 10000.
    # Twice the denominator keeps every conformal interval integral.
    n, m = increment.as_integer_ratio()
    scale = 2 * m
    ticks = panel["productive_ticks"]
    end = ticks[0]
    times = [scale * i + n * max(0, 2 * i - 19999) for i in range(end + 1)]
    (_, _, right), (left, _, _) = brackets(panel)
    early, late = times[right], times[end] - times[left]
    witness = []
    if late < early:
        # Fit each C-to-remote arm, with independent remote clock and distance.
        for i, last in enumerate(ticks[1:], 1):
            h = panel["direct_records"][0][i]
            assert h == panel["direct_records"][i][0] and 0 < last <= end
            # Four times distance = shortest 2h span + longest 2(h-1) span.
            d4 = times[2 * h] + times[end] - times[end - 2 * h + 2]
            witness.append(d4)
            previous = None
            for b in range(last + 1):
                lo = 4 * times[min(end, b + h - 1)] - d4
                hi = 4 * times[max(0, b - h + 1)] + d4
                if b >= h:
                    lo = max(lo, 4 * times[b - h] + d4)
                if b + h <= end:
                    hi = min(hi, 4 * times[b + h] - d4)
                assert lo < hi and (previous is None or previous < lo + hi)
                previous = lo + hi
    return dict(
        inverse_scale_rise=str(increment),
        early=str(F(early, scale)),
        late=str(F(late, scale)),
        star_distances=[str(F(v, 4 * scale)) for v in witness],
    )


def bearings(stops):
    # Reuse only the local angular estimates in the earlier drift check.
    old = sw.e.read()
    (_, _, h), (left, _, end) = stops
    upper = F(h, end - left)
    n = old["obstruction"]["common_N3"]
    j = n - 1
    lower = (h - (h - j) * upper) / j
    assert n == 2938 and n + 1 < left
    assert lower > F(995, 1000) and upper < F(1014, 1000)
    return dict(
        homes_sha256=sha256(sw.e.RECORD.read_bytes()).hexdigest(),
        increment_lower=str(lower),
        increment_upper=str(upper),
        incompatible_angular_upper=old["drift"]["strict_upper"],
    )


def read():
    panel = sw.records()
    stops = brackets(panel)
    a = floor(stops, 4000, 10000)
    return dict(
        manifest_sha256=sw.e.MANIFEST,
        panel_sha256=sw.e.PANEL_SHA,
        receivers=panel["offsets"],
        C_B_C=stops,
        counts=[4000, 10000],
        scale_ratio_above=str(a),
        comoving_volume_ratio_above=str(a**3),
        ramps=[ramp(panel, F(i, 100000)) for i in (50, 51)],
        flat_exact_order=bearings(stops),
        measured_volume_ratio=None,
    )


if __name__ == "__main__":
    print(json.dumps(read(), indent=2))
