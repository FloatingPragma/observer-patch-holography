"""One expanding chart for seven registered histories and one extra source.

Every per-write proper duration and every position is a proposed fit.
The measurements are the dependency thresholds of the registered histories.
"""

import json
from fractions import Fraction as F
from itertools import combinations
from math import comb

from ...openwave.row_26 import dimension_volume as volume
from ...openwave.row_28 import expansion
from . import cut_clock as clock
from .registration import digest

PANEL = expansion.archive.PANEL
LIMIT = 10**12
MARGIN = F(1, 5000)


def check(panel, horizon=LIMIT):
    n = panel["productive_ticks"]
    cap = max(n)
    D = panel["direct_records"]
    X = panel["extra_home"]
    a = X["arrivals"]
    x = volume.order.EMISSION
    p = volume.placement(530) + [volume.order.HOME]
    assert 0 < x < min(a) and cap < horizon
    shrink = F(cap**2, 2 * horizon)
    if shrink >= MARGIN:
        raise ValueError("The time error exceeds the margin")
    assert all(0 < t <= h for t, h in zip(a, n, strict=True))
    # For any possible source and receiver pair, compare the two
    # neighbouring integer gaps. The loss of conformal time over the
    # entire archive is smaller than every single threshold margin.
    pairs = []
    for i, j in combinations(range(8), 2):
        if j == 7:
            delay = a[i] - x
            assert delay - 1 > x
        else:
            delay = D[i][j]
            assert D[j][i] == delay
        square = F(volume.square(p[i], p[j]), 10**6)
        if not (delay - 1 + MARGIN) ** 2 < square < (delay - MARGIN) ** 2:
            raise ValueError("Threshold changed")
        pairs.append([i, j, delay, str(square)])
    # Count the earlier observer's reported predecessors of each
    # receiver event directly, independently of the archive total.
    total = 0
    for i, stop in enumerate(n):
        for j, last in enumerate(n):
            t = D[i][j] if i != j else 1
            first = max(0, min(last - t + 1, stop + 1))
            total += first * (first + 1) // 2 + (stop + 1) * max(0, last - t - stop)
    assert total == panel["record_order"]["ordered"]
    whole = 1 + sum(h + 1 for h in n)
    total += sum(h + 1 - i for h, i in zip(n, a, strict=True))
    # Plane obstruction. Compare a local wedge of angle strictly below
    # pi/3 at C. Monotonicity of the conformal increments suffices.
    d = D[0][4]
    assert all(D[i][0] == 1 and D[i][4] == d - 1 and a[i] == a[0] + 1 for i in [2, 3])
    assert D[2][3] == 2 and a[0] - 1 > 2 * d and a[4] + d <= n[0]
    earlier = a[0] - 1 - a[4]
    assert 0 < earlier < d
    cosine = F(earlier, d)
    slack = F(1, a[0] - 1)
    # f.u/|u| < |u|/(2r) <= slack on each of the delayed neighbours.
    assert slack < F(1, 2) and cosine - 2 * slack > F(1, 2)
    return {
        "positions_milli": p,
        "extra_time_index": x,
        "radius_at_least": horizon,
        "maximum_lag_loss": str(shrink),
        "strict_margin": str(MARGIN),
        "threshold_and_square": pairs,
        "events": whole,
        "causal_pairs": total,
        "incomparable_pairs": comb(whole, 2) - total,
        "axis_cosine_lower": str(cosine),
        "wedge_cosine_lower": str(cosine - 2 * slack),
    }


def make():
    panel = json.loads(PANEL.read_bytes())
    other = json.loads(expansion.RECORD.read_bytes())
    assert digest(PANEL) == expansion.PANEL_SHA == other["panel_sha256"]
    assert digest(clock.MANIFEST) == expansion.MANIFEST == other["manifest_sha256"]
    volume.order.check(panel)
    exact = check(panel)
    rows = other["receipts"]
    negative = expansion.bounds(panel, rows)
    return {
        "release": other["release"],
        "manifest_sha256": expansion.MANIFEST,
        "panel_sha256": digest(PANEL),
        "additional_sha256": digest(expansion.RECORD),
        "scope": "One chart of the induced order. Fixed comoving receiver positions and one proper unit per tick with aligned home epochs are supplied. Larger order tested separately.",
        "receivers": panel["offsets"],
        "productive_ticks": panel["productive_ticks"],
        "origin": panel["extra_home"],
        "fit": exact,
        "other_pair": rows,
        "obstruction": negative,
        "drift": expansion.clock_margin(),
        "extra_edges_control": expansion.control(panel, rows)["extra"],
    }


if __name__ == "__main__":
    print(json.dumps(make(), indent=1, allow_nan=False))
