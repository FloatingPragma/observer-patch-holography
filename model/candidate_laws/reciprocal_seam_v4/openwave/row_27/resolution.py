"""Exact optical and proper-clock margins for a seven-receiver control."""

from fractions import Fraction as F
from itertools import permutations
import json

from ..row_26.volume_glue import records

LENGTH = F(372735, 100)
SEP = F(87, 100)
STEM = F(65, 100)
ARM = F(637, 1000)
LIMIT = F(1, 100)


def squared(i, j):
    x = [F(0), STEM, STEM, STEM, LENGTH, LENGTH - SEP, LENGTH + SEP]
    m = sum(1 <= k <= 3 for k in (i, j))
    return (x[i] - x[j]) ** 2 + [0, 1, 3][m] * ARM**2


def read():
    d, panel, _ = records()
    D = panel["direct_records"]
    n = max(panel["productive_ticks"])
    margin = F(8, 100)
    u = LIMIT / (2 * LENGTH)
    delay = n * 2 * u / (1 - u)
    extra = F(max(map(max, D))) * ((1 + u) ** 3 / (1 - u) - 1)
    assert delay + extra < margin
    for i, j in permutations(range(7), 2):
        time = D[i][j]
        assert time >= 1
        assert (time - 1 + margin) ** 2 < squared(i, j) < (time - margin) ** 2
    # B is at twice C's isotropic radius, not twice its areal radius.
    z = (1 - u / 2) / (1 + u / 2) * (1 + u) / (1 - u)
    r = LENGTH * (1 + u) ** 2
    proper = LIMIT / r**2 * (1 + u) / (1 - u)
    count = panel["productive_ticks"][0] - D[0][4]
    # A discriminator on the same stationary receivers. Even allowing both
    # unknown epochs, a larger control fails the threshold test.
    reject = F(1)
    v = reject / (2 * LENGTH)
    alpha = (1 - v) / (1 + v) * (1 + v / 2) / (1 - v / 2)
    assert (1 - alpha) * count > 1
    return dict(
        manifest_sha256=d["manifest_sha256"],
        panel_sha256=d["panel_sha256"],
        receivers=d["receivers"],
        history_events=sum(panel["productive_ticks"]) + 7,
        ordered_pairs=42,
        max_count=n,
        margin=str(margin),
        admitted_mass_length=[0, float(LIMIT)],
        max_clock_change=float(delay),
        max_extra_travel=float(extra),
        outer_to_inner_rate=float(z),
        proper_inward_at_C=float(proper),
        C_versus_B_phase_slip=float(count * (1 - 1 / z)),
        rejected_mass_length=float(reject),
        rejected_slip=float((1 - alpha) * count),
    )


if __name__ == "__main__":
    print(json.dumps(read(), indent=2, allow_nan=False))
