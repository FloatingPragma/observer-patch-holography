"""Test what a nonnegative extended source would require on three regions."""

from fractions import Fraction as F
from hashlib import sha256
import json
from pathlib import Path

from ..row_26 import compact_action as m

OUT = Path(__file__).with_suffix(".json")


def bounds(rows, e):
    # Integers in millionths. The response per sign arm is linear in the
    # admixture. Independent signs average the two correlated cases.
    u = [r[2] - r[3] for r in rows]
    h = [F(r[2] + r[3], 2) for r in rows]
    small = rows[1][1] - e
    large = rows[2][1] + e
    k = F(small, large)
    assert 0 < k < 1
    # These signs are strict over the entire possible interval of radii.
    assert u[1] - u[0] > 4 * e and u[0] > 2 * e and u[2] < -2 * e
    assert h[2] - h[1] > 2 * e
    lower = (-u[2] - 2 * e + k * (u[1] - 2 * e)) / (h[2] + e - k * (h[1] - e))
    # For the x-only trial use the secant on the outer interval to
    # lower-bound total stress, in units of S_2/(K R_2).
    w = F(rows[2][0] - e, rows[1][0] + e)
    assert w > 1
    ratio = k * (w - k) / (1 - k * k)
    # Y weight inside R2 / total X weight is at most J_Y/J_X.
    # The upper envelope falls with R2/R3, hence take its minimum k.
    x2, x3 = rows[1][0] + e, rows[2][0] - e
    assert x3 > x2 > 0 and x2 * large < x3 * small
    limit = (large - k * small) / (x3 - k * x2)
    return dict(
        flat_y_inside_middle_over_x_total_maximum=[limit.numerator, limit.denominator],
        flat_total_factor_minimum=[ratio.numerator, ratio.denominator],
        error_millionths=e,
        maximum_radius_factor=[large, small],
        minimum_fractional_shell_reversal=[lower.numerator, lower.denominator],
    )


def run():
    raw = m.OUT.read_bytes()
    data = json.loads(raw)
    assert data["impulses"] == [[1, 0], [0, 1], [1, 1], [1, -1]]
    rows = data["slopes_millionths"]
    assert all(
        set(inner) < set(outer)
        for inner, outer in zip(data["faces"][:-1], data["faces"][1:], strict=True)
    )
    return dict(
        compact_action_sha256=sha256(raw).hexdigest(),
        source=data["source"],
        cap_sizes=list(map(len, data["faces"])),
        same_minus_opposite_millionths=[r[2] - r[3] for r in rows],
        if_common_nonnegative_kernel=[bounds(rows, e) for e in (110, 4110)],
        measured_radii=None,
        galactic_source=None,
    )


if __name__ == "__main__":
    print(json.dumps(run(), indent=2, allow_nan=False))
