"""Check held-out exclusion and feasible higher-turn exceptions."""

import json
from pathlib import Path

from . import affine_clock as c


def fits(f, q, sign, ns, t, eps):
    # Find a single price offset working for both endpoints of every turn interval.
    lo = max(
        sign * y + c.turns(n)[1] - t * (x + eps)
        for x, y, n in zip(f, q, ns, strict=True)
    )
    hi = min(
        sign * y + c.turns(n)[0] - t * (x - eps)
        for x, y, n in zip(f, q, ns, strict=True)
    )
    return lo <= hi


def test_four():
    data = json.loads(Path(c.__file__).with_suffix(".json").read_bytes())
    assert c.read() == data
    f, q = data["duration"], data["phases"]
    for name, sign, count, margin in [
        ("forward", 1, 7, 120000000),
        ("reverse", -1, 5, 106000000),
    ]:
        assert len(data[name]) == count
        for j, k, a, b, gap in data[name]:
            assert gap > margin
            assert fits(f[:3], q[:3], sign, [0, j, k], c.F(a + b, 2 * c.UNIT), c.D)
    assert fits(f, q, 1, [0, 12, 163, 173], c.F(6053, 5), 65000)


def test_turn_bounds():
    # Machin identity with alternating upper and lower rational sums.
    def atan_sum(x, n):
        return sum(c.F((-1) ** k, x ** (2 * k + 1) * (2 * k + 1)) for k in range(n))

    assert c.TURN[0] < c.UNIT * (32 * atan_sum(5, 10) - 8 * atan_sum(239, 3))
    assert c.TURN[1] > c.UNIT * (32 * atan_sum(5, 11) - 8 * atan_sum(239, 4))
