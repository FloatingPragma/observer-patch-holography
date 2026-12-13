"""An affine price clock on the four low sweep lines, with arbitrary turn lifts."""

from fractions import Fraction as F
from hashlib import sha256
import json
from pathlib import Path

from ...research.free_records.box import cli

SOURCE = Path(__file__).parents[1] / "row_13" / "steady_floor.json"
UNIT = 10**9
TURN = (6283185307, 6283185308)
D, E = 100000, 10000
LIMIT = 1200


def turns(n):
    return (n * TURN[0], n * TURN[1]) if n >= 0 else (n * TURN[1], n * TURN[0])


def scan(f, q, sign):
    # Bound the lifts relative to line 0. All quantities except gain use billionths.
    assert max(q) - min(q) + 2 * E < TURN[0]
    assert LIMIT * (max(f) - min(f) + 2 * D) + max(q) - min(q) + 2 * E < 173 * TURN[0]
    assert all(y - x > 2 * D for x, y in zip(f, f[1:]))
    rows = [([0], F(0), F(LIMIT))]
    for j in (1, 2):
        new = []
        for ns, lo, hi in rows:
            for n in range(173):
                a, b = lo, hi
                for i, m in enumerate(ns):
                    u, v = turns(n - m)
                    w = sign * (q[j] - q[i])
                    a = max(a, F(w + u - 2 * E, f[j] - f[i] + 2 * D))
                    b = min(b, F(w + v + 2 * E, f[j] - f[i] - 2 * D))
                if a <= b:
                    new.append((ns + [n], a, b))
        rows = new
    for ns, a, b in rows:
        # Intersection of possible offsets, extrapolated to the fourth price.
        low = max(
            sign * (q[i] - q[3]) + turns(n)[0] + a * (f[3] - f[i] - 2 * D) - 2 * E
            for i, n in enumerate(ns)
        )
        high = min(
            sign * (q[i] - q[3]) + turns(n)[1] + b * (f[3] - f[i] + 2 * D) + 2 * E
            for i, n in enumerate(ns)
        )
        assert low <= high
        gap = min(max(low - turns(n)[1], turns(n)[0] - high) for n in range(-1, 174))
        yield [*ns[1:], int(a * UNIT), -int(-b * UNIT // 1), int(gap // 1)]


def read(mounted=False):
    raw = SOURCE.read_bytes()
    bank = json.loads(raw)
    assert bank["unit"] == UNIT
    f = bank["duration"][:4]
    q = bank["phases"]
    assert len(q) == len(f) == 4
    return dict(
        source_sha256=sha256(raw).hexdigest(),
        unit=UNIT,
        duration=f,
        phases=q,
        price_error=D,
        angle_error=E,
        max_gain=LIMIT,
        forward=list(scan(f, q, 1)),
        reverse=list(scan(f, q, -1)),
    )


if __name__ == "__main__":
    cli(read, __file__)
