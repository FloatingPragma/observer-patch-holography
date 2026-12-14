"""Work at fixed active sign. Infer bounds from the two guide calibration banks."""

import hashlib
from itertools import accumulate, combinations
import json
import math
from pathlib import Path

RAW = Path(__file__).parents[1] / "row_13" / "steer_gap.json"
EPS = 2e-6
DELTA = 0.019


def prices(side):
    """Integer pairs 108E before and after swapping holders 3,4."""
    sites = set(range(10))
    for positives in combinations(range(10), 6):
        for lowers in combinations(
            sorted(sites.difference(positives)), 2 if side == "N" else 1
        ):
            q = [int(i in positives) - 3 * int(i in lowers) for i in range(10)]
            cuts = list(accumulate(q, initial=-sum(q)))[1:]
            assert cuts[-1] == 0 and max(map(abs, cuts)) <= 6
            z = sum(f * f for f in cuts)
            yield z, z - cuts[3] ** 2 + (cuts[3] + q[4] - q[3]) ** 2


def bounds(side):
    pairs = list(prices(side))
    low = min(x for x, _ in pairs)
    # Both anticommutators with E-low/108 have least eigenvalue >= -.019.
    for x, y in pairs:
        a, b = x - low, y - low
        assert 2 * 10**6 * (a * a + b * b) <= (1000 * (a + b) + 216 * 19) ** 2
    return low, max(x for x, _ in pairs)


def certify(row, index, unit, low, high):
    def bank(vals):
        return (vals[j + index] / unit for j in (0, 4, 8))

    p = row["gap"][index] / unit
    o, v, u = bank(row["odd"][0])
    mu, e, f = bank(row["field"])
    c = (1 - 2 * p) * o + v - u
    de = 2 * (e - p * mu)
    assert abs(mu - e - f) < 2 / unit
    assert EPS < p < 0.01 and 0.1 < o < 0.2 and 0.1 < mu < 0.25
    k = c / (2 * o * (1 - o))
    top = (c + 4 * EPS) / (2 * (o - EPS) * (1 - o + EPS))
    assert 0 < c - 4 * EPS and k < top < 0.02
    gap = (p - EPS) * (1 - p + EPS) - top * (c + 4 * EPS) / 2
    # Includes exact null and passage with the fixed nominal k.
    residual = (4 + 2 * top) * EPS / 2
    lo = -2 * (o + EPS) * (mu + EPS - low / 108) - DELTA
    hi = 2 * (1 - o + EPS) * (mu + EPS - low / 108) + DELTA
    electric = [(de - 4 * EPS - top * hi) / 2, (de + 4 * EPS - top * lo) / 2]
    energy = [
        electric[0] - math.pi / 2 * residual,
        electric[1] + math.pi / 2 * residual,
    ]
    assert ((7 * (mu + EPS) + high / 108) / 24) < 0.16
    return dict(
        k=k,
        gap_lower=gap,
        sign_only_control=(c - 4 * EPS) / 2,
        odd_residual=residual,
        electric=electric,
        work=energy,
        held_work=[a / math.sqrt(2) for a in energy],
    )


def read():
    raw = RAW.read_bytes()
    data = json.loads(raw)
    assert data["layers"][3] == [3]
    out = dict(
        steer_gap_sha256=hashlib.sha256(raw).hexdigest(),
        manifest=data["manifest"],
        link=data["holders"][3:5],
        eps=EPS,
        delta=DELTA,
    )
    for side in ("N", "P"):
        low, high = bounds(side)
        out[side] = [
            certify(data[side][3][0], i, data["unit"], low, high) for i in range(2)
        ]
    return out


if __name__ == "__main__":
    print(json.dumps(read(), indent=2, allow_nan=False))
