"""Extract the visit from a fork with arbitrary loading and test line mixtures."""

from fractions import Fraction as F
from hashlib import sha256
import json
from pathlib import Path

RAW = Path(__file__).with_name("fork_price.json")
EPS = F(1, 10**9)
CHORD = F(219, 1000)


def local(p, b, u, v):
    """Initial leaf and hub, then leaf after minus-i and plus-i on the leaf."""
    if abs(b - p) <= 2 * EPS:
        raise ValueError("An equal population test needs an independent crossing.")
    t = ((u + v) / 2 - p) / (b - p)
    return t, 1 - t * (1 + b / p) / 2, (u - v) / (4 * p)


def certify(row, minimum):
    p, b, u, v = row
    e = EPS
    t, x, y = local(*row)
    var = 1 - t - x * x - y * y
    dt = 2 * e / (abs(b - p) - 2 * e)
    dx = (1 + (b + e) / (p - e)) * dt / 2 + t * e * (1 + b / p) / (2 * (p - e))
    dy = e * (F(1, 2) + abs(y)) / (p - e)
    dv = dt + dx * (2 * abs(x) + dx) + dy * (2 * abs(y) + dy)
    assert dt < t < 1 - dt and p > e and var + dv >= 0
    missed = 2 * (var + dv) * (p + e) / ((1 - t - dt) * CHORD**2 * (minimum - e))
    return dict(
        crossing=float(t),
        crossing_error=float(dt),
        variance=float(var),
        variance_error=float(dv),
        other_weight_bound=float(min(F(1), missed)),
    )


def read():
    raw = RAW.read_bytes()
    data = json.loads(raw)
    out = dict(
        fork_price_sha256=sha256(raw).hexdigest(),
        eps=float(EPS),
        chord_floor=float(CHORD),
    )
    for key in ("registered", "changed"):
        bank = [
            [F(r[i], data["unit"]) for i in (1, 2, 7, 8)] for r in data[key]["lines"]
        ]
        floor = min(r[0] for r in bank)
        mixed = [(a + b) / 2 for a, b in zip(bank[0], bank[1], strict=True)]
        out[key] = dict(
            lines=[certify(r, floor) for r in bank], pooled=certify(mixed, floor)
        )
    return out


if __name__ == "__main__":
    print(json.dumps(read(), indent=2))
