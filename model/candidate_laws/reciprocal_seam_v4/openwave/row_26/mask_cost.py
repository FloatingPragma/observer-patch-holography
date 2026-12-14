"""Two terminal snapshots bound the positive action of a common closed release."""

from fractions import Fraction as F
from hashlib import sha256
from itertools import product
from math import isqrt
from pathlib import Path
import json

OUT = Path(__file__).with_suffix(".json")
UNIT = 10**10
SHARE = F(177, 640)


def up(x, scale=UNIT):
    return -((-x * scale) // 1)


def root(x):
    n = isqrt(int(x * UNIT**2))
    return F(n + (n * n < x * UNIT**2), UNIT)


def masks(edges):
    """Count sharp outcomes by net transfers on a tree, including identical pairs."""
    words = list(product(range(3), repeat=5))
    counts = [0] * 32
    for w in words:
        for flags in product((0, 1), repeat=len(edges)):
            x = list(w)
            for i, move in zip(edges, flags, strict=True):
                if move:
                    x[i], x[i + 1] = x[i + 1], x[i]
            k = sum(1 << (4 - i) for i in range(5) if w[i] == x[i])
            counts[k] += 1
    return [F(t, sum(counts)) for t in counts]


def overlaps(p, q, e):
    """Upper trace moduli, each mask histogram within e in total variation."""
    support = [k for k in range(32) if p[k]]
    c = [root(q[k] / p[k]) / 2 for k in support]
    ell = [root(p[k] / q[k]) / 2 for k in support]
    h = sum(root(p[k] * q[k]) for k in support)
    tail = 1 - sum(q[k] for k in support)
    # min(c) could have rounded up by at most 1/(2 UNIT).
    return root(p[-1] + e), h + e * (max(c) - min(c) + F(1, UNIT) + max(ell)) + root(
        e * (tail + e)
    )


def limit(u, v):
    # Tangent at pi - 2 atan(.3). Round both constants outwards.
    action = SHARE * (2 * F(146419897, 10**8) - F(148252713, 10**8) * (u + v))
    assert action > 0
    cap = F(693147181, 10**9) / (40 * F(3141592653, 10**9))
    return dict(
        trace_upper=[up(u), up(v)],
        action_lower=int(action * UNIT),
        length_upper=up(cap / action),
    )


def run():
    raw = OUT.with_name("return_cost.json").read_bytes()
    old = json.loads(raw)
    assert old["chart"]["holders"] == [291, 290, 481, 483, 480]
    assert F(*old["share"]) == SHARE
    p, q = masks((0, 2)), masks((0, 2, 1, 3))
    for key, rates in (("A", p), ("BA", q)):
        assert [round(a * old["unit"]) for a in rates] == old["blank"][key]["matches"]
    # A separate proposed series resolving the initial word at either origin.
    fresh = (3 + 2 * root(F(2))) / 9
    return dict(
        unit=UNIT,
        return_sha256=sha256(raw).hexdigest(),
        manifest=old["chart"]["manifest_sha256"],
        mask_weights_3888=[
            [int(3888 * u), int(3888 * v)] for u, v in zip(p, q, strict=True)
        ],
        native=limit(*overlaps(p, q, F(0))),
        tv_001=limit(*overlaps(p, q, F(1, 1000))),
        separate_origins=limit(fresh, fresh),
    )


if __name__ == "__main__":
    print(json.dumps(run(), indent=2))
