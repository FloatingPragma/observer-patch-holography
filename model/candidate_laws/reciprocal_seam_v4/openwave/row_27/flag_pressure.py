"""Stationary six-holder sources preserving a local two-outcome flag."""

from fractions import Fraction as F
from itertools import product
import json
from pathlib import Path

from ..row_26 import six_radii as s

OUT = Path(__file__).with_suffix(".json")


def turns(pattern, parity):
    """Compressed turn indices on consecutive unflagged sites."""
    return {
        j - sum(pattern[:j])
        for j in range(parity, len(pattern) - 1, 2)
        if not pattern[j] and not pattern[j + 1]
    }


def sector(n, count):
    masks = [x for x in product(range(2), repeat=n) if sum(x) == count]
    k = n - count
    reached = {masks[0]}
    pending = list(reached)
    while pending:
        x = pending.pop()
        for j in range(n - 1):
            y = x[:j] + (x[j + 1], x[j]) + x[j + 2 :]
            if y not in reached:
                reached.add(y)
                pending.append(y)
    assert reached == set(masks)
    forced = set()
    if count:
        # Slide one hole through the first k+1 positions.
        holes = [
            (0,) * r + (1,) + (0,) * (k - r) + (1,) * (count - 1) for r in range(k + 1)
        ]
        for r in range(k - 1):
            a, b = (turns(x, 1 - r % 2) for x in holes[r : r + 2])
            assert a - b == {r} and b - a <= forced
            forced.add(r)
    return dict(
        flags=count,
        patterns=len(reached),
        block_size=2**k,
        forced_compressed_swaps=sorted(forced),
    )


def controls():
    # Each arm is a half mixture of n=0 and n=4. Use absolute odds.
    out = {}
    for sign in (1, -1):
        p4 = F(4, 15) + F(1 - sign, 30)
        o0, i0 = (F(1, 6), F(1, 6)) if sign == 1 else (F(1, 10), F(1, 5))
        p = (o0 + p4) / 2
        i = (i0 + p4) / 2
        out["plus" if sign == 1 else "minus"] = dict(
            pressure_4=str(p4),
            pressure_0=str(o0),
            central_odd_0=str(i0),
            pressure=str(p),
            central_score=str(2 * p + i),
            Q=str(14 * p + 2 * i),
            central_repeat=str((3 - i) / 4),
        )
    return out


def read():
    return dict(
        chart=s.chart(), sectors=[sector(6, j) for j in range(7)], pooled=controls()
    )


if __name__ == "__main__":
    print(json.dumps(read(), indent=2))
