"""Resolve propagation versus mirror waiting by two seams and one face."""

from collections import defaultdict
from fractions import Fraction as F
from hashlib import sha256
import json
from pathlib import Path

from . import rim_bearing as rim

OUT = Path(__file__).with_suffix(".json")
HOME, X, Y = 251, 257, 236


def trace(c, j, *, pulse=None, wait=0, gain=1, omit=None):
    """Raw flux, X and Y for an echo or a single unit kick after visit one."""
    q, p = defaultdict(F), defaultdict(F)
    if pulse is None:
        q[HOME] = F(1)
    rows, taps = [], []
    for n in range(1, 5):
        differences = defaultdict(F)
        for i, value in q.items():
            for k, sense in c.curl[i].items():
                if k != omit:
                    differences[k] += sense * value
        for k, value in differences.items():
            if value:
                for i, sense in c.sides[k]:
                    p[i] -= sense * value / 3
        for i, value in p.items():
            q[i] += value / (3 * c.areas[i])
        if pulse is None:
            # Store each flux reading as a linear feedback tap, no extra free steps.
            taps.append(p[j])
            if n > wait:
                q[j] += gain * taps[n - wait - 1]
        else:
            q[j] += F(n == pulse)
        rows.append((p[HOME], q[X] - q[HOME], q[Y] - q[HOME]))
    return rows


def observations(c, j, **settings):
    active = trace(c, j, **settings)
    blank = trace(c, j, gain=0, omit=settings.get("omit"))
    (p2, _, _), (p3, x3, y3), (p4, _, y4) = [
        [a - b for a, b in zip(u, v, strict=True)]
        for u, v in zip(active[1:], blank[1:], strict=True)
    ]
    return [p2, p3, x3, y3, p4, y4]


def neighbours(c, i):
    return {j for k in c.curl[i] for j, _ in c.sides[k] if i != j}


def run():
    c, _, _, src = rim.fr.sphere_input.build(False)
    raw = rim.OUT.read_bytes()
    ref = json.loads(raw)
    assert ref["source"] == src
    assert ref["contacts"]["251"][:2] == [[956, 696, 699, Y, 1], [959, 698, 699, X, -1]]
    first = neighbours(c, HOME)
    adjacent = {}
    for j in sorted(first):
        _, (a, u, _), (b, v, _), (_, _, y) = trace(c, j, pulse=1)
        if j == X:
            assert [r[2] for r in trace(c, X, pulse=1)] == [0, 0, 0, F(1, 486)]
            assert a == F(1, 3)
        else:
            # X3 = v m1 + u m2, P2 = a m1, P3 = b m1 + a m2.
            A, B = (v - u * b / a) / a, u / a
            assert abs(A) + abs(B) < 1
            adjacent[str(j)] = [str(A), str(B)]
    second = neighbours(c, X) - first - {HOME}
    assert second == {232, 255, 256}
    through_x = {}
    for j in sorted(second):
        _, _, (_, x, y), (_, _, later) = trace(c, j, pulse=2)
        assert x == F(1, 9)
        through_x[str(j)] = [str(y / x), None if y else str(later / x)]
    cases = {
        "near": observations(c, X, wait=2, gain=F(1, 81)),
        "far": observations(c, 255),
        "other": observations(c, 256),
        "cut": observations(c, 255, omit=888),
    }
    assert cases["near"] == cases["cut"] and cases["far"][:-1] == cases["near"][:-1]
    return dict(
        source=src,
        rim_bearing_sha256=sha256(raw).hexdigest(),
        adjacent_X3_from_P2_P3=adjacent,
        second_Y3_Y4_over_X3=through_x,
        columns=["P2", "P3", "X3", "Y3", "P4", "Y4"],
        readings={k: list(map(str, row)) for k, row in cases.items()},
        elapsed_proper_time=None,
    )


if __name__ == "__main__":
    print(json.dumps(run(), indent=2, allow_nan=False))
