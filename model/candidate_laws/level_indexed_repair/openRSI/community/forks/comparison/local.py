"""Reconstruct the 33--38 joint comparison from the two local reports."""

from collections import Counter
from fractions import Fraction as F
from itertools import product
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
FR = run_path(str(HERE / "frames.py"))
LEFT, S, RIGHT = (0, 2), 1, (3, 4)
TIPS = LEFT + RIGHT
ARM = {0: 96, 2: 0, 3: 35, 4: 37}


def strata(law):
    mass, left, right = Counter(), Counter(), Counter()
    for (h, k, i, j, u, v), p in law.items():
        s = (h == 38) - (k == 33)
        mass[s] += p
        left[s, h, i, j] += p
        right[s, k, u, v] += p
    return mass, left, right


def factor(law):
    mass, left, right = strata(law)
    for (h, k, i, j, u, v), p in law.items():
        s = (h == 38) - (k == 33)
        assert p * mass[s] == left[s, h, i, j] * right[s, k, u, v]
        if s == 1:
            assert right[s, k, u, v] * mass[0] == right[0, k, u, v] * mass[s]
        if s == -1:
            assert left[s, h, i, j] * mass[0] == left[0, h, i, j] * mass[s]


def join(local):
    # Inputs are the two three-link inclusion tables. Bit 2 is shared.
    assert set(local) == set(range(1, 8)) | {8, 10, 16, 18, 24, 26}
    p = 1 - local[2]
    out = {}
    for i, j in product((1, 4, 5), (8, 16, 24)):
        x0 = (local[i] - local[i | 2]) / p
        y0 = (local[j] - local[j | 2]) / p
        out[i | j] = local[i] * y0 + x0 * local[j] - x0 * y0
        out[i | j | 2] = out[i | j] - p * x0 * y0
    return out


def rival(law, target):
    # A legal coupling of the reports with the same two local tables.
    rows = {(i, v): (38, 35, i, 1, 0, v) for i, v in product((0, 1), repeat=2)}
    eps = min(law[z] for z in rows.values()) / 2
    changed = law.copy()
    for (i, v), z in rows.items():
        changed[z] += eps if i == v else -eps
    assert eps > 0 and strata(changed) == strata(law)
    marked = sum(
        p
        for z, p in changed.items()
        if all(row[i] for i, row in enumerate(FR["path"](z)))
    )
    assert marked == target + eps


def measured(law):
    # For a tip row and the shared column the signed count uses only
    # the local last door and a comparison of the shared bit.
    no = {(h, k, *z): p for (h, k, *z), p in law.items() if h != 38 and k != 33}
    column = {S: 1 - sum(no.values())}
    for i in TIPS:
        side = int(i in RIGHT)
        column[i] = (-1) ** side * sum(p for z, p in no.items() if z[side] == ARM[i])
    paths = {z: FR["path"](z) for z in law}
    K = [
        [sum(p * paths[z][i][j] for z, p in law.items()) for j in range(5)]
        for i in range(5)
    ]
    assert all(column[i] == K[i][S] == K[S][i] for i in column)
    return K


def audit(name, law, work, counted):
    factor(law)
    local = {m: p for m, p in counted.items() if not (m & 5 and m & 24)}
    mixed = join(local)
    assert len(mixed) == 18 and local | mixed == counted
    rival(law, mixed[31])
    H = (mixed[17] + local[18] + mixed[20]) / local[16]
    print(name, "18 mixed predictions, five marks", mixed[31], "mean given 37", H)
    # These are the independently checked losses per call in frames.py.
    q = {0: F(25, 41), 2: F(14, 27), 3: F(185, 329)}
    q[4] = F(1, 2) if name == "D1" else F(27, 47)
    Q, P = (sum(q[i] for i in side) for side in (LEFT, RIGHT))
    D = Q + P + Q * P
    K = measured(law)
    a = local[2]
    assert a == K[S][S] == (Q + P) / D
    assert (K == work) == (name != "D2")
    for i, j in product(LEFT, RIGHT):
        x, y = K[i][S], -K[j][S]
        assert x == P * q[i] / D and y == Q * q[j] / D
        assert K[i][j] == K[j][i] == x * y / (1 - a)
        assert K[i][j] + x * y / a == x * y / (a * (1 - a))
    return K, q


def wedge(z, t, side):
    i, j = side
    return z[i] * t[j] - z[j] * t[i]


def grant(first, last):
    K, q = first
    M, r = last
    a, b = K[S][S], M[S][S]
    d = [[M[i][j] - K[i][j] for j in range(5)] for i in range(5)]
    v = [d[i][S] / (b - a) for i in range(5)]
    assert all(d[i][j] == v[i] * v[j] * (b - a) for i, j in product(range(5), repeat=2))
    print("signed change 96 by 37", d[0][4])
    # Forecast using 96's change, the shared frequency, the old reading
    # at 37 and the two losses per call there.
    change = (M[0][S] / b - K[0][S] / a) / q[0]
    forecast = b * r[4] * (K[4][S] / (a * q[4]) + change)
    assert forecast == M[4][S] == -F(236061, 1292065)
    assert b * (K[4][S] / a + q[4] * change) != forecast
    print("common change", change, "signed 37 by shared", forecast)
    raw = {i: M[i][S] / b - K[i][S] / a for i in TIPS}
    normalized = {i: M[i][S] / (b * r[i]) - K[i][S] / (a * q[i]) for i in TIPS}
    assert set(normalized.values()) == {change} and change > 0
    assert not wedge(q, raw, LEFT) and wedge(q, raw, RIGHT)
    gain = M[4][S] * K[3][S] / (K[4][S] * M[3][S])
    assert gain == r[4] / q[4] == F(54, 47)
    for work, loss in first, last:
        Q, P = (sum(loss[i] for i in side) for side in (LEFT, RIGHT))
        D = Q + P + Q * P
        assert all(v[i] == -loss[i] / Q for i in LEFT)
        assert all(v[i] == (D * (i == 4) - (1 + Q) * loss[i]) / Q for i in RIGHT)
        axis = {i: abs(work[i][S]) for i in TIPS}
        tilt = {i: v[i] - work[i][S] / work[S][S] for i in TIPS}
        fixed = {i: normalized[i] * loss[i] for i in TIPS}
        assert wedge(axis, tilt, LEFT) == 0 and tilt[0]
        assert wedge(axis, tilt, RIGHT) == loss[3] == F(185, 329)
        assert all(wedge(axis, fixed, side) == 0 for side in (LEFT, RIGHT))
    print("raw transverse determinants", 0, loss[3], "relative gain at 37", gain)
    return change, forecast, gain


def check(native=False):
    data = FR["check"](native)
    first, original, last = (
        audit(name, *row) for name, row in zip(("D1", "D2", "D47"), data, strict=True)
    )
    assert original[0][3][4] - original[0][4][3] == F(2356, 1292065)
    return grant(first, last)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    check("--acquire" in sys.argv)
