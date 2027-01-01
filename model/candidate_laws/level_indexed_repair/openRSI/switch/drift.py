"""Two different preparations and the exact cost of a shift. python3 -IBS drift.py"""

from collections import Counter
from itertools import product
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
TRANSFER = run_path(
    str(run_path(str(HERE / "contact.py"))["LOOP"] / "local/transfer/read.py")
)


def l1(a, b):
    return sum(abs(a[k] - b[k]) for k in set(a) | set(b))


def minimum(t, lower, upper, zero, one):
    gap = max(0, min(one, t - zero) - upper, lower - max(one, t - zero))
    return abs(t - zero - one) + 2 * gap


def panel():
    # Deliberately use only x=0 on the registration with 75.
    source = next(iter(TRANSFER["load"]().values()))["0"]
    joint, left, right = Counter(), Counter(), Counter()
    witnesses = {}
    for key, row in source.items():
        r, a, b = TRANSFER["dates"](row, 0)
        x, w = a - r - 1, b - a
        assert int(key.split("/")[-2]) == x
        witnesses.setdefault((r, x, w), key)
        reports = TRANSFER["reports"]
        R, Q = [reports(row["16/" + peer]["events"]) for peer in ("29", "75")]
        left[R[91], R[92] - R[91] - 1] += 1
        joint[a, b] += 1
        if not x:
            diff = tuple(Q[i] - Q[87] for i in (89, 92, 94))
            i, j, k = diff
            origin = 239 + (i >= 6)
            wait = int(not ((i, j) == (6, 11) or (j <= 10 and k == 16)))
            right[origin, wait] += 2
    assert len(witnesses) == 8 and left.total() == right.total() == joint.total() == 72
    return left, right, joint


def check():
    left, right, joint = panel()
    origins = (239, 240)
    limits = []
    for r in origins:
        lo, mid, hi = (left[r, k] for k in range(3))
        limits.append(range(hi, hi + mid + 1))
    assert [len(x) for x in limits] == [17, 21]
    near = []
    for values in product(*limits):
        q, dates = Counter(), Counter()
        for r, z in zip(origins, values, strict=True):
            l, m, h = (left[r, k] for k in range(3))
            t = l + m + h
            q[r, 1], q[r, 0] = z, t - z
            for (x, w), n in zip(
                product(range(2), repeat=2), (l, z - h, t - l - z, h), strict=True
            ):
                assert n >= 0
                dates[r + 1 + x, r + 1 + x + w] += n
        assert l1(dates, joint) == l1(q, right)
        if l1(q, right) <= 2:
            near.append(dates)
    assert len(near) == 5 and joint in near
    waits = [sum(n for (a, b), n in d.items() if a < b) for d in near]
    assert sorted(waits) == [59, 59, 60, 61, 61]
    print("R uses both x values, Q only x=0. Predicted dates", sorted(joint.items()))
    print("357 hidden splits, five within one replacement:", sorted(waits))

    # All group marginals through six units, including unequal group sizes.
    for t in range(7):
        for l, h in product(range(t + 1), repeat=2):
            if l + h > t:
                continue
            for zero, one in product(range(7), repeat=2):
                direct = min(
                    abs(z - one) + abs(t - z - zero) for z in range(h, t - l + 1)
                )
                assert direct == minimum(t, h, t - l, zero, one)
    # No wait seen in Q while two R copies already have both extras.
    assert minimum(6, 2, 5, 6, 0) == 4


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    check()
