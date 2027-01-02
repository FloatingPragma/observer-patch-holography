"""Sharp distortion bounds from the two delivered endpoint records alone."""

from fractions import Fraction as Q
from math import lcm
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
T = run_path(str(HERE / "three_replies.py"))
A = Q(85, 88)


def envelope(a, b, lo, hi):
    # a[i-1] is latest B known at A[i]. A runs at unit intervals.
    scale = lcm(lo.denominator, hi.denominator)
    small, large = int(scale * lo), int(scale * hi)
    y = [max(0, n) * scale for n in b]
    for k in range(1, len(y)):
        y[k] = max(y[k], y[k - 1] + small)
    for k in range(len(y) - 2, -1, -1):
        y[k] = max(y[k], y[k + 1] - large)
    assert all(small <= v - u <= large for u, v in zip(y, y[1:]))
    assert all(stamp <= 0 or y[i] >= scale * stamp for i, stamp in enumerate(b))
    assert all(stamp <= 0 or y[stamp - 1] <= scale * j for j, stamp in enumerate(a, 1))
    # Weak order only. A strictly ordered list perturbs ties below.
    return y


def strict_order(a, b):
    # Consume an event once its own predecessor and its carried mark exist.
    i = j = 0
    while i < len(a) or j < len(b):
        if i < len(a) and a[i] <= j:
            i += 1
        elif j < len(b) and b[j] <= i:
            j += 1
        else:
            raise AssertionError("cycle in the received marks")


def certify(a, b, factor):
    assert list(a) == sorted(a) and list(b) == sorted(b)
    strict_order(a, b)
    envelope(a, b, 1 / A, factor)
    envelope(b, a, 1 / factor, A)


def panel(row, r):
    _, start, *laps = row
    assert start == [121, 122] and len(laps) == 104
    k = r - 99
    a, b = [], []
    for j, (_, marks) in enumerate(laps):
        left = [q - start[1] - j * r for q in marks[0]]
        right = [q - start[0] - j * 198 for q in marks[1]]
        assert len(left) == 198 and len(right) == r
        assert right[k - 1] == 80 and left[167] == k + 85 and right[k + 96] == 191
        if j:
            assert right[0] == -1
        certify(left, right, Q(23, 12))
        a.extend(q + j * r for q in left)
        b.extend(q + j * 198 for q in right)
    assert all(b[j * r + k + 99] == 198 * j + 197 for j in range(103))
    certify(a, b, Q(29, 15))


def check():
    read = T["W"]["R"]["read"]
    extra = read(HERE / "rate_transfer.json.gz", T["M"]["EXTRA"])
    more = read(HERE / "three_replies.json.gz", T["DIGEST"])
    for rev, (key, c, d), (other, e, *_) in zip(
        (False, True), extra, more, strict=True
    ):
        assert key == other == [rev, 0, 0, 0, 113, 118]
        for row, r in [(c, 150), (e, 147), (d, 144)]:
            panel(row, r)
    for factor, prod, ratio, err in [
        (Q(23, 12), Q(1955, 1056), 13606, 15277),
        (Q(29, 15), Q(493, 264), 13665, 15488),
    ]:
        assert A * factor == prod > Q(ratio, 10000) ** 2
        assert prod > Q(100000 + err, 100000 - err) ** 2
    print("624 single purchases, 618 internal boundaries and 6 full blocks checked")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    check()
