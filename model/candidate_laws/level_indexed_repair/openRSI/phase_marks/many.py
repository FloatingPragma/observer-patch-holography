"""Passive clock bound. All finite weight and energy certificates are rational."""

from fractions import Fraction as Q
from functools import cache
from math import ceil

C = Q(9, 10)
GRID = 10**7


def phi(k):
    return k / (k + C)


@cache
def weight(n):
    length = n - 5
    assert length >= 2
    # w[L] and w[L+1] are zero. Set w[-1] after computing w[0].
    w = {length: 0, length + 1: 0}
    step = [Q(0)] + [phi(k) - phi(k - 1) for k in range(1, length + 1)]

    def cost(j, m):
        return sum(step[k] * w[j + k] for k in range(m + 1, length - j))

    # Ceiling in units of 1/GRID. All stored numerators are integers.
    for j in reversed(range(length)):
        value = max(0, 2 * w[j + 1] - w[j + 2])
        for m in (j, j + 1):
            if m:
                value = max(
                    value, ceil((GRID * (length - j) - cost(j, m) * Q(1, 2)) / phi(m))
                )
        w[j] = value
    w[-1] = 2 * w[0] - w[1]
    # Independent lower certificate at both ends of every unit interval.
    for j in range(length + 1):
        assert w[j - 1] - w[j] >= w[j] - w[j + 1] >= 0
    for m in range(1, length + 1):
        for j in (m - 1, m):
            floor = phi(m) * w[j]
            for k in range(m + 1, length - j + 1):
                floor += (phi(k) - phi(k - 1)) * w[j + k] / 2
            assert floor >= GRID * (length - j)
    peak = Q(w[-1], GRID)
    area = peak / 2 + Q(sum(w[j] for j in range(length)), GRID)
    return length, area, peak


def bound(n, rho=Q(0)):
    """Lower bound in units of pi times the action unit. rho bounds 2 sqrt(error)."""
    assert isinstance(rho, (int, Q)) and 0 <= rho < 1
    length, area, peak = weight(n)
    return 2 * (n * length - area) / (n + 2 * peak * rho / (1 - rho))


def floor100(x):
    return int(x * 100)


def check():
    assert Q(22, 7) ** 2 < 10
    for n in (101, 102, 126, 127, 132, 133, 136, 137, 163, 164, 165, 166, 177):
        b = bound(n)
        assert 0 < b <= Q((n - 1) ** 2, n)
        assert b > Q(9, 10) * (n - 1)
        print(
            n,
            "labels, hundredths of pi, rounded down",
            floor100(b),
            floor100(bound(n, Q(1, 50))),
        )
    assert bound(177) > Q(16766, 100)
    assert bound(177, Q(1, 50)) > Q(15628, 100)
    assert bound(136) > 126
    assert bound(132) > 132 * Q(93, 100)
    assert bound(101) > 132 * Q(69, 100)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
