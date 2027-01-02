"""Exclude every other real two-point weighting, using integer quadratics."""

from pathlib import Path
from runpy import run_path
from itertools import pairwise

R = run_path(str(Path(__file__).with_name("read.py")))
N, mask = 108, (1 << 108) - 1


def moments(x, y, k):
    # 108 times the centred product sum of a*1_{Q=1} + b*1_{Q=4}.
    u, v = x & mask, y & mask
    m, n = u.bit_count(), v.bit_count()
    out = []
    for j in range(k + 1):
        out.append(
            (
                N * (u & x).bit_count() - m * m,
                N * ((u & y).bit_count() + (v & x).bit_count()) - 2 * m * n,
                N * (v & y).bit_count() - n * n,
            )
        )
        x >>= 1
        y >>= 1
    return out


def impossible(forms, last=False, depth=0):
    # Each triple is p0(1-t)^2 + 2p1 t(1-t) + p2 t^2 on this interval.
    unresolved = []
    for a, b, c in forms:
        if a < 0 and b <= 0 and (c < 0 or (last and c == 0)):
            return True
        if min(a, b, c) < 0:
            unresolved.append((a, b, c))
    if not unresolved or depth >= 16:
        return False
    # Bisect using integer coefficients scaled by four. If the rightmost
    # endpoint is allowed, only the right child can contain that exception.
    return impossible(
        ((4 * a, 2 * (a + b), a + 2 * b + c) for a, b, c in unresolved),
        False,
        depth + 1,
    ) and impossible(
        ((a + 2 * b + c, 2 * (b + c), 4 * c) for a, b, c in unresolved), last, depth + 1
    )


def excluded(forms, allow_equal):
    # (a,b)=(1,x) or (x,1), x=2t-1 in [-1,1].
    return impossible(
        ((a - b + c, a - c, a + b + c) for a, b, c in forms), allow_equal
    ) and impossible(((a - b + c, c - a, a + b + c) for a, b, c in forms), allow_equal)


def screen(h):
    # Necessary conditions from lambda^j(1-lambda)^r and lambda^j(u-v*lambda)^2.
    q = [h[-1]]
    diff = h
    for _ in range(3):
        diff = [(a - x, b - y, c - z) for (a, b, c), (x, y, z) in pairwise(diff)]
        q.extend(diff[1:])
    if excluded(q, False):
        return False
    for u, v in (
        (1, 2),
        (2, 3),
        (1, 3),
        (3, 4),
        (1, 4),
        (1, 5),
        (4, 5),
        (5, 6),
        (1, 10),
    ):
        for j in range(len(h) - 2):
            q.append(
                tuple(
                    u * u * x - 2 * u * v * y + v * v * z
                    for x, y, z in zip(*h[j : j + 3])
                )
            )
    if excluded(q, False):
        return False
    # The only possible exception is a=b. It is checked independently.
    assert excluded(q, True)
    assert [sum(t) for t in h] == [2772] + [180] * 9
    return True


def audit():
    target = sum(
        R["BITS"][R["edge"](x, y)] for c in R["EXAMPLE"] for x, y in pairwise(c + c[:1])
    )
    for seed, tour in R["tours"]():
        found = [
            s for s, x, y in R["loops"](tour) if screen(moments(x, y, len(tour) - 109))
        ]
        assert found == ([target] if seed == 1744 else [])
        print(seed, "supports admitting a nonconstant two-point weighting", len(found))


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    audit()
