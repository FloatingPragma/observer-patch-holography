"""Exact interval proof for the retained three-state word 01011."""

from fractions import Fraction as Q
from collections import Counter

X = Q(81, 256)
ONE = Q(1)
SL = [Q(i, 16) for i in range(26)]


def F(y, k):
    return y if y >= k else (y + k) ** 2 / (4 * k)


def rule(box):
    """Uppercase letters are upper endpoints, lowercase are lower endpoints."""
    (b, B), (t, T), (m, M), (z, Z) = box
    t = max(t, m)
    b = max(b, t)
    T = min(T, B)
    M = min(M, T * (1 - z))
    Z = min(Z, 1 - m / T)
    if b > B or t > T or m > M or z > Z:
        return "order"
    V = min(B * Z, T)
    c = Q(1, 4) if b <= Q(1, 2) else b * (1 - b)
    if F(V, 1 - z) <= X:
        return "return"
    a = 1 - X - t

    def K(s):
        return max(T + s * a, V + s * (1 - z), s, c + s * B)

    J = min(((1 - z) * K(s) - m) / s for s in SL[1:])
    if J < 0:
        return "one"
    for r in SL:
        if X + r * t >= max(
            min(T + r * a, F(T, r)),
            r,
            c + r * B,
            B * z + r * (1 - z),
            B * Z + r * (1 - Z),
        ):
            return "pair"
        y = M if r < B else m
        sc = min(y + r * (1 - z - y / B), M + r * J)
        if X + r * t >= max(max(ONE, r) * a, sc, c + r * B):
            return "zero"


def cover():
    assert Q(8, 27) < X
    todo = [[(X, ONE), (X, 1 - X), (X, 1 - X), (Q(0), ONE)]]
    count = Counter()
    while todo:
        box = todo.pop()
        result = rule(box)
        if result:
            count[result] += 1
            continue
        i = max(range(4), key=lambda i: box[i][1] - box[i][0])
        lo, hi = box[i]
        assert hi - lo > Q(1, 10**5), box
        mid = (lo + hi) / 2
        for half in ((lo, mid), (mid, hi)):
            todo.append(box[:i] + [half] + box[i + 1 :])
    assert count == {"return": 134, "zero": 127, "order": 32, "pair": 5}
    print("01011 at three states, closed boxes", sum(count.values()))


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    cover()
