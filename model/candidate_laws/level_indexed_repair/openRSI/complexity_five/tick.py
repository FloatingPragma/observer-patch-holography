"""Integer certificates for the three-state single tick on use five."""

from math import comb
from collections import Counter


class Poly(dict):
    def __add__(x, y):
        s = Poly(x)
        for k, v in poly(y).items():
            s[k] = s.get(k, 0) + v
        return s

    __radd__ = __add__

    def __neg__(x):
        return Poly({k: -v for k, v in x.items()})

    def __sub__(x, y):
        return x + (-y)

    def __rsub__(x, y):
        return -x + y

    def __mul__(x, y):
        s = Counter()
        for a, u in x.items():
            for b, v in poly(y).items():
                s[tuple(i + j for i, j in zip(a, b))] += u * v
        return Poly(s)

    __rmul__ = __mul__

    def __pow__(x, n):
        return x * x ** (n - 1) if n else poly(1)


def poly(y):
    return y if isinstance(y, Poly) else Poly({(0,) * 4: y})


def split(p, i, half):
    # Substitute x/2 or (1+x)/2, scaled by 2^degree.
    s = Counter()
    d = max(k[i] for k in p)
    for k, v in p.items():
        n = k[i]
        for j in range(0 if half else n, n + 1):
            s[k[:i] + (j,) + k[i + 1 :]] += v * comb(n, j) * 2 ** (d - n)
    return Poly(s)


def check(p, depth=0):
    # Project the unit cube to the positive orthant.
    z = p
    for i in range(4):
        s = Counter()
        d = max(k[i] for k in z)
        for k, v in z.items():
            for j in range(d - k[i] + 1):
                s[k[:i] + (j + k[i],) + k[i + 1 :]] += v * comb(d - k[i], j)
        z = s
    if min(z.values()) >= 0:
        return 1
    assert depth < 20
    return sum(check(split(p, (3 + depth) % 4, b), depth + 1) for b in (0, 1))


def main():
    a, b, c, t = [Poly({tuple(int(i == j) for j in range(4)): 1}) for i in range(4)]
    L = (1 - a) * (1 - b)
    H = (a + b) * (a * a + b * b)
    for U in (2 * (a + b) * L, (1 - b) * (1 - c) * (a + 2 * b + c), L):
        print("Two states before exit", check(1 - 4 * L * (1 - t) * (H + t * U)))
    L = L * (1 - c)
    H = a * a + b * b + c * c + a * b + b * c + c * a
    print(
        "Three states before exit",
        check(1 - 4 * L * (1 - t) * (H + t * (1 - b) * (1 - c))),
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
