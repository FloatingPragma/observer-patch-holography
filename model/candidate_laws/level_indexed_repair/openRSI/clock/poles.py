"""A rational Bernstein certificate for the 25 visibility settings. See POLES.md."""

from fractions import Fraction as Q
from math import comb, factorial, isqrt, prod

S = 10**15


class Box:
    """Closed intervals. Endpoints are integer multiples of 1/S."""

    def __init__(self, a, b):
        self.a, self.b = a, b

    @staticmethod
    def cast(x):
        if isinstance(x, Box):
            return x
        y = S * x
        return Box(y // 1, -((-y) // 1))

    def __add__(self, other):
        y = self.cast(other)
        return Box(self.a + y.a, self.b + y.b)

    __radd__ = __add__

    def __neg__(self):
        return Box(-self.b, -self.a)

    def __sub__(self, other):
        return self + (-other)

    def __rsub__(self, other):
        return -self + other

    def __mul__(self, other):
        y = self.cast(other)
        p = (self.a * y.a, self.a * y.b, self.b * y.a, self.b * y.b)
        return Box(min(p) // S, -((-max(p)) // S))

    __rmul__ = __mul__

    def root(self):
        return Box(isqrt(self.a * S), isqrt(self.b * S) + 1)


def angles():
    # Machin's formula. Alternating arctan tails after 14 terms.
    def atan(d):
        return sum(Q((-1) ** j, (2 * j + 1) * d ** (2 * j + 1)) for j in range(14))

    lo = 16 * atan(5) - 4 * (atan(239) + Q(1, 29 * 239**29))
    hi = 16 * (atan(5) + Q(1, 29 * 5**29)) - 4 * atan(239)
    assert 0 < lo < hi and hi - lo < Q(1, S)
    x = 2 * lo / 25
    assert 0 < x < Q(1, 3) and x**15 / factorial(15) < Q(1, S)

    def trig(m):
        t = sum((-1) ** (j // 2) * x**j / factorial(j) for j in range(m, 15, 2))
        return Box.cast(t) + Box(-2, 2)

    c, s = trig(0), trig(1)
    a, b = Box.cast(1), Box.cast(0)
    for _ in range(25):
        yield a, b
        a, b = a * c - b * s, a * s + b * c


def nodes():
    radical = Box.cast(70).root()
    small = ((35 - 2 * radical) * Q(1, 63)).root()
    large = ((35 + 2 * radical) * Q(1, 63)).root()
    high = (322 + 13 * radical) * Q(1, 9000)
    low = (322 - 13 * radical) * Q(1, 9000)
    roots = (-large, -small, Box.cast(0), small, large)
    weights = (low, high, Box.cast(Q(64, 1125)), high, low)
    assert large.b * 65 < 63 * S
    turns = list(angles())
    for j, (z, w) in enumerate(zip(roots, weights, strict=True)):
        radius = (1 - z * z).root()
        for k in range(5):
            cos, sin = turns[j + 5 * k]
            yield z, radius * cos, radius * sin, w


def times(a, b):
    out = [0] * (len(a) + len(b) - 1)
    for j, x in enumerate(a):
        for k, y in enumerate(b):
            out[j + k] += x * y
    return out


def power(a, n):
    v = [1]
    for _ in range(n):
        v = times(v, a)
    return v


def controls(a, n):
    """Power coefficients on [0,1] to degree-n Bernstein coefficients."""
    assert len(a) <= n + 1
    return [
        sum(x * Q(comb(i, j), comb(n, j)) for j, x in enumerate(a) if j <= i)
        for i in range(n + 1)
    ]


def azimuth(m, part):
    # Real/imaginary numerator of (1+i v)^(2m) (1+v^2)^(2-m).
    terms = times(
        [
            comb(2 * m, k) * (-1) ** (k // 2) if k % 2 == part else 0
            for k in range(2 * m + 1)
        ],
        power([1, 0, 1], 2 - m),
    )
    # Substitute v=(2t-1)/3.
    return controls(
        [
            sum(
                c * Q(comb(k, j) * 2**j * (-1) ** (k - j), 3**k)
                for k, c in enumerate(terms)
                if j <= k
            )
            for j in range(5)
        ],
        4,
    )


def polar(m, j):
    return controls(
        times(
            times(power([0, 2], m), power([1, 0, -1], j)), power([1, 0, 1], 4 - m - j)
        ),
        8,
    )


# Coefficients of 8 P_l, in ascending powers.
LEGENDRE = ((8,), (0, 8), (-4, 0, 12), (0, -12, 0, 20), (3, 0, -30, 0, 35))


def basis(m):
    for ell in range(m, 5):
        seq = [
            Q(c * factorial(k), 8 * factorial(k - m))
            for k, c in enumerate(LEGENDRE[ell])
            if k >= m
        ]
        factor = Q(
            (1 if not m else 2) * (2 * ell + 1) * factorial(ell - m), factorial(ell + m)
        )
        yield seq, factor


def kernels():
    """One 9 by 5 array per weighted kernel and a common denominator."""
    lat = {(m, j): polar(m, j) for m in range(3) for j in range(5 - m)}
    lon = {(m, r): azimuth(m, r) for m in range(3) for r in (0, 1)}
    out = []
    for z, x, y, w in nodes():
        grid = [[Box.cast(0) for _ in range(5)] for _ in range(9)]
        for m, (a, b) in enumerate(((1, 0), (x, y), (x * x - y * y, 2 * x * y))):
            az = [a * c + b * s for c, s in zip(lon[m, 0], lon[m, 1])]
            for seq, factor in basis(m):
                node = sum(c * prod([z] * j) for j, c in enumerate(seq))
                for r in range(9):
                    latitude = sum(c * lat[m, j][r] for j, c in enumerate(seq))
                    for t in range(5):
                        grid[r][t] += w * factor * node * latitude * az[t]
        out.append(grid)
    out.append([[Box.cast(a * b) for b in lon[0, 0]] for a in lat[0, 0]])
    return [
        [[v for g in out for v in (g[r][t].a, g[r][t].b)] for t in range(5)]
        for r in range(9)
    ]


def halve(line):
    # de Casteljau at 1/2. All children retain a common scale.
    left, right = [], []
    while line:
        left.append([a << (len(line) - 1) for a in line[0]])
        right.append([a << (len(line) - 1) for a in line[-1]])
        line = [[x + y for x, y in zip(a, b)] for a, b in zip(line, line[1:])]
    return left, right[::-1]


def verify(grid, start=0, depth=0):
    # At u=0 the kernels have alternating signs. Bound their sum at the pole.
    if depth == 0:
        a = grid[0][0]
        assert a[-2] > 0
        low = sum(a[2 * i] if i // 5 % 2 == 0 else -a[2 * i + 1] for i in range(25))
        high = sum(a[2 * i + 1] if i // 5 % 2 == 0 else -a[2 * i] for i in range(25))
        print("Pole bounds", low, a[-1], high, a[-2])
        assert low * 10**7 > 33222000 * a[-1] and high * 10**7 < 33222001 * a[-2]
    if (start + 1) * 8 <= 1 << depth and all(
        (a[2 * i] >= 0 if i // 5 % 2 == 0 else a[2 * i + 1] <= 0)
        for row in grid
        for a in row
        for i in range(25)
    ):
        return 1, 0, depth
    if all(
        a[-2] > 0
        and 10000 * sum(max(abs(a[2 * i]), abs(a[2 * i + 1])) for i in range(25))
        < 33222 * a[-2]
        for row in grid
        for a in row
    ):
        return 0, 1, depth
    assert depth < 12, (start, depth)
    results = []
    for k, half in enumerate(zip(*(halve(col) for col in zip(*grid)))):
        for quarter in zip(*(halve(row) for row in zip(*half))):
            results.append(verify(quarter, 2 * start + k, depth + 1))
    a, b, d = zip(*results)
    return sum(a), sum(b), max(d)


def check():
    stats = verify(kernels())
    print("Pole patches, other patches and maximum depth:", stats)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    check()
