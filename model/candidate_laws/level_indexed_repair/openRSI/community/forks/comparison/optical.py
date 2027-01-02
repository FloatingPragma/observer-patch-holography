"""Can the incoming triples at 33 and 38 share reciprocal optical signals?"""

from fractions import Fraction as F
from itertools import product
from math import isqrt
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
FRAMES = run_path(str(HERE / "frames.py"))
COLOURS = run_path(str(HERE / "colours.py"))
ACUTE = ("++", "++")
RATES = F(658, 1357), F(329, 703), F(658, 1357)


class Interval:
    """Closed rational interval. Only square roots require rounding."""

    def __init__(self, a, b=None):
        if isinstance(a, Interval):
            self.lo, self.hi = a.lo, a.hi
        else:
            self.lo, self.hi = F(a), F(a if b is None else b)
        assert self.lo <= self.hi

    def __neg__(self):
        return Interval(-self.hi, -self.lo)

    def __add__(self, y):
        y = Interval(y)
        return Interval(self.lo + y.lo, self.hi + y.hi)

    __radd__ = __add__

    def __sub__(self, y):
        return self + (-y)

    def __rsub__(self, y):
        return y + (-self)

    def __mul__(self, y):
        y = Interval(y)
        ends = [u * v for u in (self.lo, self.hi) for v in (y.lo, y.hi)]
        return Interval(min(ends), max(ends))

    __rmul__ = __mul__

    def __truediv__(self, y):
        y = Interval(y)
        if y.hi < 0:
            return (-self) / (-y)
        assert y.lo > 0
        return self * Interval(1 / y.hi, 1 / y.lo)

    def __rtruediv__(self, y):
        return Interval(y) / self

    def root(self):
        assert self.lo > 0
        s = 10**24

        def low(x):
            return isqrt(s * s * x.numerator // x.denominator)

        return Interval(F(low(self.lo), s), F(low(self.hi) + 1, s))

    def digits(self):
        n = self.lo * 10**8 // 1
        assert self.hi * 10**8 // 1 == n
        return n


def shape(f, g, q):
    # Put i at infinity. Rescale the two finite coordinates to unit separation.
    rr = f * g / (2 * q)
    u, v = rr * (2 - f) / f, rr * (2 - g) / g
    re = (1 + u - v) / 2
    return rr.root(), re, (u - re * re).root()


def survey(count, j, k):
    # Only local subsets of the three marks. The shared ray is bit 1.
    i = 1

    def p(*cols):
        return count[sum(1 << u for u in cols)]

    def size(a, b):
        return COLOURS["root"](p(a) * p(b) - p(a, b))

    x, y, z = size(i, j), size(i, k), size(j, k)
    assert min(x, y, z, p(i), p(i, j), p(i, j, k)) > 0
    gram = [[p(i), x, y], [x, p(j), z], [y, z, p(k)]]
    assert FRAMES["det"](gram) == p(i, j, k)

    def gap(dot, a, b):
        return Interval(*COLOURS["gap"](dot, p(a) * p(b)))

    data = {}
    for a, b in product((1, -1), repeat=2):
        f, g, q = gap(a * x, i, j), gap(b * y, i, k), gap(a * b * z, j, k)
        key = "".join("+" if c > 0 else "-" for c in (a, b))
        data[key] = shape(f, g, q)
    return data


def panel(count):
    return survey(count, 0, 2), survey(count, 3, 4)


def products(pair):
    left, right = pair
    return {(j, k): left[j][0] * right[k][0] for j in left for k in right}


def factor(x):
    assert x.lo > 1 or 0 < x.lo <= x.hi < 1
    return x if x.lo > 1 else 1 / x


def least(table):
    best = min(table, key=lambda k: table[k].lo)
    assert all(table[best].hi < a.lo for k, a in table.items() if k != best)
    return best, table[best]


def face(pair):
    # The local sky is one regular icosahedral face. Allow both handednesses.
    c = Interval(F(1, 5)).root()
    h, s, t = shape(1 - c, 1 - c, 1 - c)

    def choices(data):
        result = {}
        for signs, (radius, x, y) in data.items():
            for hand in (-1, 1):
                u, v = x - s, y - hand * t
                result[signs, hand] = (h * h + u * u + v * v).root() / radius
        return result

    left, right = map(choices, pair)
    cases = {(a, b): factor(left[a] * right[b]) for a in left for b in right}
    assert len(cases) == 64
    return least(cases)


def witness(first, second, signs):
    # Choose equal local frequency per turn for the existence test.
    a, b = signs
    p, q = products(first)[a], products(second)[b]
    h, k = F(1, 20), F(1, 4)
    ratios = tuple(r * h / k for r in RATES[:2])
    readings = []
    for n, height in enumerate((h, k)):
        _, x, y = first[n][a[n]]
        _, u, v = second[n][b[n]]
        if a == b == ("+-", "+-") and n == 1:  # Reverse survey handedness at 38.
            v = -v
        d = ((x - u) * (x - u) + (y - v) * (y - v)).root()
        m, z = ratios if n == 0 else tuple(1 / r for r in ratios)
        X, Y = p * m, q * z  # squared, D1 then D47
        radius = (X - height * height).root()
        other = (Y - height * height).root()
        # Strict circle intersection gives one common local sky.
        assert (radius - other).hi < d.lo and (other - radius).hi < d.lo
        assert d.hi < (radius + other).lo
        readings.append((2 * height * height / X, 2 * height * height / Y))
    return readings


def sub(u, v):
    return u[0] - v[0], u[1] - v[1]


def dot(u, v):
    return u[0] * v[0] + u[1] * v[1]


def cross(u, v):
    return u[0] * v[1] - u[1] * v[0]


def bounds(w, weights, reverse):
    """The open interval of delta with positive squared local sky scale."""
    u, v = sub(w[1], w[0]), sub(w[2], w[0])
    det = 2 * cross(u, v)

    def solve(m, n):
        return (m * v[1] - n * u[1]) / det, (n * u[0] - m * v[0]) / det

    d = solve(dot(u, u), dot(v, v))
    e = solve(weights[0] - weights[1], weights[0] - weights[2])
    a, b, c = dot(e, e), weights[0] - 2 * dot(d, e), dot(d, d)
    if reverse:
        a, c = c, a
    assert a.lo > 0 and c.lo > 0
    disc = b * b - 4 * a * c
    if disc.hi < 0 or b.hi < 0:
        return None
    root = disc.root()
    low, high = (b - root) / (2 * a), (b + root) / (2 * a)
    assert 0 < low.lo and low.hi < high.lo
    return low, high


def three(panels):
    hands = tuple(product((1, -1), repeat=2))
    result = {}
    for signs in products(panels[0]):
        prices = [products(p)[signs] for p in panels]
        for h, k in product(hands, repeat=2):
            if signs != ACUTE and (h, k) != ((1, 1), (1, 1)):
                continue
            intervals = []
            for j, hand in enumerate((h, k)):
                data = [p[j][signs[j]] for p in panels]
                w = [(x, s * y) for (_, x, y), s in zip(data, (1, *hand), strict=True)]
                weights = [
                    p * (1 / r if j else r) for p, r in zip(prices, RATES, strict=True)
                ]
                intervals.append(bounds(w, weights, j))
            if None in intervals:
                continue
            (a, b), (c, d) = intervals
            if b.hi < c.lo or d.hi < a.lo:
                continue
            # Strictly interlaced endpoints also certify every fixed b/a.
            assert (a.hi < c.lo and c.hi < b.lo and b.hi < d.lo) or (
                c.hi < a.lo and a.hi < d.lo and d.hi < b.lo
            )
            result[signs, h, k] = (prices[0] / prices[2]).digits()
    stable = (1, 1)
    assert result == {
        (("+-", "++"), stable, stable): 100160185,
        (("+-", "--"), stable, stable): 99789613,
        (ACUTE, (-1, 1), stable): 99945605,
    }, result
    print("D1, D47, F", result)
    return result


SCALE = 10**15


def rounded(x):
    n = (x.lo + x.hi) * SCALE // 2
    if SCALE * x.hi > n + 1:
        n += 1
    assert n - 1 <= SCALE * x.lo <= SCALE * x.hi <= n + 1
    assert max(abs(x.lo), abs(x.hi), F(abs(n), SCALE)) < 3
    return n


def grid(x):
    # A common rational grid keeps the cofactor denominators small.
    den = 10**22
    return Interval(F(x.lo * den // 1, den), F(-(-x.hi * den // 1), den))


def rows(panels, side):
    # Use the first survey handedness as reference independently at each end.
    data = []
    for j, panel_data in enumerate(panels):
        hands = (1,) if j == 0 else (1, -1)
        data.append(
            [
                (grid(r), (grid(x), h * grid(y)))
                for r, x, y in panel_data[side].values()
                for h in hands
            ]
        )
    prices = [1 / r if side else r for r in RATES + (F(329, 710),)]
    for row in product(*data):
        radii, w = zip(*row)
        u, v, z = (sub(x, w[0]) for x in w[1:])
        a, b, c = cross(v, z), cross(z, u), cross(u, v)
        co = (-(a + b + c), a, b, c)
        scale = sum(max(abs(x.lo), abs(x.hi)) for x in co)
        assert any(x.hi < 0 or x.lo > 0 for x in co)
        weights = [x / scale for x in co]
        n = sum(x * dot(y, y) for x, y in zip(weights, w, strict=True))
        m = tuple(
            rounded(x * y * z) for x, y, z in zip(weights, radii, prices, strict=True)
        )
        yield rounded(n), m, tuple(map(rounded, radii))


def four(panels):
    left, right = (list(rows(panels, j)) for j in range(2))
    assert len(left) == len(right) == 2048
    best = None
    for m, (a, b, c, d), (r, s, t, u) in left:
        m *= SCALE * SCALE
        for n, (e, f, g, h), (x, y, z, w) in right:
            first = a * x + b * y + c * z + d * w
            second = e * r + f * s + g * t + h * u
            delta = abs(m * n - first * second)
            if best is None or delta < best:
                best = delta
    # Inputs and rounded entries below 3. Two dot products each cost at most
    # 24/SCALE and are bounded by 36. Include 6/SCALE for the numerator product.
    lower = F(best, SCALE**4) - F(1734, SCALE)
    assert lower > F(1, 10**12)
    print("D1, D47, F, A47", len(left) * len(right), "lower bound", float(lower))
    return lower


def minimum_change(panels):
    # Stable signs and handedness. Each observer's simultaneous reflection
    # makes all four imaginary parts positive without changing the equations.
    for pair in product(panels[0][0], panels[0][1]):
        subset = [({pair[0]: p[0][pair[0]]}, {pair[1]: p[1][pair[1]]}) for p in panels]
        (ja, m, r), (jb, n, s) = [next(rows(subset, j)) for j in (0, 1)]
        a = [x * y for x, y in zip(m, s, strict=True)]
        b = [x * y for x, y in zip(r, n, strict=True)]
        # Units here are SCALE^4 for the determinant and SCALE^2 for each sum.
        gap = abs(ja * jb * SCALE * SCALE - sum(a) * sum(b)) - 1734 * SCALE**3
        ea, eb = abs(sum(a)) + 24 * SCALE, abs(sum(b)) + 24 * SCALE
        pa, pb = sum(map(abs, a)) + 24 * SCALE, sum(map(abs, b)) + 24 * SCALE
        tol = F(110 if pair == ACUTE else 20, 10**6)
        assert gap > tol * (ea * pb + eb * pa) + tol**2 * pa * pb
    print("stable signs and handedness require >20 ppm, all acute >110 ppm")


def flexible(panels):
    # Fixed acute/obtuse choices and fixed handedness. Only the relative
    # frequency conversion and the local sending directions can now change.
    signs = ("+-", "--")
    t = F(4, 5), F(7, 10)
    v = [p[0][signs[0]][1:] for p in panels]
    w = [p[1][signs[1]][1:] for p in panels]
    P = [products(p)[signs] for p in panels]
    prices = RATES + (F(329, 710),)

    def residual(height):
        X = [height + dot(sub(t, u), sub(t, u)) for u in v]
        Y = [p * p / x for p, x in zip(P, X, strict=True)]
        u, z, last = (sub(y, w[0]) for y in w[1:])
        det = 2 * cross(u, z)
        a, b = dot(u, u) + Y[0] - Y[1], dot(z, z) + Y[0] - Y[2]
        d = (a * z[1] - b * u[1]) / det, (b * u[0] - a * z[0]) / det
        assert (Y[0] - dot(d, d)).lo > 0
        ratios = [r * p / x for r, p, x in zip(prices, P, X, strict=True)]
        assert max(r.hi for r in ratios) / min(r.lo for r in ratios) < F(1003, 1000)
        return Y[0] + dot(last, last) - 2 * dot(last, d) - Y[3]

    lo, hi = F("0.3651496057"), F("0.3651496058")
    assert (residual(lo) * residual(hi)).hi < 0
    residual(Interval(lo, hi))
    print("varying b/a, max over min below 1.003")


def check():
    orig, _, last = FRAMES["check"]()
    for row, child, rate in zip(
        (orig, last), (F(1, 2), F(20, 47)), RATES[:2], strict=True
    ):
        assert row[1] == FRAMES["model"]((F(16, 41), F(13, 27), F(144, 329), child))
        assert 1 / (3 - F(144, 329) - child) == rate
    left, right = panel(orig[2]), panel(last[2])
    p, q = products(left), products(right)
    all_pairs = {(a, b): factor(p[a] / q[b]) for a in p for b in q}
    fixed = {(a, b): x for (a, b), x in all_pairs.items() if a == b}
    assert (len(all_pairs), len(fixed)) == (256, 16)
    cases = (least(all_pairs), least(fixed), ((ACUTE, ACUTE), fixed[ACUTE, ACUTE]))
    result = []
    for signs, change in cases:
        signals = witness(left, right, signs)
        worst = change * (RATES[0] / RATES[1])
        ratios = [factor(x / y) for x, y in signals]
        assert worst.digits() == max(x.digits() for x in ratios)
        if signs == (ACUTE, ACUTE):
            (a, b), (c, d) = signals
            assert (b / a).digits() == 104049723 and (c / d).digits() == 103173940
        result.append((change.digits(), worst.digits()))
        print(signs, "change, fixed turn units", result[-1])
    assert result == [
        (100032107, 103644172),
        (100289271, 103910623),
        (100423523, 104049723),
    ]
    regular = tuple(face(pair) for pair in (left, right))
    gaps = tuple(x.digits() for s, x in regular)
    assert gaps == (101203013, 100394185)
    print("regular face", [s for s, x in regular], gaps)
    dense = run_path(str(HERE / "dense.py"))
    fresh, extra = dense["check"](), dense["check_a"]()
    assert fresh[1] == FRAMES["model"](
        (F(383, 981), F(2883, 6208), F(144, 329), F(1, 2))
    )
    assert extra[1] == FRAMES["model"]((F(25, 64), F(17, 35), F(144, 329), F(19, 47)))
    assert 1 / (3 - F(144, 329) - F(19, 47)) == F(329, 710)
    panels = left, right, panel(fresh[2]), panel(extra[2])
    minimum_change(panels)
    flexible(panels)
    return result, gaps, three(panels[:3]), four(panels)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    check()
