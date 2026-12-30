"""Test three-dimensional spherical and hyperbolic shortest-path distances by ball arithmetic."""

from fractions import Fraction as F
from itertools import combinations
from pathlib import Path
from runpy import run_path

from flint import arb, arb_mat

HERE = Path(__file__).resolve().parent
R = run_path(str(HERE / "read.py"))
PLANAR = run_path(str(HERE.parents[1] / "approach/curvature/read.py"))
ball = PLANAR["ball"]
intervals = PLANAR["intervals"]


def lengths(squared, n):
    d = {
        e: ball(s).sqrt()
        for e, s in zip(combinations(range(n), 2), squared, strict=True)
    }
    d.update({(j, i): v for (i, j), v in list(d.items())})
    return d


def training(d, hyp):
    sites = range(5)

    def tail_bound():
        def gap(q):
            a, b, c, e = q
            sums = sorted(
                [
                    float(d[a, b] + d[c, e]),
                    float(d[a, c] + d[b, e]),
                    float(d[a, e] + d[b, c]),
                ]
            )
            return sums[2] - sums[1]

        four = max(combinations(sites, 4), key=gap)
        poly = PLANAR["Determinant"](d, four, True)
        hi = F(8)
        while not poly.tail(ball(hi)):
            hi *= 2
            assert hi < 8192
        return hi, poly

    if hyp:
        hi, tail = tail_bound()
    else:
        hi, tail = F(4), None
        while (
            max((d[i, j] for i, j in combinations(sites, 2)), key=float) * ball(hi)
            < arb.pi()
        ):
            hi *= 2
        assert (
            max((d[i, j] for i, j in combinations(sites, 2)), key=float) * ball(hi)
            > arb.pi()
        )

    # Remove the k=0 degeneracy of the unscaled five-by-five Gram determinant.
    def origin(a, b):
        ds = {}
        for i, j in combinations(sites, 2):
            L = d[i, j]

            def factor(k):
                if not k:
                    return arb(1)
                z = ball(k) * L / 2
                assert z < arb.pi()
                return z.sinh() / z if hyp else z.sinc()

            ds[i, j] = ds[j, i] = L**2 / 2 * (factor(a).union(factor(b))) ** 2
        k2 = intervals(a, b) ** 2
        rows = [
            [
                ds[0, i]
                + ds[0, j]
                - ds.get((i, j), 0)
                + (1 if hyp else -1) * k2 * ds[0, i] * ds[0, j]
                for j in range(1, 5)
            ]
            for i in range(1, 5)
        ]
        if 0 not in arb_mat(rows).det():
            return
        assert b - a > F(1, 2**24)
        m = (a + b) / 2
        origin(a, m)
        origin(m, b)

    origin(F(0), F(1, 2))

    def matrix(k, derivative=False):
        fn = (
            (lambda x: x.sinh() if hyp else -x.sin())
            if derivative
            else (lambda x: x.cosh() if hyp else x.cos())
        )
        return [
            [
                (arb(0) if derivative else arb(1))
                if i == j
                else (d[i, j] if derivative else 1) * fn(k * d[i, j])
                for j in sites
            ]
            for i in sites
        ]

    def point(k):
        return arb_mat(matrix(ball(k))).det()

    def slope(a, b):
        K = intervals(a, b)
        rows = matrix(K)
        deriv = matrix(K, True)
        return sum(
            (arb_mat(rows[:i] + [deriv[i]] + rows[i + 1 :]).det() for i in sites),
            arb(0),
        )

    roots = []

    def scan(a, b):
        if tail is not None and a >= 4 and tail.bounded(a, b) > 0:
            # Four hyperboloid points admitting a nonsingular Gram have signature (+---).
            return
        m = (a + b) / 2
        f = point(m)
        df = slope(a, b)
        if 0 not in f + arb(0, ball((b - a) / 2)) * df:
            return
        if 0 not in df:
            left, right = point(a), point(b)
            assert 0 not in left and 0 not in right
            if (left > 0) == (right > 0):
                return
            for _ in range(48):
                mid = (a + b) / 2
                test = point(mid)
                assert 0 not in test
                if (test > 0) == (left > 0):
                    a = mid
                else:
                    b = mid
            roots.append(intervals(a, b))
            return
        assert b - a > F(1, 2**40)
        scan(a, m)
        scan(m, b)

    scan(F(1, 2), hi)
    return roots


def held(d, k, hyp, site):
    def gram(i, j):
        if i == j:
            return arb(1)
        t = k * d[i, j]
        return t.cosh() if hyp else t.cos()

    def block(sites):
        return arb_mat([[gram(i, j) for j in sites] for i in sites])

    # Check that the training root really is an embedding of the first five.
    for n in range(1, 5):
        det = block(range(n)).det()
        assert det * (-1 if hyp and n % 2 == 0 else 1) > 0
    if not hyp:
        assert all(k * d[i, j] < arb.pi() for i, j in combinations(range(5), 2))
    inv = block(range(3)).inv()
    f = arb_mat([[gram(i, 3)] for i in range(3)])
    h = arb_mat([[gram(i, site)] for i in range(3)])
    rf = 1 - (f.transpose() * inv * f)[0, 0]
    rh = 1 - (h.transpose() * inv * h)[0, 0]
    if (rh > 0 and hyp) or (rh < 0 and not hyp):
        return [], d[3, site]
    assert rf * (-1 if hyp else 1) > 0 and rh * (-1 if hyp else 1) > 0
    mean = (f.transpose() * inv * h)[0, 0]
    width = (rf * rh).sqrt()
    alternatives = []
    for c in (mean - width, mean + width):
        if hyp:
            assert c > 1
            alternatives.append(c.acosh() / k)
        else:
            assert -1 < c and c < 1
            alternatives.append(c.acos() / k)
    return sorted(alternatives, key=float), d[3, site]


def main():
    panels = R["surveys"]()
    seen = set()
    for (width, x, n), (homes, edges, _) in panels.items():
        if edges in seen:
            continue
        seen.add(edges)
        d = lengths(edges, len(homes))
        for hyp in (False, True):
            roots = training(d, hyp)
            assert len(roots) == 1
            (k,) = roots
            mismatches = []
            for station in range(5, len(homes)):
                predictions, observed = held(d, k, hyp, station)
                if predictions:
                    gaps = [abs(y - observed) for y in predictions]
                    mismatches.append(all(gap > ball(F(1, 10000)) for gap in gaps))
                else:
                    mismatches.append(True)
                print(
                    width,
                    x,
                    n,
                    "H" if hyp else "S",
                    "k",
                    round(float(k), 8),
                    "held site",
                    station,
                    "predicted",
                    [round(float(y), 7) for y in predictions],
                    "observed",
                    round(float(observed), 7),
                    flush=True,
                )
            assert all(mismatches)
    return seen


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
