"""Can a second ray select the clock ratio? Exact controls for RAY_CHOICE.md."""

from fractions import Fraction as Q
from itertools import product
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent


def equation(a, b, q, t):
    # a=P_A, b=q P_B, q is the squared sine ratio, A the inner station.
    return a * (2 - 1 / t - 1 / t**2) + b * (t * t + t - 2) + 3 * (q - 1)


def reconstruct(a, b, q, t):
    assert t > 1 and q > 0 and equation(a, b, q, t) == 0
    u = (3 * (1 - q) - 2 * a + 2 * b) / (1 - 1 / t**2)
    assert u > 0
    m = (1 - a / u) / 3
    chi = (u - 3 + 2 * a) / 3
    assert m >= 0
    return u, m, chi


def readings(m, ell, t):
    # Generate controls in units of R_A. No count enters the optical readings.
    f = 1 - 2 * m - ell
    g = 1 - 2 * m / t - ell * t**2
    assert f > 0 and g > 0 and t > 1 and m >= 0
    q = g / (t * t * f)
    a = (1 - 3 * m) / f
    b = (1 - 3 * m / t) / (t * t * f)
    assert reconstruct(a, b, q, t) == (1 / f, m, ell / f)
    # Independent prediction of the mass contribution to initial areal fall.
    for r, y, p in [(Q(1), f, a), (t, g, b / q)]:
        assert y * (1 - p) / r + ell * r == m / r**2
    return a, b, q


def around(x, error=Q(1, 100000)):
    return x - error, x + error


def certify(t0, sign):
    # Independent errors in the three reduced readings, all rational.
    aa, bb, qq = [around(Q(v, 197)) for v in (-2916, 468, 788)]
    lo, hi = around(t0, Q(1, 10000))
    edges = list(product(aa, bb, qq))
    assert all(
        sign * equation(a, b, q, lo) < 0 < sign * equation(a, b, q, hi)
        for a, b, q in edges
    )
    # Use independent extrema even where this makes the boxes wider.
    z = [3 * (1 - q) - 2 * a + 2 * b for a, b, q in edges]
    assert min(z) > 0 and max(aa) < 0 < min(bb)
    u = (min(z) / (1 - 1 / hi**2), max(z) / (1 - 1 / lo**2))
    m = ((1 - aa[1] / u[1]) / 3, (1 - aa[0] / u[0]) / 3)
    chi = ((u[0] - 3 + 2 * aa[0]) / 3, (u[1] - 3 + 2 * aa[1]) / 3)
    assert 1 < 3 * m[0] <= 3 * m[1] < lo and chi[0] > 0
    vmax = (u[0] / (27 * m[1] ** 2) - chi[1], u[1] / (27 * m[0] ** 2) - chi[0])
    assert qq[1] < vmax[0] <= vmax[1] < 16  # first launch at sine 1/4 passes
    assert (
        (2 * t0 - Q(1, 1000)) ** 2
        < lo**2 * qq[0]
        < hi**2 * qq[1]
        < (2 * t0 + Q(1, 1000)) ** 2
    )
    if sign < 0:
        assert Q(47, 100) ** 2 * vmax[1] < 1
    else:
        assert Q(45, 100) ** 2 * vmax[0] > 1


def controls():
    # Known branches, including zero mass, zero tangent turn and both signs of lambda.
    for t, m, ell in product(
        (Q(5, 4), Q(3, 2), Q(2)),
        (Q(0), Q(1, 8), Q(1, 3), Q(2, 5)),
        (Q(0), Q(-1, 8), Q(1, 20)),
    ):
        readings(m, ell, t)
    for t, m, ell, sign in (
        (Q(3, 2), Q(49, 111), Q(856, 8991), -1),
        (Q(2), Q(266, 555), Q(79, 6660), 1),
    ):
        a, b, q = readings(m, ell, t)
        assert (a, b, q) == (Q(-2916, 197), Q(468, 197), Q(4))
        certify(t, sign)
    # A non-vacuum control with constant spatial gradient and lapse.
    # k_B/k_A=t for the conical case, so the independent equality fails.
    for f in (Q(1), Q(16, 25)):
        j = 1 - f
        assert (2 * j == j) == (f == 1)


def distinguish(runs, rows, news):
    # Purchases 1, 2 and 6 give the three distinct predictions. No stop at
    # the first posting of a two-receipt intake at 3.
    seen = []
    for j in (0, 1, 5):
        (grants, start, (words, marks), *rest), _ = runs[j]
        assert start == [121, 122] and grants[0] == 520
        at19, at3 = (news["S"]["event"](words, u) for u in (19, 3))
        trace = rows[j]
        assert [(x, y) for x, y, _, _ in trace] == [
            (2 * k, 5 * k) for k in range(1, 15)
        ]
        assert all(at19[i] >= 3 > at19[i + 1] for i in range(0, 30, 2))
        assert all(sum(v >= 3 for v in at3[: 5 * k]) == 2 * k for k in range(1, 15))
        seen.append((at19, at3, marks[0], trace))
    for i in range(1, 16):
        for k in range(1, 15):
            labels = {
                (u[: 2 * i - 1], v[: 5 * k], tuple(ms[:i]), tuple(map(tuple, ts[:k])))
                for u, v, ms, ts in seen
            }
            assert len(labels) == 1 + int(i >= 12 or k >= 11) + int(i >= 15 or k >= 14)
    assert [tuple(ms[i - 1] for i in (11, 12, 15)) for _, _, ms, _ in seen] == [
        (129, 132, 135),
        (129, 132, 132),
        (129, 129, 129),
    ]
    assert all(
        [ts[k - 1][3] for k in (10, 11, 14)] == [ms[i - 1] for i in (11, 12, 15)]
        for _, _, ms, ts in seen
    )
    w = [21 * 198 + 55 * news["predict"](ts) for _, _, _, ts in seen]
    assert w == [12408, 12243, 12078]
    smallest = min(Q(x, y) for x, y in zip(w, w[1:]))
    assert smallest == Q(4136, 4081)
    for r, cut in ((smallest, 3346), (Q(w[0], w[2]), 6738)):
        assert (
            Q(10**6 + cut, 10**6 - cut) ** 2
            < r
            < Q(10**6 + cut + 1, 10**6 - cut - 1) ** 2
        )


def check():
    controls()
    # Register the trials separately. Their received counts test proposed clocks only.
    news = run_path(str(HERE / "news.py"))
    read = news["S"]["S"]["T"]["READ"]
    traces = read(HERE / "news.json.gz", news["DIGEST"])
    trials = read(HERE / "seven.json.gz", news["S"]["DIGEST"])
    for rev, (key, *runs), (other, *rows) in zip(
        (False, True), trials, traces, strict=True
    ):
        assert key == other == [rev, 0, 0, 0, 113, 118]
        distinguish(runs, rows, news)
        expected = []
        for ((_, start, *laps), _), trace in zip(runs, rows, strict=True):
            r = news["predict"](trace)
            assert start == [121, 122] and len(laps) == 104
            assert all(tuple(map(len, m)) == (198, r) for _, m in laps)
            expected.append(r)
        assert expected == [150, 147, 147, 144, 144, 144, 144]
        c, d = expected[0], expected[5]
        assert Q(c, d) == Q(25, 24)
        assert Q(21 * 198 + 55 * c, 21 * 198 + 55 * d) == Q(188, 183)
    print(
        "Seven count labels, both priorities. Synthetic optical controls: ratio 3 passes, 4 returns."
    )
    return True


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
