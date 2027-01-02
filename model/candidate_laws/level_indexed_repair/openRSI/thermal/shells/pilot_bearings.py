"""Native count checks and separate synthetic free-flight tests for PILOT_BEARINGS.md."""

from fractions import Fraction as Q
from math import asin, exp, fsum, isclose, log, sqrt
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
W = run_path(str(HERE / "wide.py"))


def labels():
    data = W["T"]["READ"](HERE / "wide.json.gz", W["DIGEST"])
    assert len(data) == 2
    for rev, (key, *rows) in zip((False, True), data, strict=True):
        assert key == [rev, 0, 0, 0, 113, 118]
        x = []
        for y, (grants, start, *laps) in zip(W["FORECAST"], rows, strict=True):
            assert (
                grants == [8, y, 23, 1040 - y]
                and start == [121, 122]
                and len(laps) == 104
            )
            (a, b), _ = W["local"](laps, rev)
            for u in (3, 10):
                assert W["single"](laps, rev, u) == ((a, b), True)
            for u, total in ((19, a), (40, b)):
                side = list(W["D"]).index(u)
                assert [v for v in W["D"][u] if v] == ([8] if u == 19 else [23])
                seen = 0
                for words, raw in laps:
                    book = bytes.fromhex(words[side])
                    assert {w % 8 for w in book if w % 8 >= 3} == {3}
                    n = sum(w % 8 >= 3 for w in book)
                    assert len(raw[int(u == 40)]) == n == total // 104
                    seen += n
                assert seen == total
            x.append(Q(b, a))
        assert x == [Q(23, 3), Q(9, 4), Q(1), Q(4, 9), Q(3, 23)]
        assert W["cross"](x[0], x[1], x[3], x[4]) == Q(9, 8)
        # Only two crossings are needed. One forward at largest x, one back at smallest.
        span = max(x) / min(x)
        assert span == Q(23, 3) ** 2
        assert (1 - Q(9, 10) ** 2) ** 2 * span > 1
        assert (1 - Q(19, 20) ** 2) * span == Q(6877, 1200)
        assert 1 - Q(3, 23) == Q(20, 23)
        yield x


def recover(x, y):
    # y=(a+b*x)/(1+c*x). Use three settings. No speed or clock gain as input.
    (u, v, w), (i, j, h) = x, y
    s = (j - i) / (v - u)
    t = (h - i) / (w - u)
    assert s and t and s * v != t * w
    c = (t - s) / (s * v - t * w)
    b = s * (1 + c * v) + c * i
    a = i * (1 + c * u) - b * u
    ratio = b / c
    assert ratio > a > 1
    k = (a - 1) / (ratio - a)
    g = (b - c) / (1 - a)
    assert g > 0 and c == -k * g / (1 + k)
    return k, k * ratio, g


def calibration(x):
    # The count ratios are recorded. All bearings below this line are synthetic.
    k1, k2, g = Q(1, 4), Q(2, 3), Q(3, 25)

    def readings(slippage):
        for i, t in enumerate(x):
            d = Q(20 + i, 10)
            z = g * t + (slippage if i == 1 else 0)

            def K(k):
                return d * d * ((1 + k) / z - k)

            assert K(k1) > 1 and K(k2) > 1
            yield K(k2) / K(k1)

    q = list(readings(0))
    arm = (0, 2, 4)
    u, v, h = recover([x[i] for i in arm], [q[i] for i in arm])
    assert (u, v, h) == (k1, k2, g)
    assert all(
        (1 + v * (1 - h * t)) / (1 + u * (1 - h * t)) == r
        for t, r in zip(x, q, strict=True)
    )
    assert W["cross"](q[0], q[1], q[3], q[4]) == Q(9, 8)
    bad = list(readings(Q(1, 100)))
    assert W["cross"](bad[0], bad[1], bad[3], bad[4]) != Q(9, 8)


def endpoints(p, ks, arrivals):
    x, y = ((p / q) ** 2 for q in arrivals)
    slope = (y - x) / (ks[1] - ks[0])
    b2 = x - ks[0] * slope
    return sqrt(b2 - slope), sqrt(1 - slope / b2), p / sqrt(b2)


def bounds(ks, values):
    x, y, z = ks[:3]
    a, b, c = values
    assert 0 < x < y < z
    line = (y * a - x * b) / (y - x)
    error = x * y * ((c - b) / (z - y) - (b - a) / (y - x)) / (z - x)
    if error < -1e-12:
        raise ValueError("nonconvex data")
    floor = 1 - z / ks[3] if len(ks) == 4 else 0
    return line + floor * max(error, 0), line + (1 + z) * max(error, 0)


def flight(p, k, profile):
    # Direct conservation laws in D=r/R. Speeds and durations are in A's units.
    alpha, beta, rho = profile
    v = 1 / sqrt(1 + k)

    def local(d):
        lapse = exp(alpha * (1 - 1 / d) + beta * (d - 1) * (2 - d))
        radial = 1 + rho * (d - 1)
        speed = sqrt(1 - (1 - v * v) * lapse**2)
        sine = p * v * lapse / (speed * d)
        return speed, sine, lapse, radial

    def step(d):
        speed, sine, lapse, radial = local(d)
        common = 1 / (radial * sqrt(1 - sine * sine))
        return common * sine / d, common / (speed * lapse)

    n = 1024
    integrals = list(zip(*(step(1 + i / n) for i in range(n + 1)), strict=True))
    sweep, half = (
        fsum(v * (1 if i in (0, n) else 4 if i % 2 else 2) for i, v in enumerate(col))
        / (3 * n)
        for col in integrals
    )
    return local(2)[1], sweep, v * half


def turn(d, p, k, profile):
    # Central difference in the measured angle. Analytic derivative of azimuth.
    alpha, beta, rho = profile

    def sine(x):
        n = exp(alpha * (1 - 1 / x) + beta * (x - 1) * (2 - x))
        return p * n / (x * sqrt(1 + k * (1 - n * n)))

    s = sine(d)
    h = 1e-5
    change = (asin(sine(d + h)) - asin(sine(d - h))) / (2 * h)
    sweep = s / (d * (1 + rho * (d - 1)) * sqrt(1 - s * s))
    return s, -change / sweep


def release(d, p, ks, profile):
    a, b = ks[:2]
    (x, w), (y, z) = (turn(d, p, k, profile) for k in (a, b))
    distance, n, _ = endpoints(p, (a, b), (x, y))
    q1, q2 = ((1 + k) / (1 + k * (1 - n * n)) for k in (a, b))
    slope = (w - z) / (q2 - q1)
    f = w + q1 * slope
    m = distance * f * slope
    alpha, beta, rho = profile
    expected = (1 + rho * (d - 1)) ** 2 * (alpha + beta * (3 - 2 * d) * d * d)
    assert abs(distance - d) < 1e-12 and abs(m - expected) < 2e-8
    return m


def check():
    for x in labels():
        calibration(x)
    print(
        "Five measured count ratios per priority. Speed recovery on synthetic bearings."
    )
    ks = (0.125, 0.5, 1, 2)
    cases = 0
    for profile in (
        (0, 0, 0),
        (0.1, 0, 0),
        (-0.1, 0, 0.2),
        (0, 0.2, -0.1),
        (0.01, 0, 0),
    ):
        alpha, beta, rho = profile
        for p in (0.3, 0.6, 0.85):
            tests = [flight(p, k, profile) for k in ks]
            d, n, s = endpoints(p, ks[:2], [t[0] for t in tests[:2]])
            assert isclose(d, 2) and isclose(n, exp(alpha / 2))
            prediction = [bounds(ks, [t[j] for t in tests[:3]]) for j in (1, 2)]
            light = flight(p, 0, profile)
            assert isclose(s, light[0])
            for (lo, hi), target in zip(prediction, light[1:], strict=True):
                assert lo - 1e-11 <= target <= hi + 1e-11
                cases += 1
            m = [release(r, p, ks, profile) for r in (1.2, 1.5, 1.8)]
            if alpha and not beta and not rho:
                # A pure signed inverse-square coefficient. Use the second pilot for reach.
                margin = (ks[1] - ks[0]) / (1 + ks[1])
                upper = (
                    abs(log(n))
                    * p
                    * log((2 - p) * (1 + p) / ((2 + p) * (1 - p)))
                    / (2 * margin * tests[0][1] ** 2)
                )
                assert abs(alpha) < upper and alpha * log(n) > 0
            if beta:
                assert m[0] > 0 > m[-1] and tests[1][1] > tests[0][1] and isclose(n, 1)
            if alpha == 0.1 and p == 0.6:
                print("Clock ratio", n, "arrival sine", s)
                print(
                    "Sweep and scaled half-time bounds", prediction, "light", light[1:]
                )
                assert all(abs(q - 0.1) < 2e-8 for q in m)
                # One unreported wait in the middle run.
                a, b, c = (t[2] for t in tests[:3])
                try:
                    bounds(ks, (a, b + 0.01, c))
                except ValueError:
                    pass
                else:
                    raise AssertionError("missed the hidden delay")
    print(
        cases,
        "synthetic light readings enclosed and 45 local release strengths checked.",
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
