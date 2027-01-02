"""Transit, timing controls and two endpoint records. See TRANSIT.md."""

from fractions import Fraction as F
from math import isqrt
from pathlib import Path
from runpy import run_path

FR = run_path(str(Path(__file__).with_name("fronts.py")))
COAST = run_path(str(Path(__file__).with_name("coast.py")))


def records():
    priorities = []
    for key, *rows in FR["read"]():
        if key[3]:
            continue
        priority = key[0]
        assert key == [priority, 0, 0, 0, 113, 118]
        priorities.append(priority)
        counts = []
        for j, sender in ((3, 0), (7, 1)):
            input_row, start, (words, marks), *_ = rows[j]
            assert input_row == [3, j * 104, 10, 1040 - j * 104]
            raw = FR["clip"](marks, start)
            FR["audit"](words, priority, raw)
            assert max(FR["lengths"](raw)) == 88
            counts.append((len(raw[sender]), len(raw[1 - sender])))
        assert tuple(counts) == COAST["COUNTS"]
        (s, r), (t, u) = counts
        assert F(r * u, s * t) == COAST["Q"] ** 2
    assert priorities == [False, True]
    return COAST["Q"]


def fraction(times):
    a, b, c = times
    assert a < b < c
    return (b - a) / (c - a)


def transfers(waits):
    # Constructed readings in receiver time units, with unequal clock origins.
    # Unit of sender duration gives rate R in receiver duration.
    rate, light, flight = F(7, 6), F(2), F(5)
    request = [F(0), F(10), F(40)]
    launch = [t + light + d for t, d in zip(request, waits, strict=True)]
    at_sender = [F(13) + t / rate for t in launch]
    returned = [t + light for t in launch]
    probe = [t + flight for t in launch]
    lists = [request, at_sender, returned, probe]
    apparent = [
        1 + 2 * (p - r) / (r - a)
        for a, r, p in zip(request, returned, probe, strict=True)
    ]
    span_ratio = (request[2] - request[0]) / (at_sender[2] - at_sender[0])
    assert span_ratio == rate
    for times in [returned, probe]:
        assert times[2] - times[0] == request[2] - request[0]
    return [fraction(x) for x in lists], apparent


def sqrt_bounds(x):
    den = 10**12
    n = isqrt(x.numerator * den**2 // x.denominator)
    lo, hi = F(n, den), F(n + 1, den)
    assert lo**2 <= x < hi**2
    return lo, hi


def log_upper(z):
    a = (z - 1) / (z + 1)
    assert 0 < a < 1
    # Positive atanh series through power 61, then a geometric majorant.
    return FR["log_lower"](z) + 2 * a**63 / (63 * (1 - a**2))


def check():
    q = records()
    assert q == F(15, 11)
    assert transfers([0, 0, 0]) == ([F(1, 4)] * 4, [F(5, 2)] * 3)
    assert transfers([0, 1, 0])[0] == [F(1, 4)] + [F(11, 40)] * 3
    assert transfers([1, 1, 1]) == ([F(1, 4)] * 4, [F(11, 5)] * 3)

    v, gamma = F(3, 5), F(5, 4)
    assert gamma**2 * (1 - v**2) == 1
    b = (q / gamma) ** 2
    assert b == F(12, 11) ** 2
    curvature = (b - 1) ** 2 / ((b**2 + b + 1) * gamma**2)
    assert curvature == F(8464, 1320025)
    slope = 1 / (gamma**2 * v**3)
    assert slope == F(80, 27)
    delta = curvature * slope / 12
    assert delta == F(33856, 21384405) > F(158, 100000)
    release = FR["log_lower"](q / gamma) + curvature / 2
    assert release > F(9021, 100000)
    assert F(102592, 100) * release > F(9255, 100)

    # T0(sqrt(q)) = log(2 / (z + sqrt(z^2-1))) / log(sqrt(q)).
    # Here z=gamma/sqrt(q), gamma + sqrt(gamma^2-1) = 2.
    assert (2 - gamma) ** 2 == gamma**2 - 1 and gamma < 2
    z2 = gamma**2 / q
    upper = sqrt_bounds(z2)[1] + sqrt_bounds(z2 - 1)[1]
    t0_lower = 2 * FR["log_lower"](2 / upper) / log_upper(q)
    assert t0_lower + delta > F(206498, 100000)

    bend = (gamma**2 - 1) / (z2 - 1)
    assert bend == F(27, 7)
    assert F(51, 100) ** 2 * bend > 1
    # For the symmetric rates the bound on the product is attained.
    # Test an asymmetric pair by computing both squared angular ratios.
    r1, k = F(7, 6), F(2)
    r2 = q / r1
    assert 1 < r1 < gamma and 1 < r2 < gamma
    first = (gamma**2 - 1) / (gamma**2 / r1**2 - 1) / k**2
    second = (gamma**2 - 1) / (gamma**2 / r2**2 - 1) * k**2
    assert first * second > bend**2

    # A pair with successful radial crossings. Use inner-radius units.
    lam, mass = F(4, 49), F(312, 931)

    def lapse2(m, r):
        return 1 - 2 * m / r - lam * r**2

    assert lapse2(mass, F(1)) == F(33, 133)
    assert lapse2(mass, k) == q * lapse2(mass, F(1))
    assert lapse2(F(0), F(1)) == q * lapse2(F(0), k) > 0
    assert q < gamma**2
    # At r^3 = mass/lam the maximum squared lapse equals 1-3 lam r^2.
    assert F(8, 5) ** 3 < mass / lam == F(78, 19) < k**3
    assert 1 - 3 * lam * F(8, 5) ** 2 < gamma**2 * lapse2(mass, F(1))
    print("Two priorities, two crossings. Exact rate product", q)
    print("Conditional excess above flat flight time exceeds", delta)
    print("Three-launch controls, bearings and release bounds passed.")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    check()
