"""How much exposure is compatible with a free relay of unknown velocity?"""

from collections import Counter
from fractions import Fraction as Q
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
DATA = run_path(str(HERE / "grant.py"))
BASE = DATA["BASE"]

# (number of returns, receipt after which the slope is bounded below):
# lower endpoint in 10^-10, first receipt of an excluding middle bracket.
CUTS = {
    (102, 1): (8002134, 51),
    (101, 1): (8165487, 50),
    (102, 42): (11450991, 59),
    (102, 46): (12442629, 61),
    (102, 48): (13027630, 62),
    (102, 56): (16195898, 66),
    (102, 60): (18499331, 68),
    (102, 64): (21561545, 71),
    (101, 42): (11777302, 59),
    (101, 50): (14138347, 62),
    (101, 62): (20804763, 69),
    (101, 76): (43469418, 79),
}


def complete(books, sponsor, relay):
    # Pair outgoing and incoming marks by directed occurrence. Require
    # an actual order on the relay, not just the right number of returns.
    starts, ends, into, back = [], [], [], []
    receipts = 0
    for item in books[sponsor]:
        if item > 0:
            assert item == relay
            receipts += 1
        if item == -relay:
            starts.append(receipts)
    for i, item in enumerate(books[relay]):
        if item == sponsor:
            into.append(i)
        if item == -sponsor:
            back.append(i)
    assert len(back) == receipts and len(into) == len(starts) == 200
    first = {}
    for start, position in zip(starts, into, strict=True):
        first.setdefault(start, position)
    for k in range(1, receipts):
        assert first[k] < back[k]
        ends.append(k + 1)
    assert ends == list(range(2, receipts + 1))
    return receipts


def history():
    t, c, u = (BASE[key] for key in "TCU")
    panels = (
        t["records"](),
        c["records"](),
        u["records"](t),
        DATA["R"]["PANEL"]["records"](),
    )
    groups = Counter()
    for panel in panels:
        for row in panel:
            books = BASE["decode"](row)
            n = complete(books, 19, 8)
            assert n == complete(books, 40, 23)
            groups[n, 42 + 2 * row[1]] += 1
    assert groups == {
        (102, 42): 192,
        (102, 46): 32,
        (102, 48): 128,
        (102, 56): 192,
        (102, 60): 32,
        (102, 64): 128,
        (101, 42): 72,
        (101, 50): 72,
        (101, 62): 72,
        (101, 76): 72,
    }
    assert sum(m * (n - 1) for (n, k), m in groups.items()) == 704 * 101 + 288 * 100
    assert set(groups) | {(102, 1), (101, 1)} == set(CUTS)
    return sum(groups.values())


def rise(x):
    # For 0<x<1/100 the remainder after term 12 is bounded by
    # twice the next term. Return outward rounded bounds on exp(x).
    assert 0 < x < Q(1, 100)
    total = term = Q(1)
    for i in range(1, 13):
        term *= x / i
        total += term
    return total, total + 2 * term * x / 13


SCALE = 10**30


def integral_boxes(n, start, x):
    # Common positive scale SCALE*x/P. Bound powers by outward
    # integer multiplication, reciprocal by reversing endpoints.
    a, b = rise(x)
    lo = int(SCALE * a)
    hi = int(SCALE * b) + 1
    tick = SCALE * x
    assert tick.denominator == 1
    lower = upper = SCALE
    u, v = [], []
    for i in range(1, n + 1):
        early = int(tick) * min(i - 1, start - 1)
        if i > start:
            lower = lower * lo // SCALE
            upper = (upper * hi + SCALE - 1) // SCALE
        u.append((early + lower - SCALE, early + upper - SCALE))
        v.append(
            (
                early + SCALE - (SCALE**2 + lower - 1) // lower,
                early + SCALE - SCALE**2 // upper,
            )
        )
    return u, v


def side(u, v, k, end):
    # Positive sign excludes any geodesic. end=1 yields an upper bound,
    # end=0 a lower bound, by monotonicity in positive increments.
    def gap(series, a, b, j):
        diff = series[b][j] - series[a][1 - j]
        assert diff > 0
        return diff

    return gap(u, k + 1, -2, end) * gap(v, 1, k, end) - gap(u, 0, k + 1, 1 - end) * gap(
        v, k, -1, 1 - end
    )


def check_cut(n, start, x_index, receipt):
    low = Q(x_index, 10**10)
    high = low + Q(1, 10**10)
    # All interior inequalities on the feasible side, one on the other.
    u, v = integral_boxes(n, start, low)
    assert all(side(u, v, k, 1) < 0 for k in range(2, n - 3))
    u, v = integral_boxes(n, start, high)
    assert side(u, v, receipt - 1, 0) > 0


def forecast():
    # Units of P. Receipt 1 at zero. Only the first 101 dates are given.
    x = Q(115, 100000)
    u, v = integral_boxes(102, 42, x)
    initial = v[-1]
    plateau = SCALE + int(41 * x * SCALE)
    for extra in (Q(1549, 100000), Q(1550, 100000)):
        a, b = rise(x * extra)
        v[-1] = (
            plateau - (plateau - initial[0]) / a,
            plateau - (plateau - initial[1]) / b,
        )
        if extra == Q(1549, 100000):
            assert side(u, v, 58, 0) > 0
        else:
            # A single admissible speed with strict room at every contact.
            rho = Q(104139515, 100000000)
            lower = max(u[i][1] - rho * v[i + 1][0] for i in range(101))
            upper = min(u[i + 1][0] - rho * v[i][1] for i in range(101))
            # The final u endpoint only increases in this extension.
            assert lower < upper
    print("Earliest receipt 102 between 101.01549 and 101.01550 periods")


def tilt():
    # Momentum p transverse to the fitted axis is arbitrary. At a relay event
    # dV/du = 1/F^2. Check the comparison for signed nonaxial slopes.
    for p in (Q(-2), Q(0), Q(3, 5)):
        for rate in (Q(3, 7), Q(1), Q(4)):
            for f in (Q(1), Q(5, 4), Q(2)):
                dv = p * p + rate / (f * f)
                assert (dv - 2 * p * p + p * p) / (1 + p * p) == rate / (
                    (1 + p * p) * f * f
                )
                for slope in (Q(-3), p, Q(0), Q(2)):
                    assert (
                        slope * slope - 2 * p * slope + p * p == (slope - p) ** 2 >= 0
                    )


def check():
    if not __debug__:
        raise RuntimeError("Enable assertions")
    for pair, cut in CUTS.items():
        check_cut(*pair, *cut)
    print(len(CUTS), "slope limits enclosed to 10^-10")
    tilt()
    forecast()
    print(history(), "settings with every deadline on both links")


if __name__ == "__main__":
    check()
