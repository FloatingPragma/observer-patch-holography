"""Free-clock bounds from source bins, and the two recorded deadlines at 19."""

from fractions import Fraction as Q
from itertools import product
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent


def intercept(kicks, end):
    """None denotes no focus. Reject an extrapolation past the first zero."""
    target = None
    for t, j in kicks:
        if target is not None and t >= target:
            raise ValueError("Lost positive branch")
        rate = j + (0 if target is None else Q(1) / (target - t))
        if rate:
            target = t + Q(1) / rate
    if target is not None and target <= end:
        raise ValueError("Lost positive branch")
    return target


def bounds(bins):
    """Each bin gives [start, stop], integrated source limits and residual."""
    early, late = [], []
    for a, c, low, high, error in bins:
        # Source readings have already been multiplied by the coupling.
        if (
            (late and a < late[-1][0])
            or a >= c
            or low > high
            or error < 0
            or high + error < 0
        ):
            raise ValueError("Inconsistent bin")
        early.append((a, Q(high + error, 2)))
        late.append((c, max(0, Q(low - error, 2))))
    end = bins[-1][1]
    upper = intercept(late, end)
    try:
        lower = intercept(early, end)
    except ValueError:
        # If the earliest profile loses positivity, use the domain alone.
        lower = end
    return lower, upper


def propagate(kicks, end):
    # Independently propagate Y and minus its derivative in A's proper time.
    previous = kicks[0][0]
    height, slope, moment = Q(1), Q(0), Q(0)
    for t, j in kicks:
        height -= (t - previous) * slope
        assert height > 0
        slope += j * height
        moment += t * j * height
        previous = t
    height -= (end - previous) * slope
    assert height > 0 and slope > 0
    sky = end + height / slope
    assert sky == (1 + moment) / slope
    return height, slope, sky


def windows():
    # Bound the exposure of each bin by [1/12, 1/6], including residual.
    edges = [Q(i, 3) for i in range(4)]
    readings = [(a, c, Q(5, 24), Q(7, 24), Q(1, 24)) for a, c in zip(edges, edges[1:])]
    lower, upper = bounds(readings)
    options = [
        list(product((a, (a + c) / 2, c), (Q(1, 12), Q(1, 8), Q(1, 6))))
        for a, c, *_ in readings
    ]
    targets = []
    for kicks in product(*options):
        y, b, t = propagate(kicks, Q(1))
        assert lower <= t <= upper
        assert intercept(kicks, Q(1)) == t
        j = sum(amount for _, amount in kicks)
        assert 1 / j <= t <= 1 + 1 / j
        mean = t - 1 / b
        assert 0 <= mean <= 1
        assert b <= j <= b * (1 + mean * (1 / y - 1)) <= 1 / (t - 1)
        targets.append(t)
    assert len(targets) == 729 and (min(targets), max(targets)) == (lower, upper)

    assert bounds([(0, 1, 0, 0, 0)]) == (None, None)
    assert bounds([(0, 1, 0, 2, 0)]) == (1, None)
    try:
        bounds([(0, 1, 2, 3, 0), (1, 2, 0, 1, 0)])
    except ValueError as exc:
        assert str(exc) == "Lost positive branch"
    else:
        raise AssertionError("Accepted a zero within the window")
    # A signed source can violate even the single-bin prediction.
    signed = [(0, Q(1, 2)), (1, Q(-1, 4))]
    assert propagate(signed, 1)[2] == Q(7, 3) < 1 / sum(j for _, j in signed)
    print(len(targets), "source profiles between sharp limits", lower, upper)


def tilted():
    track = run_path(str(HERE / "track.py"))
    j = Q(1, 4)
    y, b, t = propagate([(0, j), (1, j)], 1)
    assert (y, b, t) == (Q(3, 4), Q(7, 16), Q(19, 7))
    assert bounds([(0, 1, 1, 1, 0)]) == (2, 3)
    x = Q(1, 8)
    for sign in (-1, 1):
        q = Q(sign, 100)
        for i in (18, 16, 15, 14) if q > 0 else (31, 32, 34, 36):
            k = Q(i, 20)
            emitted = 2 * q * k / (b * (k * (k - x) - 1))
            assert -y / b < emitted < 0
        track["example"](q, x, b, t)
        d = q * x / b
        assert d**2 + (x / b) ** 2 >= d**2 + x**2 * (t - 1) ** 2
    print("Both tilted sky fits recover", t, "within [2, 3]")


def deadlines():
    book = run_path(str(HERE.parents[3] / "openRSI/clock/returns/deadline.py"))
    book["deadlines"]()
    exp = book["exp_interval"]
    # Strictly bracket the positive root and the resulting clock ratio.
    lo, hi = Q("0.000925140700678"), Q("0.000925140700680")
    assert exp(46 * lo)[1] + exp(-47 * lo)[1] < 2 + lo
    assert exp(46 * hi)[0] + exp(-47 * hi)[0] > 2 + hi
    low = 1 + 1 / ((1 + 149 * hi) * exp(47 * hi)[1] - 1)
    high = 1 + 1 / ((1 + 149 * lo) * exp(47 * lo)[0] - 1)
    assert Q("6.30749678") < low < high < Q("6.30749679")
    # Axial path with v(r)=u4. Vary strength through the threshold,
    # comparing v(s)-u198 directly in units with u3=v3=0, P=1.
    for n in (1080, 1081):
        x = Q(1, n)
        a, b = exp(46 * x)
        c, d = exp(-47 * x)
        v_min, v_max = 150 + (1 - d) / x, 150 + (1 - c) / x
        u_min, u_max = 149 + (a - 1) / x, 149 + (b - 1) / x
        if n == 1080:
            assert v_max < u_min
        else:
            assert v_min > u_max and v_max < 149 + (exp(47 * x)[0] - 1) / x
            assert 1 + c / (x * (v_max - 1)) > high
    print("Sharp limiting ratio on 8's clock between 6.30749678 and 6.30749679")


def check():
    if not __debug__:
        raise RuntimeError("Enable assertions")
    windows()
    tilted()
    deadlines()


if __name__ == "__main__":
    check()
