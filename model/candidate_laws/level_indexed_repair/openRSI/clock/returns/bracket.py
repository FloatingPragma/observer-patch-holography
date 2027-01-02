"""Two interpolated intervals on the seed 1486 payment books."""

from collections import Counter
from fractions import Fraction as Q
from itertools import product
from pathlib import Path
from runpy import run_path


def interpolate(a, b, c0, c1, d0, d1):
    assert c0 < b < c1 and d0 < a < d1
    theta = Q(b - c0, c1 - c0)
    return (
        c0 - b,
        c1 - b,
        d0 - a,
        d1 - a,
        theta,
        (1 - theta) * (d0 - a) + theta * (d1 - a),
    )


def stamps(book, peer, arrivals, issues):
    # Each event gets its proposed registered date and actual credit count.
    out, inc = [], []
    seen = paid = 0
    for z in book:
        if z == peer:
            inc.append((arrivals[seen], seen + 1))
        if z == -peer:
            out.append((issues[paid], seen))
        paid += z < 0
        seen += z > 0
    assert paid == len(issues) and seen == len(arrivals)
    return out, inc


def check(folder=None):
    if folder is None:
        folder = Path(__file__).resolve().parent
    menu = run_path(str(folder / "menu.py"))
    t, c, u = [menu["BASE"][k] for k in "TCU"]
    x = menu["PANEL"]
    spans = Counter()
    summary = Counter()
    for panel, (rows, order) in enumerate(
        (
            (t["records"](), t["plan"]),
            (c["records"](), t["plan"]),
            (u["records"](t), u["H"]["orders"]),
            (x["records"](), x["orders"]),
        )
    ):
        for row in rows:
            b = menu["BASE"]["decode"](row)
            raw, _, _, _, arr, send = x["FIT"]["forecast"](*row[:6], order(*row[1:6]))
            assert raw == row[7]
            a, d = stamps(b[21], 38, arr[2], send[2])
            r, h = stamps(b[38], 21, arr[3], send[3])
            assert len(a) == len(h) and len(r) == len(d)
            lengths = tuple(u[50][0] - u[1][0] for u in (a, h, r, d))
            assert lengths == ((768 if panel == 3 else 760),) * 4
            spans[lengths] += 1
            for j in (1, 50):
                arms = a[j], h[j], r[j - 1], r[j], d[j - 1], d[j]
                pilot, credit = (interpolate(*arm) for arm in zip(*arms, strict=True))
                assert pilot == (-11, 5, -9, 7, Q(11, 16), 2)
                y = credit[-1]
                assert credit == (-2, 1, -2 + y, 1 + y, Q(2, 3), y)
                summary[j + 1, y] += 1
    assert spans == {(760,) * 4: 704, (768,) * 4: 288}
    print("Two-trip spans", dict(spans))
    assert summary == {(2, 0): 992, (51, 0): 496, (51, 1): 496}
    print("Registered-date prediction 2 at each bracket. Receipt counts", dict(summary))


def four():
    trials = 0
    for span, gamma in product((760, 768), (Q(1, 10), Q(1, 2), Q(3, 4), Q(15, 16))):
        minimum = (1 - gamma) / (1 + 5 * (1 - gamma) / (2 * span))
        if span == 760 and gamma == Q(1, 2):
            assert minimum == Q(304, 609)
        rate = 1 + minimum / span
        y = 7 - 5 * rate
        assert y > 0 and (1 - gamma) * y == 2 * minimum

        # The two directed differences in a common proper coordinate.
        def intervals(alpha, origin):
            return tuple(
                (alpha * t + origin - t, t + 7 - (alpha * (t + 5) + origin))
                for t in (0, span)
            )

        assert intervals(rate, 0) == ((0, y), (minimum, gamma * y + minimum))
        # Any three of the four transfers admit zero waits. Give the
        # repeated direction zero phase increment by choosing the origin.
        for missing, direction in product((0, 1), repeat=2):
            differences = intervals(1, 2 if direction == 0 else 0)
            step = 2 / gamma if missing == 0 else 2
            for band, direct in product((0, 1), repeat=2):
                if (band, direct) == (missing, direction):
                    continue
                flight = (gamma if band else 1) * (step if direct == direction else 0)
                assert differences[band][direct] == flight
            trials += 1
    print(trials, "omission controls")


def echo():
    # At b = 3/8 the bound uses log(1+3z/4).
    cap, b, length = Q(1, 4), Q(3, 8), Q(1)
    t = Q(56, 100)
    assert 1 + t + t**2 / 2 + t**3 / 6 + t**4 / 24 > Q(7, 4)
    for span in (760, 768):
        lower = 1 - 5 * cap / (2 * span)
        assert Q(999, 1000) < lower < 1 and 1 + 2 * b * lower < Q(7, 4)
        assert lower - t / (2 * b) > cap
    # r is the one-leg ratio at the proposed round-trip threshold.
    r = Q(2, 3)
    assert (1 - r) ** 2 > (length * b) ** 2 * r
    assert 0 < r < 1 and r**2 == Q(4, 9)
    print("Both spans exclude slopes >= 3/8 under the quarter-unit cap")


def controls():
    n = 0
    for q, gamma, k in product((Q(1), Q(1, 8)), (Q(1), Q(3, 4), Q(1, 2)), range(9)):
        step = q * k / 4
        waits = [1 - q + (1 - gamma) * z for z in (step, 2 * q - step)]
        assert max(waits) >= 1 - gamma
        if q == 1 and k == 4:
            assert max(waits) == 1 - gamma
        for rate in (Q(1), Q(3, 2)):
            assert interpolate(10, 40, 40 - 11 * rate, 40 + 5 * rate, 1, 17)[-1] == 2
            # At 38 move the late target by gamma times the early span.
            theta = Q(rate * (11 + 5 * gamma), 16 * rate)
            assert 0 <= theta <= 1
            assert (1 - theta) * (-9) + theta * 7 - gamma * 7 == 2 * (1 - gamma)
        n += 1
    print(n, "constant-rate controls")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    four()
    echo()
    controls()
    check()
