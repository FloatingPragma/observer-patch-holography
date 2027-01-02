"""Pair paid loops with independent paid relays. No optical dates in the input."""

from collections import Counter
from fractions import Fraction as Q
from pathlib import Path
from runpy import run_path

PAY = run_path(str(Path(__file__).with_name("margin.py")))
BASE, CLOCK, LEGS = (PAY[k] for k in ("BASE", "CLOCK", "LEGS"))


def windows():
    t, c, u = [BASE[k] for k in "TCU"]
    panels = (
        t["records"],
        c["records"],
        lambda: u["records"](t),
        CLOCK["PATHS"]["MENU"]["PANEL"]["records"],
        PAY["changed"],
    )
    totals = Counter()
    for p, read in enumerate(panels):
        for row in read():
            names = CLOCK["events"](row)
            if names is None:
                continue
            k, n = names
            m = 1 + 3 * k // 2
            assert 2 < k - 1 < k + 1 < 67 < 68 <= n
            books = BASE["decode"](row)
            outward, inbound = LEGS(books, 19, 8), LEGS(books, 8, 19)
            dates = []
            for j in (1, 67, n - 1):
                out, v = next((i, v) for i, (h, v) in enumerate(outward, 1) if h == j)
                ((back, w),) = [
                    (i, w) for i, (w, h) in enumerate(inbound, 1) if h == j + 1
                ]
                assert v <= w and back == j + 1
                dates.append((out, back))
            before = PAY["last_path"](books, k - 2, m - 3)
            after = PAY["last_path"](books, k, m)
            assert dates[0][1] < before[1] < after[1] < dates[1][1]
            assert before[0] + 1 == after[0] and dates[0][0] < dates[1][0]
            assert dates[0] == (4, 2) and 131 <= dates[1][0] <= 134
            assert dates[1][0] < dates[2][0] and dates[2][1] == n
            totals[p, *dates] += 1
    for p, size in enumerate((192, 32, 128, 144, 6)):
        assert sum(v for case, v in totals.items() if case[0] == p) == size
    print("Panel, early, late and final loop ordinals", totals)


def bounds():
    PAY["numerical"]()
    x = Q(".0036")
    zlo = Q(".667")
    zhi = zlo + Q(".00035") + Q(".00000072")
    wait = Q(".00000073")
    error = Q(".0000045")
    lo = x * (1 - zhi - wait) - error
    hi = x * (1 - zlo) + error
    assert Q(".001193") < lo < hi == Q(".0012033")
    # Exponentiate conservatively with 1+y and 1/(1-y).
    assert 1 / (1 - hi) < Q("1.001205")
    assert Q(".0035974123603") < Q(".003599") < x
    # Example of a rounded profile with final slope .003599.
    assert Q(".003599") * (1 - Q(".0001") / 2) > Q(".0035974123603")


def units():
    # Synthetic local units and independent emission frequencies at the relay.
    for a, b in ((1, 1), (Q(7, 3), Q(1, 19)), (Q(1, 3), Q(987))):
        rates = {19: Q(1), 8: Q(a), 21: Q(b)}

        def read(i, j, emission, r=Q(1)):
            sent = Q(emission) / rates[i]
            received = Q(emission) * r / rates[j]
            return received / sent

        base = read(19, 8, 7)
        old = read(21, 8, 17) * read(8, 19, 29)
        assert base * a == 1 and b / old == 1
        delay, elapsed = Q(8, 1000), Q(101, 1000)
        assert elapsed - base * (delay * a) == elapsed - delay
        first, second = Q(5001, 5000), Q(1001, 1000)
        ratio = read(21, 8, 13, first) * read(8, 19, 31, second) / old
        assert ratio == first * second
        assert read(19, 8, 11, first) * read(8, 19, 2, second) == ratio
        # A later stored frequency with an unknown conversion breaks cancellation.
        assert ratio * Q(99, 100) < 1


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    bounds()
    units()
    windows()
