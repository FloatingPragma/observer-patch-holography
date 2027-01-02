"""Check payout pairs, rational phase bounds and both controls in TAIL_CLOCK.md."""

from fractions import Fraction as Q
from math import factorial
from pathlib import Path
from runpy import run_path

T = run_path(str(Path(__file__).with_name("two_gaps.py")))
PI_HI = Q(355, 113)
FLOORS = (409, 450, 464, 471, 475)


def pairs(k):
    """In block k, select one mismatch for every lag 6k-j."""
    for j in range(1, 6):
        i = max(4, j + 1)
        yield i, i + 6 * k - j


def sine(x, terms):
    # For x in [0, pi/2], an odd term count gives an upper bound.
    assert 0 <= x < Q(157, 100)
    return sum(
        (-1) ** i * x ** (2 * i + 1) / factorial(2 * i + 1) for i in range(terms)
    )


def bounds():
    """Use rational upper bounds for b and alpha, lower bounds for amplification."""
    e, eta, a = Q(1, 10000), Q(1, 1000), Q(1, 100)
    delta = Q(".019999")
    assert delta**2 > 4 * e * (1 - e)
    c = (delta + eta) / (1 - eta)
    angle = Q(".021022")
    assert sine(angle, 4) > c
    b = Q(".052414")
    assert sine(angle + PI_HI * a, 5) < b
    g, m = 10 * b**2 / (1 - 4 * b), (1 - 5 * b) / 6
    assert 0 < g < m
    alpha = Q(".539")
    # cos(alpha) <= 1 - alpha^2/2 + alpha^4/24.
    assert 1 - alpha**2 / 2 + alpha**4 / 24 < 1 - g / (2 * m)
    for q, floor in enumerate(FLOORS, 1):
        ratio = 1 if q == 1 else sine(alpha, 6) / sine(alpha / q, 7)
        assert ratio >= 1
        minimum_squared = 1 - (2 * g - g**2) / ratio**2
        target = angle + Q(floor, 1000) * PI_HI
        assert sine(target, 9) ** 2 < minimum_squared


def exact(word, words, rev):
    """The six equally weighted energies are 7j/6 in units of h/Delta."""
    assert set(pairs(1)) == {(4, 9), (4, 8), (4, 7), (5, 7), (6, 7)}
    assert word[3:9] == "111222"
    # Lag 2 then lag 1 eliminate any two nonzero coefficients in slots 4..6.
    for active in ({4, 5}, {4, 6}, {5, 6}, {4, 5, 6}):
        lag = max(active) - min(active)
        assert lag in (1, 2)
        assert len(active & {(i + lag) % 6 or 6 for i in active}) == 1
    # Positive schedule in sevenths of Delta, starting in slot 6.
    times = [0, 4, 7] + [22 + 7 * k for k in range(len(word) - 3)]
    assert "".join(T["at"](T["TAIL"][0], 6 + t) for t in times) == word
    assert all(times[j - 1] - times[i - 1] == 7 * (j - i) for i, j in pairs(1))
    assert Q(35, 6) * abs(Q(times[6] - times[0], 7) - 6) == Q(5, 6)
    T["order"](words, rev, times)


def harmonics(word, words, rev, extra):
    """The same time change acts differently on the two six-energy clocks."""
    for m in (1, 60, 1000):
        M = 1 + 6 * m
        x = Q(2, M)
        times = [Q(j) + x * (j >= 2) for j in range(len(word))]
        if extra:
            slots = [1 - x + t for t in times]
            assert all(s == i - (i <= 2) * x for i, s in enumerate(slots, 1))
            cycle = T["TAIL"][1]
            assert "".join(T["at"](cycle, i + 1) for i in range(len(slots))) == word
        else:
            slots = [5 + M * t for t in times]
            assert all(s.denominator == 1 for s in slots)
            cycle = T["TAIL"][0]
            assert "".join(T["at"](cycle, int(s)) for s in slots) == word
            assert Q(5 * M, 6) * abs(times[6] - 6) == Q(5, 3)
        if m >= 60:
            assert Q(35, 108) * PI_HI**2 * x**2 < Q(1, 10000)
        if m == 60:
            T["order"](words, rev, times)


def check():
    bounds()
    assert sum((Q(j) - Q(5, 2)) ** 2 for j in range(6)) / 6 == Q(35, 12)
    counts = [0] * len(FLOORS)
    trials = 0
    for key, _, *rows in T["A"]["read"]():
        rev = key[0]
        for menu, words, _ in rows:
            _, n, _, _, _, extra = menu
            assert menu == [21, n, 38, n, 10, extra]
            sizes = T["L"]["launches"](words, rev).sizes
            assert len(sizes) == 6 * (n // 20)
            harmonics(sizes, words, rev, extra)
            trials += 1
            if extra:
                continue
            exact(sizes, words, rev)
            assert sizes[0] == "1" and sizes[6] == "2"
            for k in range(1, n // 20):
                assert max(j for _, j in pairs(k)) == 6 * k + 3
                for i, j in pairs(k):
                    assert sizes[i - 1] == "1" and sizes[j - 1] == "2"
                counts[k - 1] += 1
    assert trials == 20 and counts == [10, 8, 6, 4, 2]
    print("All 20 native words, both controls and the five phase bounds pass.")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
