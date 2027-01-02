"""Every third launch. See FIRST_PERIOD.md. Run python3 -IBS first_period.py."""

from fractions import Fraction as Q
from itertools import combinations
from math import gcd
from pathlib import Path
from runpy import run_path

T = run_path(str(Path(__file__).with_name("two_gaps.py")))
L = T["L"]
A = L["A"]


def native():
    rows = 0
    for key, opening, *purchases in A["read"]():
        assert key[1:] == [0, 0, 1, 113, 118] and opening[0] == [121, 122]
        for (_, n, _, n2, _, extra), words, marks in purchases:
            assert n == n2
            r = n // 20
            raw = marks[1]
            assert raw == [120 + 3 * (j // 3) for j in range(6 * r)]
            taken = L["launches"](words, key[0]).sizes[::3]
            assert taken == ("1" * (2 * r) if extra else "11" + "21" * (r - 1))
            assert L["period"](taken) == (1 if extra else 2 * r - 1)
            for p, q, beta in ((20, 19, Q(98, 117)), (79, 77, Q(391, 468))):
                period = 3 * (p + q)
                for clip in (False, True):
                    dates = [
                        p * j + q * (max(0, t - 121) if clip else t - 121)
                        for j, t in enumerate(raw, 1)
                    ]
                    T["order"](words, key[0], dates)
                    dates = dates[::3]
                    assert Q(dates[1] - dates[0], period) == (beta if clip else 1)
                    assert all(
                        b - a == period
                        for a, b in zip(dates[1:-1], dates[2:], strict=True)
                    )
            if not extra:
                book = A["P"]["decode"](words, key[0])[23]
                ends = [j for j in range(1, len(book)) if book[j] * book[j - 1] < 0]
                assert ends[24:30] == [33, 34, 35, 36, 38, 40]
                assert book[36:38] == ([38, 10] if key[0] else [10, 38])
                assert book[38:40] == [-40, -10]
                if r >= 3:
                    assert taken[:6] == "112121"
                    assert all(
                        taken[1] != taken[1 + d] and taken[0] != taken[1 + d]
                        for d in (1, 3)
                    )
            rows += 1
    assert rows == 20


def crossing(a, b, indices):
    # Sort the phases modulo a turn. Chords cross strictly iff signs alternate.
    cyc = sorted((n * a % (2 * b), n % 2) for n in indices)
    assert len(set(x for x, _ in cyc)) == len(indices)
    return [s for _, s in cyc] == [0, 1, 0, 1]


def levels():
    for a, b in ((98, 117), (391, 468)):
        assert gcd(a, b) == 1
        assert Q(1, 7) < 1 - Q(a, b) < Q(1, 6)
        odds = range(1, 2 * b, 2)
        exact = [j for j in odds if a * j % (2 * b) == 0]
        if b == 117:
            assert exact == [117]
        else:
            assert not exact and a * 79 % (2 * b) in (1, 2 * b - 1)
        for n in range(4, 7):
            assert not any(crossing(a, b, t) for t in combinations(range(n + 1), 4))
        assert crossing(a, b, (0, 1, 2, 7))
        assert [a * n % (2 * b) for n in (0, 1, 2, 7)] == sorted(
            a * n % (2 * b) for n in (0, 1, 2, 7)
        )
    # For eleven uniform samples, any six spectral phases.
    assert 300 * Q(1, 50) ** 2 < (11 * Q(58, 100) - 6) ** 2
    assert Q(392, 468) == Q(98, 117)
    assert 391 * 79 % 936 == 1
    assert all(391 * n % 2 for n in range(1, 936, 2))


def check():
    native()
    levels()
    print(
        "20 purchases. Raw and clipped mark dates, posting groups and phase tests agree."
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
