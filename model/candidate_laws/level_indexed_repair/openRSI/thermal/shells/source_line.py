"""A stationary reference line and a local field budget. See SOURCE_LINE.md."""

from fractions import Fraction as Q
from math import gcd
from pathlib import Path
from runpy import run_path

A = run_path(str(Path(__file__).with_name("interval_action.py")))
MARGIN = Q(1, 10000)


def blocks(answers, cuts, cost):
    """The same action argument works in either mathematical orientation."""
    assert cuts[0] == 0 and cuts[-1] == len(answers) - 1
    assert all(len(set(t)) == 3 for t in zip(answers, answers[1:], answers[2:]))
    gaps = []
    for i, j in zip(cuts, cuts[1:]):
        assert len(set(answers[i : j + 1])) == j - i + 1
        gaps.append(j - i)
    assert sum(Q(d * d, d + 1) for d in gaps) == cost
    k = gaps.index(11)
    assert any(abs(a - k) == 1 and d in (1, 2, 4) for a, d in enumerate(gaps))


def inspect(ends, labels, edges):
    A["enclosures"](ends, labels, edges)
    for _, _, _, cuts, cost in A["TESTS"]:
        lo, hi = cuts[0], cuts[-1]
        word = labels[lo - 1 : hi]
        blocks(word, [j - lo for j in cuts], cost)
        blocks(word[::-1], [hi - j for j in cuts[::-1]], cost)


def hidden_turns(p, floor):
    """h and the stop spacing are one. A full turn can hide in every gap."""
    low = [Q(j, p) for j in range(p)]
    high = [v + int(j > 0) for j, v in enumerate(low)]
    for spectrum in (low, high):
        for d in range(1, p):
            # The inner product is the mean of complete sets of roots of unity.
            g = gcd(d, p)
            assert p // g > 1
            assert sorted(d * v % 1 for v in spectrum) == [
                Q(k, p) for k in range(0, p, g) for _ in range(g)
            ]
        mean = sum(spectrum) / p
        width = max(spectrum)
        T = p - 1
        assert min(2 * mean * T, 2 * (width - mean) * T) > floor
        assert width * T > floor
    assert high[-1] == 2 - Q(1, p) and high[-1] > low[-1]
    assert sum(high) / p == Q(3 * (p - 1), 2 * p) > high[-1] / 2


def fields():
    """Two calibrated cells in units h=1. Use these as algebraic controls."""
    lapse23, emit = Q(2, 3), Q(3, 2)
    lapse = (Q(1), Q(1, 2))
    received = tuple(lapse23 * emit / n for n in lapse)
    assert received == (1, 2) and min(lapse) < lapse23 < max(lapse)
    volume = Q(1, 3)
    for field, q, bound in (
        ((1, 2), Q(1, 2), Q(1, 2)),
        ((Q(1, 2), 1), Q(1, 8), Q(1, 8)),
        ((2, -2), Q(1), Q(0)),
        ((0, 0), Q(0), Q(0)),
    ):
        energy = tuple(volume * e * e / 2 for e in field)
        assert sum(w / f for w, f in zip(energy, received, strict=True)) == q
        assert (
            sum(w * n for w, n in zip(energy, lapse, strict=True)) == lapse23 * emit * q
        )
        # Raising the pilot frequency cannot increase the inferred source.
        faster = sum(w / (4 * f) for w, f in zip(energy, received, strict=True))
        assert 4 * emit * faster == emit * q
        assert (volume * sum(field)) ** 2 / (2 * volume * sum(received)) == bound <= q
    # Coherent fields on the very same cell must be added before squaring.
    assert (1 - 1) ** 2 == 0 < 1**2 + (-1) ** 2


def check():
    A["P"]["check"](inspect)
    expected = {
        (19, 5, 10): Q(137, 12),
        (19, 5, 11): Q(1321, 84),
        (40, 4, 9): Q(989, 60),
        (40, 4, 10): Q(577, 30),
    }
    for i, a, b, cuts, cost in A["TESTS"]:
        assert expected.pop((i, a, b)) == cost
        floor = cost + MARGIN
        hidden_turns(cuts[-1] - cuts[0] + 1, floor)
        # The same calibrated pilot observed with two different endpoint gains.
        for gain in (Q(2, 3), Q(4, 3)):
            f = Q(3, 2)
            T = (floor + MARGIN) / f
            V = T / gain + MARGIN
            cycles = gain * f * V
            assert cycles > f * T > floor
            for q in (Q(1, 8), Q(1, 2), Q(1)):
                assert 2 * q * cycles > 2 * q * floor
                # These particular counts are just above the threshold.
                assert (2 * q * cycles > floor) == (q >= Q(1, 2))
            assert 2 * Q(1, 8) * (4 * cycles) == cycles > floor
    assert not expected
    fields()
    print(
        "Four cycle thresholds. Reversed blocks, hidden turns and field controls pass."
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
