"""Check the directed arrival inequalities as affine forms, in units T=1."""

from fractions import Fraction as Q
import json
from pathlib import Path


def test_arrivals():
    rec = json.loads(Path(__file__).with_name("outside_pulse.json").read_text())
    for rates in [
        rec["reference"],
        *(a for pair in rec["arms"].values() for a in pair),
    ]:
        for edge in ([1, 4], [4, 1]):
            j = rec["edges"].index(edge)
            signed = [age[j][2] - age[j][3] for age in rates]
            assert signed[:2] == [0, 0]
            assert signed[2] < -rec["unit"] / 40


def test_directed_bound():
    # The first triple traverses 1→4 directly. The remaining three
    # compare separate launches 4→3, 3→2 and 2→1, all on fresh copies.
    cycle = [(1, 4, 0), (4, 3, 0), (3, 2, 1), (2, 1, 0)]
    for direction in (1, -1):
        # Coefficients of T, D, ηT, t and six independent offsets.
        total = [0] * 10
        for i, j, k in cycle:
            if direction < 0:
                i, j = j, i
            n = abs(i - j)
            total[0] += n
            total[1] -= n
            total[2] += 2
            total[3] += (-1) ** j * (k + n) - (-1) ** i * k
            total[4 + j] += 1
            total[4 + i] -= 1
        assert total == [6, -6, 8, 4 * direction] + [0] * 6


def test_one_appointment_counterexample():
    t = Q(1, 10)

    def stamp(i, k):
        return t * (0, 3, 2, 5, 4, 7)[i] + k * (1 + (-1) ** i * t)

    def elapsed(i, j, k, n):
        return stamp(j, k + n) - stamp(i, k)

    for i, j, k in [(i, i + 1, 1 - i % 2) for i in range(5)] + [(0, 5, 1)]:
        assert elapsed(i, j, k, j - i) == elapsed(j, i, k, j - i) == j - i
    for i, j, n in [(0, 1, 2), (1, 0, 2), (4, 0, 4), (0, 4, 5)]:
        assert elapsed(i, j, 0, n) >= abs(j - i)
    assert elapsed(1, 4, 0, 3) == 3 + 4 * t
    assert elapsed(4, 1, 0, 3) == 3 - 4 * t
