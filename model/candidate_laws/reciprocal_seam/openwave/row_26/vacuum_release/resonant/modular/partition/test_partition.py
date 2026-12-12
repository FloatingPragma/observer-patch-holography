"""Exact reconstruction from the rim reports and the two charge contrasts."""

from fractions import Fraction as F
from pathlib import Path
import runpy

code = runpy.run_path(str(Path(__file__).with_name("partition.py")))


def test_census():
    counts = code["census"]()
    assert sum(counts.values()) == 4140
    assert sum(n for (a, b, _), n in counts.items() if a and b) == 296
    assert sum(n for (_, _, s), n in counts.items() if s) == 164
    assert counts[True, True, True] == 114


def test_exact_reference():
    rows = code["instrument"]()
    letters = {z for z, _ in rows}
    assert code["criteria"](rows, {z: z for z in letters}) == (True, True, True)
    assert code["criteria"](
        rows, {z: (int(z[0] == 1) + int(z[2] == 1)) for z in letters}
    ) == (True, True, True)
    assert code["criteria"](rows, {z: 0 for z in letters}) == (True, False, True)
    # Compute the full conditional probability by enumerating each sharp word.
    mass = {}
    for z, branch in rows:
        for s in (0, 1):
            p = F(int(s == 0), 10) if branch == "quiet" else F(1, 20)
            if p:
                mass[z, s] = mass.get((z, s), 0) + p
    assert len(mass) == 14
    assert {p for p in mass.values()} == {F(1, 10), F(1, 20)}
    marginal = [sum(p for (_, j), p in mass.items() if j == s) for s in (0, 1)]
    assert marginal == [F(3, 5), F(2, 5)]
    for z, branch in rows:
        if branch == "pair":
            assert (mass[z, 1] / marginal[1]) / (mass[z, 0] / marginal[0]) == F(3, 2)


def test_cost_space():
    rows = code["instrument"]()
    # Test each basis vector of the mirror-invariant cost space.
    basis = {(min(z, z[::-1]), p) for z, m in rows for p in range(1 + (m != "quiet"))}
    assert len(basis) == 9
    for b in basis:

        def cost(z, p):
            return int((min(z, z[::-1]), p) == b)

        diagonal = [
            2 * cost(z, 0) if m == "quiet" else cost(z, 0) + cost(z, 1) for z, m in rows
        ]
        assert sum(diagonal[::2]) == sum(diagonal[1::2])
    # Breaking reflection can make a population contrast visible.
    assert rows[4][0] != rows[9][0] and rows[4][1] == rows[9][1] == "quiet"


def test_finite_controls():
    """Recompute the coarse conditional entropy and use the independent light meter."""
    import json
    from math import log

    rows = json.loads(
        (Path(__file__).resolve().parents[1] / "readings.json").read_text()
    )["rows"]

    def conditional(row):
        return -sum(
            p * log(p / sum(group))
            for letter in row["joint"]
            for group in (letter[:3], letter[3:])
            for p in group
            if p > 0
        )

    reference = conditional(rows["ordinary"])
    for row in rows.values():
        measured = conditional(row)
        assert abs(measured - row["neighbours"]) < 1e-7
        assert reference - measured >= log(1.5) * (row["from_light"] - 52 - 5e-6) - 1e-7
    hidden = rows["same_weak_light"]
    assert log(1.5) * (hidden["from_light"] - 52 - 5e-6) > 0.003385
    assert 0.003428 < reference - conditional(hidden) < 0.003429
    assert reference - conditional(rows["one_word"]) > 4.68
