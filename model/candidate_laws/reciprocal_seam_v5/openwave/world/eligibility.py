"""Classify the primary word pairs using four other electric readings."""

import json
from collections import Counter
from fractions import Fraction

from . import stress

UNIT = 1 << 14
GUARD = 4
READ = (7, 9, 10)
TARGET = 11


def histories(reg):
    """Group exact weights by fields, public incoming loads and terminal loads."""
    names, edges, rows = reg
    law = stress.law
    codes = list(zip(law.LOADS, law.Q, strict=True))
    start = {}
    for row in rows:
        for h, m, q in zip(
            row["owners"], row["incoming"], row["charges_in"], strict=True
        ):
            start.setdefault(h - stress.BASE, codes.index((m, q)))
    initial = [start[h] for h in names]
    native = law.primary(initial, edges, [0] * len(edges))
    records = Counter()
    for (final, field, tape), amplitude in native.items():
        # On a sharp input the collar and this cut's one write fix its branch.
        # Equal loads, one-unit and two-unit differences cost 0, 1 and 2 bits.
        stocks = initial.copy()
        weight = UNIT
        for (i, j, m, n, collar), flux in zip(tape, field, strict=True):
            a, b = stocks[i], stocks[j]
            assert (law.LOADS[a], law.LOADS[b]) == (m, n)
            outputs = law.write(a, b)
            assert len(outputs) == 1 << abs(m - n) and weight % len(outputs) == 0
            weight //= len(outputs)
            [branch] = [t for t in outputs if t.collar == collar and t.flux == flux]
            stocks[i], stocks[j] = branch.left, branch.right
        assert tuple(stocks) == final
        assert abs(abs(amplitude) ** 2 - weight / UNIT) < 1e-14
        public = tuple(row[2:4] for row in tape)
        records[field, public, tuple(law.LOADS[i] for i in final)] += weight
    assert (
        len(native) == 1536 and len(records) == 1150 and sum(records.values()) == UNIT
    )
    return records


def groups(reg):
    """Full field tuple to reference weight in units of 1/16384."""
    totals = Counter()
    for (field, _, _), weight in histories(reg).items():
        totals[field] += weight
    return dict(sorted(totals.items()))


def classify(field):
    """Return the zero count z, or zero for an unpaired word on this support."""
    if field[GUARD] != 3:
        return 0
    return sum(field[i] == 0 for i in READ)


def partner(field, j):
    return field[:TARGET] + (-3 * j,) + field[TARGET + 1 :]


def report():
    weights = groups(stress.panel())
    counts = Counter()
    pooled = Counter()
    unguarded = Counter()
    for field, weight in weights.items():
        z = classify(field)
        j = int(field[TARGET] != 0)
        assert field[TARGET] == -3 * j
        x, y = (weights.get(partner(field, b), 0) for b in (0, 1))
        assert x > 0 and bool(z) == bool(y)
        if z:
            assert Fraction(x, y) == Fraction(z + 1, z)
        if not j:
            counts[z] += 1
        pooled[z, j] += weight
        if all(field[i] == 0 for i in READ):
            unguarded[j] += weight
    return {
        "unit": UNIT,
        "words": len(weights),
        "unpaired": counts[0],
        "pairs": [counts[z] for z in (1, 2, 3)],
        "weights_by_z": [[pooled[z, 0], pooled[z, 1]] for z in range(4)],
        "three_zeros_without_guard": [unguarded[0], unguarded[1]],
    }


if __name__ == "__main__":
    print(json.dumps(report(), indent=2))
