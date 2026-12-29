"""Recover reversible displacements from the old paid single-probe tables."""

from collections import Counter
from itertools import combinations_with_replacement, product
from pathlib import Path
import runpy

HERE = Path(__file__).resolve().parent
OLD = runpy.run_path(str(HERE.parent / "read.py"))
BATCH = {"A": (0, 0, 1, 3), "B": (0, 1, 1, 4), "C": (1, 1, 2, 4)}
ZERO = (0, 0)


def add(*values):
    return sum(x for x, _ in values) % 40, sum(y for _, y in values) % 8


def scale(n, v):
    return n * v[0] % 40, n * v[1] % 8


def instrument():
    books = OLD["load"](OLD["PARTICLES"] / "charge/buried_target/books.json.gz")
    doors, rooted, step, exit_at = OLD["calibration"](books)
    coordinates, increments = OLD["check_group"](rooted, step)
    signature = {
        coordinates[h]: tuple(
            e for i in range(6) for e in (exit_at[h, i], exit_at[step[h, i], i])
        )
        for h in rooted
    }
    assert len(set(signature.values())) == 320
    # Moving one grant from a door to its three neighbours after a
    # full turn of three paid issues gives exactly this relation.
    for i, d in enumerate(increments):
        assert scale(3, d) == add(increments[i - 1], increments[(i + 1) % 6])
    return books, increments, signature, coordinates


def census(shifts):
    def value(indices):
        return add(*(shifts[i] for i in indices))

    # Count distinct shifts available in BOTH directions at this cost.
    both = []
    for n in range(5):
        reachable = {value(p) for p in combinations_with_replacement(range(6), n)}
        reversible = {
            v for v in reachable
            if v[0] % 5 == 0 and scale(-1, v) in reachable and scale(-1, v) != v
        }
        both.append(len(reversible))
    assert both == [0, 0, 0, 0, 18]
    for r in range(6):
        a, b = [value((i + r) % 6 for i in BATCH[key]) for key in "AB"]
        assert a[0] % 5 == 0 and add(a, b) == ZERO
        assert len({scale(i, a) for i in range(8)}) == 8 and scale(8, a) == ZERO

    pulse = {key: value(sites) for key, sites in BATCH.items()}
    a, c = pulse["A"], pulse["C"]
    assert a == (30, 1) and c == (5, 2)
    assert {add(scale(i, a), scale(j, c)) for i, j in product(range(8), repeat=2)} == {
        (x, y) for x, y in product(range(0, 40, 5), range(8))
    }
    return pulse


def cost(signature, shift):
    """Misses of an enrolled catcher over twelve actual probe transfers per opening."""
    return sum(
        a != b for q, blank in signature.items()
        for a, b in zip(blank, signature[add(q, shift)], strict=True)
    )


def orbit(increments, signature):
    pulse = census(increments)
    costs = []
    for n in range(9):
        delta = scale(n, pulse["A"])
        assert Counter(signature.values()) == Counter(signature[add(q, delta)] for q in signature)
        costs.append(cost(signature, delta))
    assert costs == costs[::-1] and costs[0] == 0 < costs[1]
    # The metric bound holds separately for each chosen probe slot,
    # including a nonuniform price on the twelve slots.
    for i in range(12):
        rows = {q: (probe[i],) for q, probe in signature.items()}
        for p in pulse.values():
            assert cost(rows, scale(2, p)) <= 2 * cost(rows, p)
    return costs


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    _, shifts, signatures, _ = instrument()
    print("Signed translations", census(shifts))
    print("Missed catcher counts", orbit(shifts, signatures))
