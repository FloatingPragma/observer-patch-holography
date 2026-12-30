"""Exact overlap calculation for four orders at the same three local gateways.

The code, coherent probes and readout are supplied. Only the four-ticket
words are read from the level-indexed repair records.
"""

from collections import Counter
from fractions import Fraction as Q
from functools import cache
from itertools import combinations
from pathlib import Path
from runpy import run_path
from typing import NamedTuple


HERE = Path(__file__).resolve().parent
BASE = run_path(str(HERE / "read.py"))
load = BASE["load"]


class Scalar(NamedTuple):
    """a + b/sqrt(5)."""

    a: Q
    b: Q = Q(0)

    def __add__(self, other):
        return Scalar(self.a + other.a, self.b + other.b)

    def __mul__(self, other):
        return Scalar(self.a * other.a + self.b * other.b * Q(1, 5),
                      self.a * other.b + self.b * other.a)


ONE = Scalar(Q(1))
ZERO = Scalar(Q(0))
NEAR = Scalar(Q(0), Q(-1))
ORDERS = ("bcaa", "acba", "abca", "baca")
ROOTS = (Scalar(Q(1, 5), Q(4, 5)), Scalar(Q(1, 5), Q(-4, 5)), Scalar(Q(-3, 5)))
WEIGHTS = (512829, 3172575, 4328125, 2734375)


@cache
def half_trace(word, near=NEAR):
    """Clifford recurrence for strings of an even number of half turns."""
    assert len(word) % 2 == 0
    if not word:
        return ONE
    total = ZERO
    for j in range(1, len(word)):
        dot = ONE if word[0] == word[j] else near
        sign = Scalar(Q(1 if j % 2 else -1))
        total += sign * dot * half_trace(word[1:j] + word[j+1:], near)
    return total


def overlap(x):
    """Purified parallel input. U[k] is the trace on the symmetric k-th power."""
    traces = [ONE, Scalar(Q(2)) * x]
    for k in range(2, 7):
        traces.append(traces[1] * traces[k-1] + Scalar(Q(-1)) * traces[k-2])
    return sum((Scalar(Q(w, (2*j+1) * sum(WEIGHTS))) * traces[2*j]
                for j, w in enumerate(WEIGHTS)), ZERO)


def read_order(pages, charts, fork, relay, driver, trap):
    """Use a receiver's own sides, not its incoming priority indices."""
    doors, incoming = charts[str(fork)]
    names = {relay: "a", driver: "b", trap: "c"}
    assert set(doors) == set(names)
    sequence = []
    for code in bytes.fromhex(pages[str(fork)]):
        assert code < 6
        if code < 3:
            sequence.append("-" + names[doors[code]])
        else:
            sequence.append("+" + names[incoming[code-3]])
    assert sorted(sequence) == ["+a", "+b", "-a", "-c"]
    return "".join(entry[1] for entry in sequence)


def histories():
    routes = load(BASE["ROUND"] / "books.json.gz")
    for archive in ("books", "pilot", "side"):
        for key, group in load(HERE / f"{archive}.json.gz").items():
            old = routes[key]
            fork, relay = old["path"][-1], old["path"][-2]
            for trials in (group.values() if archive == "side" else [group]):
                for name, row in trials.items():
                    yield name, read_order(row["pages"], row["charts"], fork, relay,
                                           old["driver"], old["trap"])
    for key, row in load(HERE / "echoes.json.gz").items():
        mode, _, name = key.split("/")
        if mode != "divert":
            charts = {u: [c["doors"], c["incoming"]] for u, c in row["charts"].items()}
            yield name, read_order(row["pilot"], charts, 1994, 2011, 1999, 2037)


def check():
    # Chronological words. Trace is unchanged by cyclic permutation or
    # reversal of an even product of these Hermitian Pauli matrices.
    early, late, joint_a, joint_b = ORDERS
    assert half_trace(early) == half_trace(late) == half_trace(joint_a) == NEAR
    assert half_trace(joint_b) != NEAR
    assert sum(WEIGHTS) == 10747904 and min(WEIGHTS) > 0
    assert overlap(ONE) == ONE
    assert [half_trace(early[::-1] + w) for w in ORDERS[1:]] == list(ROOTS)
    assert len({x*x for x in ROOTS}) == 3 and all(x != ZERO for x in ROOTS)
    for left, right in combinations(ORDERS, 2):
        x = half_trace(left[::-1] + right)
        assert x in ROOTS and overlap(x) == ZERO
    # Changing to untwisted axes exchanges two of the reference predictions.
    plain = Scalar(Q(0), Q(1))
    assert [half_trace(early[::-1] + w, plain) for w in ORDERS[1:]] == [
        ROOTS[1], ROOTS[0], ROOTS[2]
    ]
    totals = Counter()
    for setting, word in histories():
        matches = [candidate for candidate in ORDERS
                   if overlap(half_trace(candidate[::-1] + word)) == ONE]
        assert matches == [word]
        assert setting == {early: "early", late: "late",
                           joint_a: "together", joint_b: "together"}[word]
        totals[word] += 1
    assert sum(totals.values()) == 204 and set(totals) == set(ORDERS)
    return totals


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Use assertions")
    print(check())
