"""Weak-pair agreement rates, spectator controls and the paid signed-target records."""

from fractions import Fraction as F
from itertools import product
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
PAID = HERE.parents[2] / "matter/spin/charged_catch"


def on_basis(axis, left, right):
    """(sigma_axis tensor sigma_axis)|left,right>, real even for the Y pair."""
    if axis == "z":
        return (left, right), (-1) ** (left + right)
    if axis == "x":
        return (1 - left, 1 - right), 1
    assert axis == "y"
    return (1 - left, 1 - right), -((-1) ** (left + right))


def agreements(axis, state):
    transformed = {}
    for bits, amp in state.items():
        target, sign = on_basis(axis, *bits)
        transformed[target] = sign * amp
    norm = sum(amp**2 for amp in state.values())
    correlation = sum(state[k] * transformed[k] for k in state) / F(norm)
    return (1 + correlation) / 2


def weak_pair():
    # All three operators are diagonal in this complete orthogonal basis.
    bell = [
        {(0, 1): 1, (1, 0): -1},
        {(0, 1): 1, (1, 0): 1},
        {(0, 0): 1, (1, 1): 1},
        {(0, 0): 1, (1, 1): -1},
    ]
    for i, state in enumerate(bell):
        row = []
        for axis in "zxy":
            e = agreements(axis, state)
            assert e in (0, 1)
            # Exact extremal expectations imply eigenspaces of the effects.
            row.append(e)
        assert tuple(row) == ((0, 0, 0), (0, 1, 1), (1, 1, 0), (1, 0, 1))[i]
        assert sum(row) == 2 * (i != 0)
        assert row[0] + row[1] >= (i != 0)
    # An opposite analyzer x orientation on the second arm fakes the singlet.
    triplet = bell[1]
    assert agreements("z", triplet) == 1 - agreements("x", triplet) == 0


def antisymmetric_control(overlap, p):
    """Opposite weak inputs, pure spectators with real overlap; upper-mode retention p."""
    # Two branch vectors in each weak sector have parallel or antiparallel
    # spectator ordering. Squared norm of their sum/difference uses swap.
    swap = overlap**2
    accepted, symmetric = F(1, 2), (1 - swap) / 4
    equal = 4 * p * (1 - p) * symmetric / accepted
    return accepted, equal


def exact_pair_controls():
    assert antisymmetric_control(F(1), F(1, 2)) == (F(1, 2), 0)
    assert antisymmetric_control(F(0), F(1, 2)) == (F(1, 2), F(1, 2))
    assert antisymmetric_control(F(3, 5), F(1, 5)) == (F(1, 2), F(128, 625))
    # Check the accepted output by expanding both independently rotated arms.
    # cos,sin=3/5,4/5 and the distinct spectator basis kept throughout.
    c, s = F(3, 5), F(4, 5)
    amplitudes = {}
    for a, b, f, g in product(range(2), repeat=4):
        first, second = (c, s), (-s, c)
        spectator = (c, s)
        direct = first[a] * second[b] * (f == 0) * spectator[g]
        exchange = second[a] * first[b] * spectator[f] * (g == 0)
        amplitudes[a, b, f, g] = (direct - exchange) / 2
    passed = sum(v**2 for v in amplitudes.values())
    same = sum(v**2 for (a, b, _, _), v in amplitudes.items() if a == b)
    assert (passed, same / passed) == antisymmetric_control(c, c**2)


def charged_readout():
    prior = run_path(str(PAID / "read.py"))
    prior["main"]()  # Bilateral tickets, signed calibration, preparation and the erase.
    rows = prior["load"](PAID / "books.json.gz")
    for sense in (-1, 1):
        for source in ("flight", "substitute", "diverted", "dark"):
            arms = rows[f"{sense}/{source}"]["arms"]
            decoded = []
            for k in range(3):
                cut = arms[f"{k}/0"]["stages"]["test"]
                decoded.append(tuple(prior["decode"](prior["clocks"](cut))))
            lit = source in ("flight", "substitute")
            assert len(set(decoded)) == (3 if lit else 1)
            if lit:
                distinct = sum(a != b for a, b in product(decoded, repeat=2))
                assert distinct == 6
                assert F(distinct, 2 * 9) == F(1, 3)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    weak_pair()
    exact_pair_controls()
    charged_readout()
    print("Two matched bases bound weak triplet weight; three give it exactly.")
    print(
        "Signed X: 6/9 independent setting pairs have perfectly distinguishable outputs."
    )
    print(
        "If admitted as spectators, conditional equal weak labels are >=1/3 on the mixture."
    )
