"""Cross-check by projecting onto the circulating part alone, with no Poisson inverse."""

from collections import Counter
from fractions import Fraction as F
import json

import sympy as sp

from model.candidate_laws.reciprocal_seam.electric import repair_terms, swap_term
from model.candidate_laws.reciprocal_seam.openwave.row_02.ring_reference.copies import (
    measure as m,
)

DATA = json.loads(m.OUT.read_text())


def test_contacts():
    assert json.loads(json.dumps(m.run())) == DATA
    outcomes = Counter()
    for entry in repair_terms(6, 0, F(-3, 2)):
        outcomes[entry.left, entry.right, entry.flux] += (
            abs(complex(entry.amplitude)) ** 2
        )
    assert outcomes == {(5, 4, F(-3, 2)): 0.5, (4, 5, F(3, 2)): 0.5}
    # An unsplit double has the identical electric write. A further ordinary
    # comparison separates it from either product by its new strict opening.
    other = swap_term(6, 0, F(-3, 2))
    assert (other.left, other.right, other.flux) == (0, 6, F(3, 2))
    assert len(repair_terms(other.left, other.right)) == 4
    assert len(repair_terms(4, 5)) == len(repair_terms(5, 4)) == 1


def test_radiation():
    for name in ("separated", "connected"):
        data = DATA[name]
        walks = [set(zip(f, f[1:] + f[:1], strict=True)) for f in data["faces"]]
        # Each face has length six. Shared edges have opposite orientation.
        assert all(len(w) == 6 for w in walks)
        gram = sp.Matrix(
            [
                [len(w & v) - len(w & {(b, a) for a, b in v}) for v in walks]
                for w in walks
            ]
        )
        columns = sp.Matrix(
            [
                [int((x, y) in w) - int((y, x) in w) for x, y in m.CONTACTS]
                for w in walks
            ]
        )
        # The cost is the squared length of the projection of the pulse onto the face span.
        projected = columns.T * gram.inv() * columns / 4
        for bits, trial in data["trials"].items():
            b = sp.Matrix(list(map(int, bits)))
            assert b.dot(projected * b) == F(trial["radiation"])
        assert 2 * projected[0, 1] == F(data["interaction"])
    assert DATA["separated"]["joint_prediction"] == "1/12"
    assert DATA["connected"]["interaction"] == "-11/1092"
    assert DATA["connected"]["joint_prediction"] == "7/52"


def test_filter():
    # A zero magnetic mean starts at 1 and 1−x/9, then follows the free recurrence.
    x = sp.Symbol("x")
    modes = [1, 1 - x / 9]
    for _ in range(3):
        modes.append((2 - x / 9) * modes[-1] - modes[-2])
    assert (
        sp.expand(
            m.stationary(modes) - (1 - x / 6) * (1 - x / 7) * (x * x - 11 * x + 26) / 26
        )
        == 0
    )
    bad = list(map(F, DATA["connected"]["trials"]["10"]["change"][1]))
    bad[2] = 0
    assert m.stationary(bad) != F(11, 182)


def test_alternatives():
    single = DATA["separated"]["placements"]
    full = DATA["connected"]["placements"]
    assert len(single) == 15 and len(full) == 45
    assert sum(r["stationary"] == "4/9" for r in single) == 4
    assert single[0]["stationary"] == "4/9"
    levels = sorted({F(r["stationary"]) for r in full})
    assert levels[:2] == [F(46, 117), F(4, 9)]
    assert {
        tuple(x - m.BASE for x in r["lowers"])
        for r in full
        if F(r["stationary"]) == levels[0]
    } == {(667, 1016), (688, 999)}
    assert (
        levels[1] - levels[0]
        == F(2, 39)
        < F(DATA["connected"]["trials"]["10"]["stationary"]) - levels[0]
        == F(17, 273)
    )
