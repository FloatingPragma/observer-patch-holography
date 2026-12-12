"""Can staggered electric means imitate a negative charge at A?

Each reading uses a fresh matched copy at a specified continuing c3 count.
Compare three tours on the supplied three-hexagon chart, with no intervening
writes. The decoder returns the outward sum in thirds. A charge inference
also requires a matched Gauss reference.
"""

from fractions import Fraction as F
import json

from model.candidate_laws.reciprocal_seam.electric import ElectricField, swap_term
from model.candidate_laws.reciprocal_seam.openwave.row_02.light_balance.support.medium import (
    measure as m,
)

RECEIPT = json.loads(m.reference.OUT.read_text())
CHART = RECEIPT["charts"][0]
FACES = CHART["faces"]
EDGES = [(i, j) for i, j, _ in CHART["links"]]
A, B, H = m.A, m.B, m.H
PEERS = (1553752996, B, H)


def tours(opening, delay=0):
    field = ElectricField(EDGES, opening, faces=FACES)
    assert {j for _, j, _ in field.boundary([A])} == set(PEERS)
    for _ in range(delay):
        field.step()
    readings = []
    for _ in range(3):
        total = 0
        for peer in PEERS:
            total += field.read(A, peer)
            field.step()
        readings.append(total)
    return tuple(readings)


def decode(y):
    # Each A spoke sees only stiffness 7. The three-step recurrence
    # coefficient is (11/9)^3 - 3(11/9) = -1342/729. Normalize at DC.
    a, b, c = y
    return (729 * a + 1342 * b + 729 * c) * F(1, 2800)


def test_complete_linear_response():
    # Electric unit impulses span every electric opening. Their one-step
    # advances also span the magnetic coordinates modulo electric openings,
    # since the three face rows of the magnetic kick have full rank.
    edges, boundary = m.incidence(FACES)
    assert edges == EDGES and boundary.rank() == 3
    for i, j in EDGES:
        for delay in (0, 1):
            assert decode(tours({(i, j): 1}, delay)) == (i == A) - (j == A)


def test_two_tours_can_be_fooled():
    # Empty material, zero initial magnetic mean, three supplied circulations.
    opening = dict.fromkeys(EDGES, 0)
    for face, weight in zip(FACES, (-280, 2153, -1873), strict=True):
        for i, j in m.reference.walk(face):
            opening[min(i, j), max(i, j)] += F(weight if i < j else -weight, 126)
    assert not any(ElectricField(EDGES, opening).divergence().values())
    y = tours(opening)
    assert y == (-3, -3, F(2071, 243))
    assert decode(y) == 0


def test_deliveries():
    to_a, to_968 = json.loads(m.OUT.read_text())["native"]["deliveries"]
    for receipt, expected, charge in (
        (to_a, (F(-50, 27), F(-79510, 19683), F(-32062730, 14348907)), -3),
        (to_968, (F(-40, 27), F(24520, 19683), F(-11648200, 14348907)), 0),
    ):
        y = tours(dict(zip(EDGES, receipt["kick"], strict=True)))
        assert y == expected
        assert decode(y) == charge


def test_exchange_exposes_supplied_mismatch():
    # Compare two stationary placements (A lower vs H lower). On a separate
    # all-vacant preparation, supply their difference as a static Gauss offset.
    fields, _ = m.standing(CHART, RECEIPT["source"]["load_and_thirds"])
    delta = fields[A] - fields[H]
    opening = dict(zip(EDGES, map(F, delta), strict=True))
    assert m.work(delta) == F(5, 28)
    assert tours(opening) == (-3, -3, -3)

    def after(values, at_a):
        field = ElectricField(
            EDGES, dict(zip(EDGES, map(F, values), strict=True)), faces=FACES
        )
        field.apply_term(A, B, swap_term(at_a, 0, field.read(A, B)))
        return {edge: field.read(*edge) for edge in EDGES}

    lower, upper, empty = after(fields[A], 5), after(fields[H], 4), after(delta, 0)
    real = {e: lower[e] - upper[e] for e in EDGES}
    assert empty == opening
    for experiment, expected in [(real, (0, -3)), (empty, (-3, 0))]:
        outward = ElectricField(EDGES, experiment).enclosed
        assert (decode(tours(experiment)), outward([B])) == expected
