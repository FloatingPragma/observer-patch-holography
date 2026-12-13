"""Read both counts using all 100 faces and native signed exchange terms."""

from collections import Counter
from fractions import Fraction as F
import json
import sympy as sp
from model.candidate_laws.reciprocal_seam.electric import swap_term
from . import measure as m

DATA = json.loads(m.OUT.read_bytes())


def test_gap_and_single_contact_resolution():
    assert DATA == m.run()
    assert F(DATA["clock"]["gap"]) == F(1, 6)
    case = DATA["trials"]["single"]
    a, b = map(F, case["responses"])
    assert a == F(1, 18) and b == F(25, 648)
    assert F(case["held_price"]) == F(25, 216)
    error = F(1, 100)
    assert a - error > b + error / 2 > 0


def all_faces():
    data = [
        json.loads(k.read_bytes())
        for k in (m.star.leak.halo.PARENT, m.star.leak.halo.HALO)
    ]
    faces = []
    for group in data[0]["faces"] + data[1]["faces"]:
        signs = Counter()
        for ring in group:
            for a, b in zip(ring, ring[1:] + ring[:1], strict=True):
                signs[min(a, b), max(a, b)] += 1 if a < b else -1
        faces.append((len(group), [(e, d) for e, d in signs.items() if d]))
    return faces


def test_two_free_counts_on_full_halo():
    # Reconstruct the two gradients directly as potential differences.
    faces = all_faces()
    assert len(faces) == 100

    def edge(a, b):
        return (min(a, b), max(a, b))

    all_edges = {e for _, rim in faces for e, _ in rim}

    def read(volt):
        return [str((1 if b < a else -1) * volt[edge(a, b)]) for a, b in m.star.WORD]

    for key, case in DATA["trials"].items():
        for side, high in (("high", True), ("low", False)):
            centres = set(m.star.MAIN)

            def potential(a):
                return -int(a in centres) - int(
                    high and a in (centres | set(dict(m.star.WORD)))
                )

            volt = {(a, b): F(potential(a) - potential(b)) for a, b in all_edges}
            stocks = {
                x: int(high == j) for pair in m.star.WORD for j, x in enumerate(pair)
            }
            assert all(sum(d * volt[e] for e, d in rim) == 0 for _, rim in faces)

            def swap():
                for i in case["selected"]:
                    a, b = edge(*m.star.WORD[i])
                    w = swap_term(stocks[a], stocks[b], volt[a, b])
                    stocks[a], stocks[b] = w.left, w.right
                    volt[a, b] = w.flux

            rows = [read(volt)]
            before = stocks.copy()
            swap()
            magnetic = [F(0)] * len(faces)
            for step in (1, 2):
                for i, (area, rim) in enumerate(faces):
                    magnetic[i] -= sum(d * volt[e] for e, d in rim) / (3 * area)
                for b, (_, rim) in zip(magnetic, faces, strict=True):
                    for e, d in rim:
                        volt[e] += d * b / 3
                if step == 1:
                    swap()
                rows.append(read(volt))
                assert stocks == before
            assert rows == case["means"][side], key


def test_unequal_time_bracket_and_all_directions():
    _, _, _, P, C, A = m.chart()
    R, T, _ = m.matrix_proof(P, C, A)
    # Rows are [E_j(0), ·]/(iκ) on each tested seam. Advance the second
    # argument by the field rule, outside all material preparations.
    e = sp.zeros(6, C.rows)
    flux = P.T * C
    for n, target in ((1, R / 18), (2, R / 18 - T / 324)):
        flux -= e * C / 3
        e += flux * A.inv() * C.T / 3
        assert e * P / (6 * n) == target
    for M in (T - sp.Rational(18, 5) * R, 8 * R - T):
        assert M.nullspace() == [sp.ones(6, 1)]
        assert M[:5, :5].is_positive_definite


def test_uniform_and_alternating_controls():
    flat = DATA["trials"]["uniform"]
    assert flat["responses"] == ["0", "0"] and flat["held_price"] is None
    for bank in flat["means"].values():
        assert bank[0] == bank[1] == bank[2]
    alt = DATA["trials"]["alternating"]
    assert alt["responses"] == ["2/9", "85/648"]
    assert alt["held_price"] == "85/864"
