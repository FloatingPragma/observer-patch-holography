"""Independent word classes, coupled meter differences and charged path tests."""

from fractions import Fraction as F
from itertools import product
import json

from model.candidate_laws.reciprocal_seam.electric import (
    CHARGE_THIRDS,
    ElectricField,
    repair_terms,
    swap_term,
)
from . import measure as m

DATA = json.loads(m.OUT.read_bytes())


def test_replay_and_edges():
    assert m.run() == DATA
    x, y, z = m.PATH
    edges = [(x, y), (z, y), *zip((y, *m.BRANCH[:-1]), m.BRANCH, strict=True)]
    for w in m.words(3):
        active = [m.ID[k] for k in w]
        k = -sum(CHARGE_THIRDS[i] for i in active) // 3
        stocks = dict(
            zip(
                m.PATH + m.BRANCH,
                active + [1, 2, 3] * k + [4] * (9 - 3 * k),
                strict=True,
            )
        )
        path, exterior = m.outward(w)
        f = ElectricField(edges, dict(zip(edges, path + exterior, strict=True)))
        assert f.divergence() == {i: CHARGE_THIRDS[s] for i, s in stocks.items()}
        assert len(repair_terms(stocks[y], stocks[m.BRANCH[0]])) == 1
        for i, j in ((x, y), (y, z)):
            old = f.read(i, j)
            for t in (
                *repair_terms(stocks[i], stocks[j], old),
                swap_term(stocks[i], stocks[j], old),
            ):
                g = ElectricField(edges, dict(zip(edges, path + exterior, strict=True)))
                g.apply_term(i, j, t)
                assert g.enclosed([i]) == CHARGE_THIRDS[t.left]
                assert g.enclosed([j]) == CHARGE_THIRDS[t.right]
                assert all(g.read(a, b) == f.read(a, b) for a, b in edges[2:])


def test_connected_classes_and_local_offsets():
    # Work differences fix one arbitrary value per connected component.
    # Test the component labels without building the local design matrix.
    for n in (2, 3):
        graph = {w: {w} for w in m.words(n)}
        for _, a, b in m.records(n):
            graph[a].add(b)
            graph[b].add(a)
        for w in graph:
            reach = set()
            todo = [w]
            while todo:
                a = todo.pop()
                if a not in reach:
                    reach.add(a)
                    todo.extend(graph[a] - reach)
            assert reach == {a for a in graph if m.loads(w) == m.loads(a)}
    # Combine endpoint variations with an arbitrary middle stock. With
    # three sites the (U,L) counts of each endpoint run over all four bits.
    # Vanishing mixed differences leave a plane on the count grid.
    import sympy as sp

    grid = sp.eye(16)

    def value(a, b, c):
        u, lower = m.loads(a + b + c)
        return grid.row(4 * u + lower)

    checks = [
        value(a, b, c) - value(a, b, "V") - value("V", b, c) + value("V", b, "V")
        for a, b, c in product(m.LETTERS, repeat=3)
    ]
    assert sp.Matrix.vstack(*checks).rank() == 16 - 3
    assert DATA["two_links"]["work_rank"] == 25
    assert DATA["two_links"]["with_one_gap"] == 26
    assert DATA["two_links"]["with_one_gap_and_one_insertion"] == 27
    assert DATA["one_link"]["with_all_gaps"] == 11


def test_arbitrary_local_recovery_and_failure():
    # Avoid the rank matrix. Test every individual entrance of either table.
    for index in (0, 1):
        for label in m.words(2):
            result = m.read(lambda w: int(w[index : index + 2] == label))
            assert result["miss"] == "0"

            def pair(b):
                return int(("L" + b + "V")[index : index + 2] == label) - int(
                    ("V" + b + "V")[index : index + 2] == label
                )

            assert int(result["partner_change"]) == pair("U") - pair("V")
    controls = DATA["controls"]
    assert controls["contacts_plus_end_to_end"]["miss"] == "1"
    assert controls["two_path_fields"]["prediction"] == "1/4"
    active = controls["two_contacts"]
    assert active["partner_change"] == "-33/2"
    assert active["direct"] == active["prediction"] == "-8"
    shifted = controls["contacts_plus_one_per_load"]
    assert {
        k: F(shifted[k]) - F(active[k]) for k in active if shifted[k] != active[k]
    } == {"upper_at_C": 1, "prediction": 1, "direct": 1}


def test_actual_odd_probabilities_and_counterprices():
    for w in m.words(3):
        mean = F(0)
        for j in (0, 1):
            a, b = (m.ID[c] for c in w[j : j + 2])
            # Obtain the sharp diagonal element from the full signed exchange.
            v = swap_term(a, b)
            overlap = int((v.left, v.right, v.flux) == (a, b, 0))
            na, nb = (int(x != 0) + int(x == 6) for x in (a, b))
            mean += 8 * (na - nb) ** 2 + F(1 - overlap, 2)
        assert F(m.contact(w)) == mean
    for _, a, b in m.records(3):
        assert sum(m.loads(a)) == sum(m.loads(b))
