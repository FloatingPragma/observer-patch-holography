from fractions import Fraction as Q
import json
from model.candidate_laws.reciprocal_seam.openwave.row_26.catalogue_source.stress.total.retained.ledger.imports import (
    read as m,
)


def test_receiver_and_supplier():
    q = m.run()
    assert q == json.loads((m.HERE / "readings.json").read_text())
    for arm, record in q["arms"].items():
        for direction in ("forward", "back"):
            lines = [[Q(v) for v in row] for row in record[direction]["steps"]]
            assert sum(max(0, sum(row[:3])) for row in lines) == 91
            assert (
                sum(max(0, row[3]) for row in lines)
                == {"L": Q(11, 102), "H": Q(1, 17)}[arm]
            )
        whole = record["forward"]["steps"]
        assert whole == [
            [str(-Q(x)) for x in s] for s in reversed(record["back"]["steps"])
        ]
        assert len(record["service_terms"]) == 4
        assert [whole[j] for j, e in enumerate(m.STROKES) if e == m.B] == [
            ["17", "-17", "0", "0"],
            ["0"] * 4,
        ]
        assert all(
            not sum(map(Q, x))
            for x in zip(
                *(v for v, e in zip(whole, m.STROKES, strict=True) if e != m.B),
                strict=True,
            )
        )
    assert q["missing_vacancy"]["totals"] == ["17", "0", "0", "0"]
    assert [Q(z * z, 36) for z in q["charged"]] == [0, Q(1, 4), 0, 0]


def test_independent_local_prices():
    # 1593 is the degree-two vacancy the exterior follows.
    # 1595 is the receiving degree-two site.
    edges = m.graph(False)
    for a, b in ((1593, 1595), (1595, 1593)):
        assert len([e for e in edges if a in e]) == 2
        assert sorted(y if a == x else x for x, y in edges if a in (x, y)) == (
            [1546, 1598] if a == 1593 else [1592, 1594]
        )
        assert (min(a, b), max(a, b)) not in edges
    assert m.energy(4, 0) == Q(17, 2)
    assert m.energy(4, 4) == m.energy(0, 0) == 0


def test_isolated_star_spectra():
    # Twice the Hamiltonian on the six neutral sites. The permutation
    # interchanging the two ends and both pairs of leaves conjugates it to itself.
    def column(k):
        y = {k: 0}
        for i, j in ((0, 1), (0, 2), (1, 3), (0, 4), (1, 5)):
            if (k >> i ^ k >> j) & 1:
                y[k] += 17
                y[k ^ 1 << i ^ 1 << j] = -1
        return y

    def mirror(k):
        return ((k & 21) << 1) | ((k & 42) >> 1)

    for k in range(64):
        assert column(mirror(k)) == {mirror(i): v for i, v in column(k).items()}
    assert mirror(2) == 1
    assert mirror(49) == 50
    assert mirror(17) != 18
