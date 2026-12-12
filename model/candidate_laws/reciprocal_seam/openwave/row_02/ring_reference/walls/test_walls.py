"""Check the electric charges directly and remove the three loop circulations."""

from fractions import Fraction as F
import json
import sympy as sp

from model.candidate_laws.reciprocal_seam.openwave.row_02.ring_reference.walls import (
    measure as m,
)

DATA = json.loads(m.OUT.read_text())
TRIALS = DATA["trials"]


def test_replay():
    assert m.experiment() == {k: v for k, v in DATA.items() if k != "archive"}
    assert [r["contact"] for r in DATA["archive"]] == list(map(list, m.OPEN))
    assert [r["guard"] for r in DATA["archive"]] == [1, 0, 0, 0]
    for address, report in TRIALS.items():
        q = sum(
            ([0, -3, 1, 1, 1] if b == "1" else [-3, 0, 1, 1, 1] for b in address), []
        )
        sums = [sum((q + q)[i : i + 5]) for i in range(20)]
        assert report["hits"] == {str(m.RIM[i]): n for i, n in enumerate(sums) if n}
        assert sum(sums) == 0


def test_loops_and_pair_prices():
    # Each bypass returns clockwise along the rim.
    loops = sp.zeros(26, 3)
    for i in range(20):
        loops[i, 0] = 1
    for j, route in enumerate(m.BYPASS, 1):
        i = m.RIM.index(route[-1])
        while i != m.RIM.index(route[0]):
            loops[i, j] = 1
            i = (i + 1) % 20
        for i in range(3):
            loops[20 + 3 * (j - 1) + i, j] = 1
    remove = loops * (loops.T * loops).inv() * loops.T
    for address, report in TRIALS.items():
        # Route all charge on the perimeter first. Subtract its circulating part.
        flux = sp.zeros(26, 1)
        for i, b in enumerate(address):
            for j, v in enumerate(
                [0 if b == "1" else -3, -3 if b == "1" else 0, 1, 1, 1]
            ):
                k = 5 * i + j
                flux[k] = flux[k - 1] + v
        g = flux - remove * flux
        assert list(map(str, g[:20:5, 0])) == report["stationary_contacts"]
        assert g.dot(g) / 36 == F(DATA["reference"]) + F(report["excess"])
        # Pair response fitted by no word. Distinct active edges share a projection.
        cost = sum(
            remove[5 * i, 5 * j] / 4
            for i, x in enumerate(address)
            for j, y in enumerate(address)
            if x == "1" and y == "0"
        )
        assert cost == F(report["excess"])


def test_countercontrol():
    def excess(w):
        return F(TRIALS[w]["excess"])

    assert all(
        excess(w) == F(27, 704)
        and len(TRIALS[w]["hits"]) == 2
        and TRIALS[w]["hits"]["973"] == 3
        for w in ("0010", "0011", "1011")
    )
    for w in ("0101", "1010"):
        assert len(TRIALS[w]["hits"]) == 4
        assert excess(w) == excess("0010")
        pairs = {excess(t) for t, r in TRIALS.items() if len(r["hits"]) == 2}
        assert all(a + b != excess(w) for a in pairs for b in pairs)
    assert {excess(w) for w in TRIALS} == {0, F(1, 88), F(1, 40), F(2, 55), F(27, 704)}
