"""Direct seam replay and the integer identities behind both lower bounds."""

from fractions import Fraction as F
import json
from pathlib import Path

from model.candidate_laws.reciprocal_seam.electric import (
    CHARGE_THIRDS,
    ElectricField,
    swap_term,
)

EDGES = [(i, (i + 1) % 6) for i in range(6)] + [(i, 6 + i) for i in range(6)]


def replay(word):
    stocks = [5, 4, 4, 4, 4, 4, 1, 4, 2, 4, 3, 4]
    start = [-1, -1, 0, 0, 1, 1, -1, 0, -1, 0, -1, 0]
    field = ElectricField(EDGES, dict(zip(EDGES, start, strict=True)), faces=[range(6)])
    b = F(0)
    distance = 0
    readings = []
    for op in " " + word:
        if op == ".":
            old = field.read(0, 1)
            field.step()
            b = 3 * (field.read(0, 1) - old)
        elif op in "+-":
            hop = 1 if op == "+" else -1
            u, v = distance % 6, (distance + hop) % 6
            assert (stocks[u], stocks[v]) == (5, 4)
            term = swap_term(stocks[u], stocks[v], field.read(u, v))
            field.apply_term(u, v, term)
            stocks[u], stocks[v] = term.left, term.right
            distance += hop
        assert field.divergence() == {i: CHARGE_THIRDS[k] for i, k in enumerate(stocks)}
        e = [field.read(*link) for link in EDGES]
        s = sum(e[:6])
        w = (sum(x*x for x in e) + b*b - s*b/3) / 36
        assert 216*w == 42 + 9*(distance % 2) + (s-b)**2 + 5*b*b
        readings.append((distance, s, b, w))
    return readings


def test_peak_and_control():
    records = replay("+++.----.+++")
    assert records[-1] == (2, 0, 0, F(7, 36))
    assert [216*r[-1] for r in records] == [
        42, 60, 78, 132, 132, 96, 96, 96, 132, 132, 78, 60, 42
    ]
    assert max(r[-1] for r in records) - records[0][-1] == F(5, 12)
    assert replay("++")[-1] == (2, 6, 0, F(13, 36))
    assert replay("++.")[-1] == (2, 2, -2, F(13, 36))


def test_return_polynomial():
    # e and T e are independent. Check (3 T² − 4 T + 3 I)e = 0.
    def wait(s, b):
        return (s + 6*b) / 3, b - s / 3

    e = (F(3), F(0))
    te = wait(*e)
    assert e[0]*te[1] - e[1]*te[0] != 0
    assert all(3*x - 4*y + 3*z == 0 for x, y, z in zip(e, te, wait(*te), strict=True))


def test_chart():
    data = json.loads((Path(__file__).resolve().parents[2] / "readings.json").read_bytes())
    assert data["manifest_sha256"] == "c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac"
    assert data["sites"] == [
        1553777120, 1553777123, 1553777122, 1553777041, 1553777043, 1553777040,
        1553776928, 1553777121, 1553777134, 1553777052, 1553777042, 1553752672,
    ]
