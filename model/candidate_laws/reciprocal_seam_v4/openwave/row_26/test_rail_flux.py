"""Direct edge and magnetic updates, independent of the reverse recurrence."""

from collections import defaultdict
from fractions import Fraction as F
from hashlib import sha256
import json

from . import rail_flux as r


def test_extract_and_minimum():
    data = json.loads(r.OUT.read_text())
    digest = sha256(json.dumps(data["adjacency"]).encode()).hexdigest()
    assert digest == "efc90b358247f4e6e4e1b886cc5492229fdf70ffa71436701237ab8d115cf83e"
    assert data == r.report()
    assert data["free_columns"] == 52
    assert data["work_per_delta"] == "-1/9"


def replay(added, book=True, dart=None):
    meta = json.loads(r.rail.FACES.read_text())
    reg = json.loads(r.rail.OUT.read_text())
    data = json.loads(r.OUT.read_text())
    chart = r.Chart({i: row for i, *row in data["adjacency"]})
    home = meta["homes"]
    b, c = home["B"], home["C"]
    p, q = (tuple(reg["panels"][key]["tap"]) for key in "PQ")
    # Request only the registered domains of dependence.
    for edge, n in ((b, c), 1), (p, 4), (q, 4):
        list(chart.series(edge, n))
    e = defaultdict(F)

    def change(i, j, x):
        e[i, j] += x
        e[j, i] -= x

    # A,C,E positive, D negative, B vacant. All other holders vacant.
    for edge, x in zip(("AB", "BC", "CD", "DE"), (1, 1, 2, -1)):
        change(home[edge[0]], home[edge[1]], x)
    if added:
        for number, x in ((13, 1), (14, -1)):
            for i, k in meta["apertures"][number]:
                change(i, chart.rows[i][k], x)
        for i, j in zip(r.HEX, r.HEX[1:] + r.HEX[:1]):
            change(i, j, -2)
    if dart is not None:
        for i, j in chart.boundary[chart.face(*dart)]:
            change(i, j, 1)
    charge = defaultdict(F)
    for (i, _), x in e.items():
        charge[i] += x
    assert {i: v for i, v in charge.items() if v} == {
        home[key]: a for key, a in zip("ACED", (1, 1, 1, -3))
    }
    magnetic = [F(0)] * len(chart.area)
    taps = [e[p], e[q]]
    assert e[b, c] == 1
    for step in range(1, 5):
        for j, face in enumerate(chart.boundary):
            magnetic[j] -= sum(e[edge] for edge in face) / 3
        for j, face in enumerate(chart.boundary):
            for i, k in face:
                change(i, k, magnetic[j] / (3 * chart.area[j]))
        if step == 1:
            # delta = 1. Compute change of the conserved quadratic directly.
            field = e[b, c]
            mixed = sum(
                magnetic[j]
                * (((b, c) in face) - ((c, b) in face))
                / (3 * chart.area[j])
                for j, face in enumerate(chart.boundary)
            )
            work = (field + 1) ** 2 - field**2 - mixed
            taps.extend(-3 * magnetic[chart.face(*x)] for x in [(b, c), (c, b)])
            if book:
                change(b, c, 1)
        taps.extend([e[p], e[q]])
    return work if book else 0, taps


def test_active_booking():
    work, base = replay(False)
    other_work, extra = replay(True)
    q = [base[1], *base[5::2]]
    other_q = [extra[1], *extra[5::2]]
    assert work == F(5, 2) and other_work == F(43, 18)
    assert q[:4] == [0, -F(1, 6), -F(7, 18), -F(211, 486)]
    assert other_work - work == -F(1, 9)
    assert q[:4] == other_q[:4]
    assert other_q[4] - q[4] == F(47, 58320)
    assert extra[6] - base[6] == F(1, 162)
    for added, active in [(False, base), (True, extra)]:
        assert active[7] - replay(added, book=False)[1][7] == -F(1, 18)


def test_joint_minor_by_forward_updates():
    receipt = json.loads(r.OUT.read_text())["joint"]
    work, base = replay(False)
    for i, dart in enumerate(receipt["darts"]):
        w, shifted = replay(False, dart=dart)
        col = [x - y for x, y in zip(shifted, base)]
        assert not any(col[:i])
        assert col[i] == F(receipt["diagonal"][i]) != 0
        assert 18 * (w - work) == -col[2] + 2 * col[3]
