"""Check P against the four endpoint records and the routed control."""

from collections import defaultdict
from fractions import Fraction
from hashlib import sha256
from itertools import product
import json

from . import rail_flux, tap_stock as t


def test_tap_receipt():
    data = t.report()
    assert data == json.loads(t.OUT.read_text())
    raw = json.dumps(data["bank"], sort_keys=True, separators=(",", ":")).encode()
    assert sha256(raw).hexdigest() == (
        "299e2d59799ce2e2c1182e481cd4998154269c3337f84b290aef120b7dec656b"
    )
    assert data["homes"] == [1597177767, 1597177765, 1597177786, 1597177787]
    assert data["bank"]["terminal"] == [[2, 2], [2, 1], [7, 1], [7, 2]]
    assert [x["priority"] for x in data["edges"]] == [20, 22, 44]
    assert [x["jump"] for x in data["edges"]] == [0, -3, 4]
    assert data["direct"]["flux"] == [0, -3, 0]
    assert data["transfer"]["flux"] == [1, 1, 1]


def test_parked_swaps_and_inverse():
    base = [Fraction(2, 7), Fraction(-1, 3), Fraction(5, 2)]
    for colour in (1, 2, 3):
        word = [0, 0, 5, colour]
        for seq, final, steps, shifts in [
            (["XY"], [0, 5, 0, colour], [-3], [0, -3, 0]),
            (t.ROUTE, [colour, 0, 5, 0], [4, 1, 1, -3], [1, 1, 1]),
            ((*t.ROUTE, "XY"), [colour, 5, 0, 0], [4, 1, 1, -3, -3], [1, -2, 1]),
        ]:
            shot = t.apply(word, seq, base)
            assert shot["stocks"] == final and shot["jumps"] == steps
            assert shot["flux"] == [x + y for x, y in zip(base, shifts, strict=True)]
            undo = t.apply(final, seq[::-1], shot["flux"])
            assert undo["stocks"] == word and undo["flux"] == base
            assert undo["jumps"] == [-x for x in steps[::-1]]
        short = t.apply(word, t.ROUTE[:-1])
        assert short["flux"] == [1, 1, 4] and short["stocks"] == [colour, 0, 0, 5]
        for n in range(4):
            for seq in product(t.EDGES, repeat=n):
                assert t.apply(word, seq)["stocks"] != [colour, 0, 5, 0]


def test_p_return_and_guide_null():
    """Forward field differences on the four cells touched by a booking."""
    data = t.report()
    survey = json.loads((t.RAIL / "eleven_faces.json").read_text())
    rail = json.loads((t.RAIL / "rail_match.json").read_text())
    homes = [survey["homes"][k] for k in rail_flux.rail.NAMES]
    guide = [(homes[i], homes[j]) for i, j, *_ in rail["edges"]]
    q = tuple(rail["panels"]["Q"]["tap"])
    assert q not in guide and q[::-1] not in guide
    path = list(zip(data["homes"][:-1], data["homes"][1:], strict=True))
    rows = json.loads(rail_flux.OUT.read_text())["adjacency"]
    chart = rail_flux.Chart({i: row for i, *row in rows})
    assert [chart.face(u, v) for u, v in path] == [0, 0, 0]
    assert [chart.face(v, u) for u, v in path] == [1, 2, 3]
    assert chart.area == [1, 1, 1, 2]
    for i, k in [(0, 3), (1, 4), (3, 12)]:
        darts = [(u, chart.rows[u][s]) for u, s in survey["apertures"][k]]
        assert sorted(darts) == chart.boundary[i]

    def returned(seq, outside_area):
        # The matched blank cancels. Only incident faces can change on step one.
        shot = t.apply(data["types"], seq)
        electric = defaultdict(Fraction)
        for (u, v), jump in zip(path, shot["flux"], strict=True):
            electric[u, v], electric[v, u] = Fraction(jump), Fraction(-jump)
        magnetic = [-sum(electric[e] for e in face) / 3 for face in chart.boundary]
        for i, face in enumerate(chart.boundary):
            area = outside_area if i == 2 else chart.area[i]
            for u, v in face:
                electric[u, v] += magnetic[i] / (3 * area)
                electric[v, u] -= magnetic[i] / (3 * area)
        back = t.apply(shot["stocks"], seq[::-1], [electric[e] for e in path])
        assert back["stocks"] == data["types"]
        return back["flux"][1], [electric[e] for e in guide], electric[q]

    # Area two on P's outside face is a changed-weight control only.
    for area in (1, 2):
        direct, d, q_direct = returned(("XY",), area)
        route, r, _ = returned(t.ROUTE, area)
        joint, j, _ = returned((*t.ROUTE, "XY"), area)
        # A sharp -3 launch reproduces the five guide pilots and the
        # reserved Q response. These are separate calibrated receivers.
        assert q_direct == 0
        assert [d[i] for i in (1, 2, 6, 4, 9)] == [Fraction(-1, 3), 0, 0, 0, 0]
        assert route + direct / 3 == Fraction(-2, 9)
        assert joint == route + direct == Fraction(2, 9 * area)
        assert r == [-x for x in d] and r.count(Fraction(1, 3)) == 3
        assert j == [0] * 10
        if area == 1:
            assert (direct, route) == (Fraction(2, 3), Fraction(-4, 9))
