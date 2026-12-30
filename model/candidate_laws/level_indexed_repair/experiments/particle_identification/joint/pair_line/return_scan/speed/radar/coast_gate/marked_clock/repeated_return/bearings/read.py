"""Check each live ticket, grounded response column and forward projection."""

from fractions import Fraction as F
import gzip
from itertools import combinations
import json
from math import sqrt
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
P = run_path(str(HERE.parent / "read.py"))
PI = P["PARTICLES"]
OLD = run_path(
    str(PI / "energy/rest_pair/optical_x/incident_burst/recoil_bearing/read.py")
)
METER = OLD["RULER"]
J, X, D, R = [P[k] for k in ("J", "X", "D", "R")]
ENDS = (J, D, R)


def load(path):
    return json.loads(gzip.decompress(path.read_bytes()))


def prices(column):
    def ds(u, v):
        return column[u, u] + column[v, v] - column[u, v] - column[v, u]

    assert all(ds(u, v) > 0 for u, v in combinations((X, J, D, R), 2))

    def dot(a, b, c, d):
        return (ds(a, d) + ds(b, c) - ds(a, c) - ds(b, d)) / 2

    gram = [[dot(X, u, X, v) for v in ENDS] for u in ENDS]
    a, b, c = gram[0]
    _, d, e = gram[1]
    _, _, f = gram[2]
    assert (
        a > 0
        and a * d - b * b > 0
        and a * d * f + 2 * b * c * e - a * e * e - d * c * c - f * b * b > 0
    )
    incoming = ds(J, X)
    angles = {}
    for v in ENDS:
        outgoing = ds(X, v)
        forward = dot(J, X, X, v)
        # A true forward-oriented standard on that very line must change sign.
        assert -forward == dot(X, J, X, v) == dot(J, X, v, X) > 0
        assert dot(J, X, J, X) == incoming == -dot(J, X, X, J)
        cosine_squared = forward**2 / (incoming * outgoing)
        assert 0 < cosine_squared <= 1 and (cosine_squared == 1) == (v == J)
        angles[v] = cosine_squared
    return angles


def reference_cuts(original):
    first = original["first"]
    cut = {u: values.copy() for u, values in first.items()}
    expected = {"opening": (None, {u: v.copy() for u, v in cut.items()})}
    n = 0
    for row in original["shots"][:8]:
        cut[str(J)][0] += 1
        withdrawals = {k: (site, stock) for k, site, stock in row["parked"]}
        incoming = None
        for k, ticket in enumerate(row["tickets"], 1):
            u, v, out, inc, db, cr = ticket
            src, dest = cut[str(u)], cut[str(v)]
            assert (
                src[0] == 2 and src[1] == out and src[2] + 1 == db and dest[3] + 1 == cr
            )
            assert original["charts"][str(v)][1][inc - 3] == u
            src[:3] = [src[0] - 1, (out + 1) % 3, db]
            dest[0] += 1
            dest[3] = cr
            if (u, v) == (J, X):
                incoming = ticket
                n += 1
                expected[f"arrive{n}"] = (ticket, {u: v.copy() for u, v in cut.items()})
            if k in withdrawals:
                site, stock = withdrawals[k]
                assert site == v and stock == dest[0]
                dest[0] -= 1
        if incoming:
            expected[f"settled{n}"] = (incoming, {u: v.copy() for u, v in cut.items()})
    assert n == 3
    return expected


def geometry(meter, radius, cut, name):
    assert set(meter["ends"]) == {X, J, D, R} and meter["dose"] == 384
    # Check the purchased aperture and each of the four buyer columns, including
    # actual tag matching and the zero-purchase continuation from this cut.
    interior = {X}
    for _ in range(radius):
        interior |= {v for u in interior for v in P["GRID"]["peers"](u)}
    assert set(map(int, meter["near"])) == interior
    for u in interior:
        assert meter["near"][str(u)] == list(P["GRID"]["peers"](u))
    for u, values in cut.items():
        if u in meter["stock"]:
            assert meter["stock"][u] == values[0]
        if u in meter["hand"]:
            assert meter["hand"][u] == values[1]
    assert set(meter["rows"]) == {"None", *map(str, (X, J, D, R))}
    OLD["bearings"](meter)  # independently pairs payloads at both physical endpoints
    aged = meter["commissioning"]
    for v in ENDS:
        for src, dest in ((X, v), (v, X)):
            slot = meter["near"][str(src)].index(dest)
            reciprocal = 3 + meter["priority"][str(dest)].index(src)
            assert bytes.fromhex(aged[str(src)]).count(slot) == 1
            assert bytes.fromhex(aged[str(dest)]).count(reciprocal) == 1
    blank = meter["rows"]["None"]
    assert bool(blank[str(X)]) == name.startswith("arrive")
    if name.startswith("arrive"):
        assert bytes.fromhex(blank[str(X)])[0] == cut[str(X)][1]
    finite, exact = METER["responses"](meter)
    observed, limit = prices(finite), prices(exact)
    expected = F(2, 5) if radius == 1 else F(4, 13)
    assert limit == {J: F(1), D: expected**2, R: expected**2}
    return observed


def check():
    data = load(HERE / "books.json.gz")
    earlier = load(HERE.parent / "books.json.gz")
    observed = {1: [], 2: []}
    for mount, widths in (("work", (3, 4)), ("coast", (8, 9))):
        for sense in (-1, 1):
            key = f"{mount}/{sense}"
            ref = earlier[key]
            expected = reference_cuts(ref)
            pairs = []
            for width in widths:
                shot = data[f"{key}/{width}"]
                assert shot["launch"] == ref["launch"] and set(shot["panels"]) == set(
                    expected
                )
                comparisons = {}
                for name, panel in shot["panels"].items():
                    ticket, cut = expected[name]
                    assert panel["incident"] == ticket and panel["cut"] == cut
                    assert set(panel["surveys"]) == {"1", "2"}
                    for r in (1, 2):
                        survey = panel["surveys"][str(r)]
                        values = geometry(survey, r, cut, name)
                        comparisons[name, r] = values
                        observed[r].extend(values[v] for v in (D, R))
                pairs.append(comparisons)
            assert pairs[0] == pairs[1]
    assert len(data) == 8
    bounds = {
        1: (F(39859, 100000), F(40094, 100000)),
        2: (F(30666, 100000), F(30883, 100000)),
    }
    for r, values in observed.items():
        lo, hi = bounds[r]
        assert lo**2 < min(values) <= max(values) < hi**2
        floor, ceiling = map(lambda x: sqrt(float(x)), (min(values), max(values)))
        print(
            f"Ground {r}, side cosine magnitude {floor:.7f} through {ceiling:.7f}; backward at J exactly -1."
        )
    return observed


if __name__ == "__main__":
    assert __debug__
    check()
