from collections import Counter
from fractions import Fraction as F
import json
from math import sinh
import networkx as nx

from .read import HERE, classify, prediction, read, pilot, orient


def test_record():
    data = read()
    assert json.loads((HERE / "record.json").read_bytes()) == json.loads(json.dumps(data))
    cuts = data["cuts"]
    assert len(cuts) == 38
    assert sum(x["transferred"] for x in cuts) == 2661
    assert sum(len(x["sizes"]) for x in cuts) == 82
    windows = data["windows"]
    assert Counter(x["origin"] for x in windows) == {
        "nonpositive": 21,
        "no positive origin": 13,
        "finite": 1,
    }
    assert windows[3]["predicted"] == "2507/75" and windows[3]["actual"] == 29
    assert windows[4]["cosh_squared"] == "494/529"


def test_boundary():
    data = json.loads((HERE / "record.json").read_bytes())
    _, cols, n, _, _, _, g, _, _ = pilot.geometry()
    for name, batches in data["bookings"].items():
        i = int(name)
        # Independent boundary via the vertices of a closed graph ball.
        inner = set(nx.ego_graph(g, pilot.HOME, radius=i))
        cut = set(nx.edge_boundary(g, inner))
        assert cut == {tuple(e) for b in batches for e in b}
        assert max(dict(nx.Graph(cut).degree).values()) == len(batches)
        each = []
        for batch in batches:
            x = dict(orient(a, b) for a, b in batch)
            assert 2 * len(x) == len({v for edge in x for v in edge})
            each.append([x, *pilot.direct(cols, n, x, 2)])
        # Sum after the actual separate advances. Each arm can radiate.
        assert any(a[0] != a[1] for a in each)
        initial = dict(orient(a, b) for a, b in cut)
        for phase in zip(*each, strict=True):
            total = Counter()
            for row in phase:
                total.update(row)
            assert total == Counter(initial)
        charges = Counter(v for e in cut for v in e)
        assert 2 in charges.values()  # no single full label change by two thirds


def test_round():
    # Integer multiples of sinh(y+i*h) with cosh h=5/4.
    # Choose y=h, then divide all terms by sinh h.
    s = [F(0), F(1)]
    for _ in range(5):
        s.append(F(5, 2) * s[-1] - s[-2])
    ns = [s[i] * s[i + 1] for i in range(1, 5)]
    z, grade = classify(ns)
    assert (z, grade) == (F(25, 16), "finite")
    assert prediction(z, *ns[1:3]) == ns[3]
    # Recover the actual work ratios using a different launch offset.
    h = 0.11521498120974899
    y = 0.3806151585190191
    products = [sinh(y + i * h) * sinh(y + (i + 1) * h) for i in range(4)]
    for r, k in zip(products, [9, 15, 23, F(2507, 75)], strict=True):
        assert abs(9 * r / products[0] - k) < 1e-11


def test_edges():
    assert classify([2, 6, 12])[0] == 1
    assert prediction(F(1), 6, 12) == 20
    assert classify([1, 2, 4]) == (F(9, 8), "no positive origin")
    assert classify([6, 9, 15]) == (F(10, 9), "no positive origin")
    assert classify([9, 15, 23]) == (F(76, 75), "finite")
    # Let each reciprocal work move up or down by at most 3%.
    m = F(103, 97)
    assert (15 * m + 23) * (23 + 29 * m) < 4 * 23**2
