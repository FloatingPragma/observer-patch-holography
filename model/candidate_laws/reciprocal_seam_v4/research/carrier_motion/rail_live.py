"""Exterior reconstruction of a complete moving return under the proposed joint action.

Field and stocks run together through visit seven. No term of the joint split
is inferred from parked measurements. The bounds allow arbitrary correlations
acquired by the field during the earlier contacts.
"""

import functools
import json
import operator
from collections import defaultdict
from fractions import Fraction as F

import sympy as sy

from . import rail_snapshot as snap
from .rail_masked import HERE, decode, digest, encode, qr, read, release, settings

TAGS = ("GA", "AB", "BC", "CD", "DE", "EH", "AJ", "BK", "DL", "EF")
MATCHES = ((6, 8), (0, 3), (1, 4), (5,), (9,), (6, 8, 2), (0, 7, 3))


def prepared(c, g):
    """Two closed three-leg stars. All guide electric entries and face curls start at zero."""
    e = defaultdict(F)
    labels = {h: 0 for h in c.homes}
    for lower in (1597177435, 1597177741):
        labels[lower] = 5
        for source in g.rows[lower]:
            assert source > 0 and labels.get(source, 0) == 0
            labels[source] = 1
            qr.fb.add(e, (source, lower), F(1))
    qr.sm.fd.bs.fr.check_charges(e, labels)
    assert [i for i, h in enumerate(c.homes) if labels[h]] == [7, 9]
    assert all(e[d] == 0 for d in c.edges)
    assert all(sum(e[d] for d in bd) == 0 for bd in g.boundary)
    return e, labels


def matching(c, path):
    sector, _ = release(c, path)
    order = sorted(range(10), key=lambda i: c.tree[i][-1])
    layers = [[order[k] for k in layer] for layer in sector.layers]
    reachable = {7, 9}
    itinerary = []
    for j in range(7):
        actual = []
        nxt = reachable.copy()
        for k in layers[j % 5]:
            a, b = c.tree[k][:2]
            if a in reachable or b in reachable:
                if j < 5:
                    assert (a in reachable) != (b in reachable)
                actual.append(k)
                nxt.update([a, b])
        itinerary.append(tuple(actual))
        reachable = nxt
    assert tuple(itinerary) == MATCHES
    return layers


def matrix(L, P, t):
    """Input columns interleave final and time-integrated transfers for each edge."""
    cols = []
    for j, layer in enumerate(MATCHES):
        for edge in layer:
            n = t - j
            net = sum(L[1 : max(1, n)], sy.zeros(*L[0].shape))
            partial = L[n] if n > 0 else L[0]
            cols.extend([-net * P[:, edge] / 54, -partial * P[:, edge] / 54])
    return sy.Matrix.hstack(*cols)


def decoder(A):
    """Rightmost twelve columns remain unknown. Eliminate them without setting them to zero."""
    cols = list(A.to_DM().rref()[1])
    assert cols[:16] == list(range(16))
    X = A[:, cols]
    B = (X.T * X).inv(method="DM") * X.T
    B = B[:16, :]
    assert B * A == sy.eye(28)[:16, :]
    return B


def audit(L, P):
    A = [matrix(L, P, t) for t in range(1, 8)]
    ans = {}
    for label, M in (("seven_only", A[-1]), ("separate_stops", sy.Matrix.vstack(*A))):
        B = decoder(M)
        gains = [sum(map(abs, B.row(i))) for i in range(16)]
        later = M[:, 16:].to_DM().rank()
        assert M.to_DM().rank() == later + 16
        ans[label] = {
            "later_rank": later,
            "total_rank": later + 16,
            "ceiling_gain_by_quantity": [int(sy.ceiling(t)) for t in gains],
            "gain": int(sy.ceiling(max(gains))),
        }
    before = A[5]
    ans["six_visible_dimension"] = before.to_DM().rank() - before[:, 16:].to_DM().rank()
    return ans


def disturbance(K, j, k):
    """Operator norm of the previous-contact correction at a fresh link entrance."""
    return (
        sum(
            abs(K[j - i][k, s]) + abs(sum(z[k, s] for z in K[1 : j - i]))
            for i in range(j)
            for s in MATCHES[i]
        )
        / 54
    )


def bounds(K):
    # Intervals on the unprobed joint return. Each target link is visited only once.
    # P<=1/2 and P>=1/2 - .21*x^2; integrated transfer B(0) in (.18168,.18170).
    p = {}
    rows = {}
    source = {6: None, 8: None, 0: 6, 3: 8, 1: (6, 0), 4: (8, 3), 5: 4, 9: (4, 5)}
    for j, layer in enumerate(MATCHES[:5]):
        for k in layer:
            origin = source[k]
            if origin is None:
                lo = hi = F(1)
            elif isinstance(origin, int):
                lo, hi = p[origin]
            else:
                a, b = origin
                lo, hi = p[a][0] - p[b][1], p[a][1] - p[b][0]
            gain = F(disturbance(K, j, k))
            x2 = ((F(62, 10) + gain + F(1, 2)) / 108) ** 2
            p[k] = lo / 2 - F(21, 100) * x2, hi / 2
            integrated = (
                F(18168, 100000) * lo - F(42, 1000) * x2,
                F(18170, 100000) * hi,
            )
            assert lo > 0 and p[k][0] > 0 and integrated[0] > 0
            rows[TAGS[k]] = {
                "write": j + 1,
                "entry_moving_probability": [str(lo), str(hi)],
                "prior_gain": str(gain),
                "detuning_second_moment_upper": str(x2),
                "transfer_magnitude": list(map(str, p[k])),
                "integrated_magnitude": list(map(str, integrated)),
                "sign": 1 if k in (0, 3, 6, 8) else -1,
            }
    return rows


def volume(rows):
    """Absolute triple product of three changes of the first mean position."""
    atlas = read("rail_pool")
    assert atlas["order"] == "GABCDEHJKLF"
    grams = []
    for team in ("P", "Q"):
        raw = atlas["arms"][team]["gram"]
        cut = (7, 1, 2)
        grams.append(sy.Matrix([[sy.sympify(raw[i][j]) for j in cut] for i in cut]))
        assert all(sy.sympify(t) == 0 for t in raw[0])
    assert grams[0] == grams[1]
    # In order J,A,B relative to G the changes are A-J, G-A and B-A.
    V = sy.Matrix([[-1, 0, 0], [1, -1, -1], [0, 0, 1]])
    det = sy.simplify((V.T * grams[0] * V).det())
    assert det > sy.Rational(47, 100) ** 2
    prod = F(47, 100)
    for s in ("AJ", "GA", "AB"):
        prod *= F(rows[s]["transfer_magnitude"][0])
    assert prod > F(722, 100000)
    return {
        "steps": ["A-J", "G-A", "B-A"],
        "frames": ["P", "Q"],
        "gram_determinant": str(det),
        "mean_triple_product_lower": str(prod),
    }


def inputs():
    c, g, edges, path, K = settings()
    _, labels = prepared(c, g)
    layers = matching(c, path)
    P = decode(read("rail_caps")["static_projection"])
    return c, g, edges, K, P, layers, labels


def make():
    c, g, edges, K, P, layers, labels = inputs()
    portals = snap.arrays(g, edges)
    L = snap.pilots(c, g, edges, functools.reduce(operator.iadd, portals, []))
    results = []
    for j in (0, 1):
        short = snap.draw(L, j)
        assert snap.matrix(short) == decode(
            read("rail_snapshot")["arms"][str(j)]["matrix"]
        )
        results.append(audit(short, P))
    return {
        "scope": "2a to 2b. Conditional on joint_field/ACTION.md, one electric plus magnetic step per matched material comparison. Exact response ranks and analytic transfer bounds. No coupled release in the registered tree code. No joint read during motion.",
        "source": read("rail_caps")["source"],
        "inputs": {
            f: digest(HERE / f)
            for f in (
                "rail_snapshot.json",
                "rail_masked.json",
                "rail_caps.json",
                "rail_signals.json",
                "rail_pool.json",
            )
        },
        "action": digest(HERE.parent.parent / "openwave/joint_field/ACTION.md"),
        "labels": {str(i): v for i, v in labels.items() if v},
        "complete_layers": [[TAGS[i] for i in layer] for layer in layers],
        "orders": [TAGS[i] for layer in MATCHES for i in layer],
        "coordinate_order": "For each edge on each visit, end transfer, then integrated transfer, positive entering first endpoint",
        "arrays": results,
        "unprobed": bounds(K),
        "volume": volume(bounds(K)),
        "calibration": [encode(z) for z in L[:8]],
    }


if __name__ == "__main__":
    print(json.dumps(make(), indent=2))
