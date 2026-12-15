"""Exact stationary contact clocks and sightings on the registered nine-holder tree."""

import json

import sympy as s

from . import seven_registration as reg
from ..row_27 import fork_light as light

LABELS = "ABCDEFGHI"
ORDERS = (("BC", "GI"), ("CD", "BF"), ("DE", "AB"), ("DG",), ("GH",))
X = [334, 252, 544, -320, 364, -264, -96, 16, -144]
Y = [110, -36, 208, -152, -56, 48, -96, 32, 32]


def test_contacts_and_identical_field_launch():
    data = json.loads(reg.OUT.read_bytes())
    reg.verify(data)
    field = json.loads(light.OUT.read_bytes())
    assert field["manifest_sha256"] == data["manifest_sha256"]
    ids = [*reg.KEYS, 1549354375, 1549354418]
    edges = {}
    for name, row in zip(reg.LABELS, data["records"], strict=True):
        for i, slot in enumerate(row["slots"]):
            if row["offers"] >> i & slot["other_offers"] >> slot["reply"] & 1:
                other = LABELS[ids.index(slot["neighbour"])]
                edge = "".join(sorted(name + other))
                assert edges.setdefault(slot["rank"], edge) == edge
                assert slot["rank"] == slot["reverse"] > 0
    last, steps = {}, [[] for _ in ORDERS]
    for _, edge in sorted(edges.items()):
        j = max(last.get(site, 0) for site in edge)
        steps[j].append(edge)
        last.update(dict.fromkeys(edge, j + 1))
    assert tuple(map(tuple, steps)) == ORDERS
    read = light.cached(field["ports"])
    face, loop = (light.cells(read, (ids[6], p)) for p in (3, 1))
    for site, port in [(ids[6], 3), (ids[8], 8)]:
        peer, on = read(site)[port]
        left, right = (site, port), (peer, light.OTHER[port])
        assert on and read(peer)[right[1]] == (site, True)
        if site == ids[8]:
            left, right = right, left
        assert left in face and right in loop
    peer, active = read(ids[7])[8]
    assert active and (peer, light.OTHER[8]) in loop and len(loop) == 6
    assert (ids[7], 8) not in face | loop


def test_stationary_readers():
    unit = s.eye(9)
    prefix = unit
    prices, sites = [], []
    for layer in ORDERS:
        sites.extend((row.H * row).expand() for row in (prefix[i, :] for i in range(9)))
        turn = unit
        for edge in layer:
            i, j = map(LABELS.index, edge)
            d = unit[:, i] - unit[:, j]
            odd = d * d.T / 2
            prices.append((prefix.H * odd * prefix).expand())
            turn = turn - (1 + s.I) * odd
        prefix = (turn * prefix).expand()
    cards = [unit]
    power = unit
    for _ in range(4):
        power = (power * prefix).expand()
        cards.extend(
            [((power + power.H) / 2).expand(), ((power - power.H) / (2 * s.I)).expand()]
        )

    def readings(operators):
        return s.Matrix(
            [[(op * m).trace().expand() for m in cards] for op in operators]
        )

    contacts = readings(prices)
    counts = readings(sites)
    trace = readings([unit])
    assert contacts.col_join(trace).rank() == counts.rank() == 7
    assert contacts.col_join(counts).rank() == 9
    assert counts[:, 0] == s.ones(45, 1) and contacts[:, 0] == s.ones(8, 1)
    for v, square, scale in [(X, 2106, 48), (Y, 120, 12)]:
        m = sum((a * b for a, b in zip(v, cards, strict=True)), s.zeros(9))
        assert m.H == m and m.trace() == 0
        assert (m * m).trace().expand() == square < scale**2
        assert (prefix * m * prefix.H - m).expand() == s.zeros(9)
    assert contacts * s.Matrix(X) == s.zeros(8, 1)
    assert counts * s.Matrix(X) == s.Matrix([-4, 5, -4, 5, 5, -4, 5, -4, -4] * 5)
    assert contacts * s.Matrix(Y) == s.Matrix([0, -2, 0, -2, -1, -2, 1, -2])
    assert counts * s.Matrix(Y) == s.zeros(45, 1)


def test_pooled_clock_and_slope():
    # Four bases, three backgrounds each. The other letter is uniform on the complement.
    unit = s.eye(9)
    swap = unit.extract([0, 3, 6, 1, 4, 7, 2, 5, 8], range(9))
    even, odd = (unit + swap) / 2, (unit - swap) / 2
    w = (-1 + s.I * s.sqrt(3)) / 2
    axes = [s.eye(3)[:, i] for i in range(3)]
    axes += [
        s.Matrix([w ** ((a * j * j + b * j) % 3) for j in range(3)]) / s.sqrt(3)
        for a in range(3)
        for b in range(3)
    ]
    av = sum((a * a.H for a in axes), s.zeros(3)) / 12
    assert av.expand() == s.eye(3) / 3
    pp = [(a * a.H).expand() for a in axes]
    same = sum((s.kronecker_product(p, p) for p in pp), s.zeros(9)).expand() / 12
    assert same == even / 6
    different = (unit / 3 - same) / 2
    assert different == (even / 6 + odd / 3) / 2
    assert different * swap == (even / 6 - odd / 3) / 2
    p = s.Symbol("p", positive=True)
    gap = s.log((1 - p) / (2 * p))
    assert gap.subs(p, s.Rational(1, 9)) == s.log(4)
    gain = s.diff(s.log(s.pi / (2 * gap)), p).subs(p, s.Rational(1, 9))
    assert (-2 - 1) * gain / 9 == -27 / (8 * s.log(4))
    # A purely detector-based match to the u=1/4, v=1/2 exterior ratio.
    b = gain / 9
    fake_z, fake_k = 3 * b, 14 * b / 2 + b

    def angle(x):
        return -1 / (x * (1 - x * x))

    inner, outer = map(angle, (s.Rational(1, 4), s.Rational(1, 2)))
    assert fake_k / fake_z == -inner / (outer - inner) == s.Rational(8, 3)
