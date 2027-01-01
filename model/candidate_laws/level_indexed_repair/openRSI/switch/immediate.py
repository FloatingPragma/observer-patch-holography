"""Use only local receipt-to-next-issue waits to recover both sets of gaps."""

from collections import Counter
from fractions import Fraction as F
from gzip import decompress
from itertools import pairwise, product
import json
from pathlib import Path
from runpy import run_path

LOOPS = Path(__file__).resolve().parents[2] / "experiments/tidal_shape/loops"
R = run_path(str(LOOPS / "rotation.py"))
B = R["B"]
X, Y, Z, U = 27, 12, 25, 5
PAIRS = ((X, U), (Z, U), (Z, X), (X, Z), (U, U))
TARGETS = ((226, 228), (244, 245), (247, 248), (250, 251), (253, 254), (256, 257))


def archive():
    books, _, rows, terms, nested = B["A"]["read"]()
    words, links = B["network"]()
    assert len(words) == 241 and sum(map(len, links.values())) == 4817
    assert set(p for _, p in words[Y]) == {X, U, Z}
    base = B["derive"](words, links, rows, nested)
    credits = books[1]
    assert [(credits[rows[m][2]][0], credits[rows[m][3]][0]) for m in terms] == list(
        TARGETS
    )
    waits = {}
    for i, ((j, p), (_, q)) in enumerate(pairwise(credits)):
        if p > 0 and q < 0:
            waits[j] = (i, (p, -q))
    assert Counter(edge for _, edge in waits.values()) == dict(
        zip(PAIRS, (31, 1, 6, 6, 4), strict=True)
    )
    assert [j for j, (_, edge) in waits.items() if edge == (Z, U)] == [231]
    counts = {}
    row = json.loads(decompress((LOOPS / "source.json.gz").read_bytes()))[
        B["A"]["R"]["M"]["B"]
    ]
    for u in (X, U, Z):
        count = row["start"][str(u)][0]
        for i, (inc, _) in enumerate(words[u]):
            count += inc
            counts[u, i] = count
    # For each local receipt, match the launch. For each issue, match the arrival.
    outside = {}
    for v in (X, U, Z):
        for j, i in links[v, Y]:
            outside[i] = v, j
        for i, j in links[Y, v]:
            outside[i] = v, j
    assert len(outside) == len(credits)

    def identify(i):
        return outside[i][0], counts[outside[i]]

    assert [
        (identify(waits[c][0]), identify(waits[c][0] + 1)) for c in (226, 228, 230, 231)
    ] == [
        ((X, 176), (U, 225)),
        ((Z, 159), (X, 177)),
        ((X, 179), (Z, 161)),
        ((Z, 162), (U, 230)),
    ]
    assert [identify(waits[c][0] + 2) for c in (226, 228, 230)] == [
        (Z, 159),
        (U, 227),
        (X, 180),
    ]
    incoming = {c: i for i, (c, p) in enumerate(credits) if p > 0}
    assert [(identify(incoming[j]), identify(incoming[k])) for j, k in TARGETS] == [
        ((X, s), (Z, t))
        for s, t in (
            (176, 159),
            (194, 175),
            (198, 177),
            (201, 181),
            (203, 183),
            (206, 186),
        )
    ]
    return words, links, base, waits, outside, incoming


def infer(exterior, w, incoming):
    # The keys of exterior identify Y events but its readings are strictly external.
    def interval(c, d, offset=0, other=None):
        if other is None:
            other = offset
        u, x = exterior[incoming[c] + offset]
        v, y = exterior[incoming[d] + other]
        assert u == v
        return y - x

    first = interval(226, 231, 1) - interval(228, 231) + w[226] - w[231]
    six = tuple(first + interval(228, k) - interval(226, j) for j, k in TARGETS)
    a = interval(226, 230) + w[230] - w[226] - interval(226, 230, 2, 1)
    b = interval(226, 228, 1, 2) - first + w[226] - w[228]
    assert b == interval(228, 231) - interval(228, 231, 2, 1) + w[231] - w[228]
    c = interval(228, 230, 1, 2) + first + w[228] - interval(226, 230) - w[230]
    return six, (a, b, c)


def shift_graph(words, links, base, waits, outside, incoming):
    # Independent translations at Y by direction and peer. Positive for a receipt.
    labels = [p if inc else -p for inc, p in words[Y]]
    rates = {u: F(1 + u, 3) for u in (X, U, Z)}
    clocks = {key: rates[key[0]] * base[key] + 17 * key[0] for key in outside.values()}
    exterior = {i: (v, clocks[v, j] / rates[v]) for i, (v, j) in outside.items()}

    def test(delta):
        d = {**base, **{(Y, i): base[Y, i] + delta[k] for i, k in enumerate(labels)}}
        assert all(d[Y, i] < d[Y, i + 1] for i in range(len(labels) - 1))
        for (h, v), events in links.items():
            if Y in (h, v):
                price = 4 + (delta[h] if v == Y else -delta[-v])
                assert price > 0 and all(d[v, j] - d[h, i] == price for i, j in events)
        w = {c: d[Y, i + 1] - d[Y, i] for c, (i, _) in waits.items()}
        six, gaps = infer(exterior, {c: w[c] for c in (226, 228, 230, 231)}, incoming)
        assert six == tuple(d[Y, incoming[k]] - d[Y, incoming[j]] for j, k in TARGETS)
        assert gaps == tuple(
            d[Y, incoming[j] + 2] - d[Y, incoming[j] + 1] for j in (226, 228, 230)
        )
        assert sum(gaps) == 12
        return w, six, gaps

    assert all(
        base[h, i] < base[h, i + 1]
        for h, word in words.items()
        for i in range(len(word) - 1)
    )
    assert all(
        base[v, j] - base[h, i] == 4 for (h, v), e in links.items() for i, j in e
    )
    nodes = (X, Z, U, -X, -Z, -U)
    w0, s0, g0 = test(dict.fromkeys(nodes, 0))
    assert (
        set(w0.values()) == {4} and s0 == (28, 24, 24, 36, 32, 32) and g0 == (4, 4, 4)
    )
    broken = set()
    assert min(base[Y, i + 1] - base[Y, i] for i in range(len(labels) - 1)) == 4
    assert base[Y, incoming[156]] - base[Y, incoming[155]] == 4
    assert labels[incoming[155] : incoming[156] + 1] == [Z, X]
    assert base[Y, incoming[231]] - base[Y, incoming[230]] == 28
    assert base[outside[incoming[231]]] - base[outside[incoming[230] + 1]] == 16
    # With no waits, keep the rotations fixed and check both sharp endpoints
    # in weak order. Strict feasibility in the interior follows by interpolation.
    for change, endpoint in ((4, {Z: 4}), (-12, {Z: -4, X: 8, -X: 4, -Z: 4, -U: 4})):
        delta = {v: endpoint.get(v, 0) for v in nodes}
        local = [base[Y, i] + delta[v] for i, v in enumerate(labels)]
        assert all(p <= q for p, q in pairwise(local))
        assert all(4 + (delta[v] if v > 0 else -delta[v]) >= 0 for v in nodes)
        _, s, g = test({v: F(k, 2) for v, k in delta.items()})
        assert s == tuple(x + F(change, 2) for x in s0) and g == g0
    for t in (F(-399, 100), -2, -1, 0, 1, 2, F(399, 100)):
        w, s, g = test({v: t if v in (Z, -X) else 0 for v in nodes})
        assert all(value == (4 - t if c == 231 else 4) for c, value in w.items())
        assert s == tuple(x + t for x in s0) and g == (4, 4 - t, 4 + t)
    for d in product((0, 1), repeat=6):
        translations = dict(zip(nodes, d, strict=True))
        w, s, g = test(translations)
        changed = {edge for j, (_, edge) in waits.items() if w[j] != w0[j]}
        assert changed == {
            (p, q) for p, q in PAIRS if translations[p] != translations[-q]
        }
        if len(changed) == 1:
            broken.add(
                (
                    next(iter(changed)),
                    s != s0,
                    tuple(x != y for x, y in zip(g, g0, strict=True)),
                )
            )
        if changed == {(Z, U)}:
            assert abs(s[0] - s0[0]) == 1 and abs(g[2] - 4) == 1
    assert broken == {
        ((X, U), True, (True, False, True)),
        ((Z, U), True, (False, True, True)),
        ((Z, X), False, (False, True, True)),
        ((X, Z), False, (True, False, True)),
        ((U, U), False, (False, False, False)),
    }
    print("241 books, 4817 directed matches, 48 immediate waits, 64 controls")
    print(
        "Artificial intervals", s0, "issue gaps", g0, "all four required classes tested"
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    shift_graph(*archive())
