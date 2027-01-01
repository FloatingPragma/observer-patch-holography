"""What can an identical signed book at 233 determine about its middle stop?"""

from collections import Counter, defaultdict
from fractions import Fraction as F
from gzip import decompress
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
LAB = run_path(str(HERE / "clocks.py"))
EDGE = run_path(str(HERE.parents[4] / "openRSI/switch/transit/intake/dial/edge.py"))
HAND = LAB["HAND"]
add, reduce = HAND["add"], HAND["reduce"]
ROUND = LAB["ROUND"]
UNIT = 10000
ROUND_SUM = {(149, 186): 1, (186, 149): 1, (186, 233): 1, (233, 186): 1}


def contrast():
    """Signed sum of three round prices."""
    return {(233, 186): 1, (186, 233): 1, (190, 237): -1,
            (237, 190): -1, (227, 276): 1, (276, 227): 1}


def witness(pred, succ, rc, edges, path, root, delta):
    # Shift the middle close. Only the two singleton contact prices change.
    event = rc[233, 4]
    pairs = {(280, 233), (233, 186)}
    two = [(x, y) for x, y in edges if (x[0], y[0]) in pairs]
    assert len(two) == 2 and set(two) == {
        (rc[280, 3], event), (event, rc[186, 11])}
    price = dict.fromkeys(((x[0], y[0]) for x, y in edges), UNIT//2)
    price[280, 233] += delta
    price[233, 186] -= delta
    assert min(price.values()) > 0
    base = {v: UNIT//2*sum(f.values()) for v, f in path.items()}
    base[event] += delta
    assert all(root[x] == root[y] and base[y]-base[x] == price[x[0], y[0]]
               for x, y in edges)
    times = LAB["LAB"]["LAB"]["ordered"](pred, succ, base, root)
    start, middle, end = [times[rc[233, j]] for j in (3, 4, 5)]
    assert end-start == 8*UNIT
    return F(middle-start, end-start), F(sum(n*price[k] for k, n in contrast().items()), UNIT)


def score():
    source, cases, _ = LAB["archive"]()
    raw = decompress((HERE / "middle.json.gz").read_bytes())
    assert sha256(raw).hexdigest() == "6d11b24e48584e4561e613727e45337e9ab85eadb7846c962bcfa3ab6043e0de"
    marks = json.loads(raw)
    assert marks.keys() == cases.keys()
    books = set()
    prefixes = Counter()
    scores = Counter()
    histories = [defaultdict(Counter) for _ in range(3)]
    for key, case in cases.items():
        w, row = LAB["LAB"]["panel"](source, case, 0, tuple(map(int, key.split("-"))))
        pred, _, rc, edges, _ = EDGE["expanded"]((w, row))
        books.add(w[233])
        first, later = marks[key]
        events = [(233, j) for j, (inc, _) in enumerate(w[233]) if inc]
        assert len(events) == len(first) == len(later) == 6
        for i, u, expected in ((1, 50, first[0]), (2, 50, first[1]), (4, 186, later[3])):
            past = LAB["TEST"]["R"]["reached"](pred, events[i-1])
            count = sum(w[s][j][0] for s, j in past if s == u)
            assert count and row["start"][str(u)][0]+count == expected
        if key in ("0-5-50", "29-46-50"):
            continue
        prefixes[tuple(first[:2]), later[3]] += 1
        # A stronger retrospective control gives the predictor every signed entry
        # on a payment chain to the indicated receipt, excluding grant metadata.
        for event, histogram in zip(events[:3], histories, strict=True):
            cone = LAB["TEST"]["R"]["reached"](pred, event) | {event}
            lengths = Counter(u for u, _ in cone)
            assert all(i < lengths[u] for u, i in cone)
            signature = tuple((u, w[u][:n]) for u, n in sorted(lengths.items()))
            histogram[signature][later[3]] += 1
        guess = 9 if first[1] >= 99 else 10
        path, root, basis = HAND["forest"](w, edges, handling=False)
        x, y, z = [rc[233, i] for i in (3, 4, 5)]
        assert root[x] == root[y] == root[z]
        k = add(path[y], path[x], -1)
        g = add(path[z], path[x], -1)
        outer = not reduce(add(g, ROUND, -8), basis)
        inner = not reduce(add(add(k, contrast()), ROUND, 3-guess), basis)
        scores.update(dict(hit=guess == later[3], outer=outer, inner=inner,
                           both=inner and outer, all=inner and outer and guess == later[3]))
    assert [(len(h), sum(max(group.values()) for group in h.values()))
            for h in histories] == [(18, 60), (22, 61), (88, 88)]
    assert len(books) == 1
    assert prefixes == {((86, 101), 9): 36, ((86, 101), 10): 35, ((83, 96), 10): 8,
                        ((83, 101), 9): 6, ((83, 101), 10): 3}
    assert scores == dict(hit=50, outer=35, inner=21, both=12, all=9)
    print("88 tests.", dict(scores))


def base_comparison(word):
    # Re-establish the circuit-panel identity on moved A and B at both priorities.
    panels = list(EDGE["TEST"]["R"]["H"]["panels"]())
    for i in (2, 3, 6, 7):
        w, row = panels[i]
        assert w[233] == word
        _, _, rc, edges, _ = EDGE["expanded"]((w, row))
        p, root, basis = HAND["forest"](w, edges, handling=False)
        a, b, c = [rc[233, j] for j in (3, 4, 5)]
        assert root[a] == root[b] == root[c]
        assert not reduce(add(add(p[c], p[a], -1), ROUND, -10), basis)
        assert not reduce(add(add(add(p[b], p[a], -1), ROUND_SUM), ROUND, -8), basis)


def check():
    source, cases, _ = LAB["archive"]()
    pooled = {}
    widths, words, witnesses = [], [], []
    for i, key in enumerate(("0-5-50", "29-46-50")):
        panel = LAB["LAB"]["panel"](source, cases[key], 0, tuple(map(int, key.split("-"))))
        w, _ = panel
        words.append(tuple(w[u] for u in (233, 186, 280, 284)))
        pred, succ, rc, edges, _ = EDGE["expanded"](panel)
        a, b, c = [rc[233, j] for j in (3, 4, 5)]
        assert all(HAND["width"](w, x) == 1 for x in (a, b, c))

        detour = [(149, 18), (112, 36)] if not i else []
        route = [b, rc[186, 11], *(rc[k] for k in detour), rc[149, 19], rc[186, 12], c]
        assert all(pair in edges for pair in zip(route, route[1:]))
        assert [x[0] for x in route if HAND["width"](w, x) == 2] == (
            [149, 112] if not i else [149])
        assert all(HAND["width"](w, x) <= 2 for x in route)
        for handling in (False, True):
            path, root, basis = HAND["forest"](w, edges, handling=handling)
            assert root[a] == root[b] == root[c]
            k = add(path[b], path[a], -1)
            g = add(path[c], path[a], -1)
            link = {(149, 112): 1, (112, 149): 1}
            assert bool(reduce(add(link, ROUND, -1), basis)) == (i == 0)
            if handling:
                assert not reduce({(112, -2): 1}, basis)
                assert bool(reduce(add(g, ROUND, -8), basis)) == (i == 1)
                widths.append((k, g))
                for f in basis.values():
                    reduce(f, pooled, True)
            else:
                bypass = ROUND_SUM if i else add(ROUND_SUM, link)
                assert not reduce(add(add(k, bypass), ROUND, -8), basis)
                assert not reduce(add(g, ROUND, -8), basis)
                assert not reduce(add(add(k, contrast()), ROUND, -6-i), basis)
                assert witness(pred, succ, rc, edges, path, root, 0) == (F(5+i, 8), 1)
                witnesses.append(witness(pred, succ, rc, edges, path, root, 1800*(-1)**i))

    assert words[0] == words[1] and len(words[0][0]) == 11
    base_comparison(words[0][0])
    for _, g in widths:
        assert not reduce(add(g, ROUND, -8), pooled)
    assert not reduce(add(add(widths[1][0], widths[0][0], -1), ROUND, -1), pooled)
    (left, q), (right, r) = witnesses
    assert r-q == F(9, 25)
    assert F(11, 16)-left == right-F(11, 16) == F(1, 25)
    print("Fixed contrast separates fractions by 1/8. Contrast drift 9/25 reaches a tie.")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
    score()
