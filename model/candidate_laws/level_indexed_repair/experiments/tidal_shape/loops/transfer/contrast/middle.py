"""What can an identical signed book at 233 determine about its middle stop?"""

from fractions import Fraction as F
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
LAB = run_path(str(HERE / "clocks.py"))
EDGE = run_path(str(HERE.parents[4] / "openRSI/switch/transit/intake/dial/edge.py"))
HAND = LAB["HAND"]
add, reduce = HAND["add"], HAND["reduce"]
ROUND = LAB["ROUND"]
UNIT = 10000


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


def check():
    source, cases, _ = LAB["archive"]()
    pooled = {}
    widths, words, witnesses = [], [], []
    for i, key in enumerate(("0-5-50", "29-46-50")):
        panel = LAB["LAB"]["panel"](source, cases[key], 0, tuple(map(int, key.split("-"))))
        w, _ = panel
        words.append(w[233])
        pred, succ, rc, edges, _ = EDGE["expanded"](panel)
        a, b, c = [rc[233, j] for j in (3, 4, 5)]
        assert all(HAND["width"](w, x) == 1 for x in (a, b, c))

        for handling in (False, True):
            path, root, basis = HAND["forest"](w, edges, handling=handling)
            assert root[a] == root[b] == root[c]
            k = add(path[b], path[a], -1)
            g = add(path[c], path[a], -1)
            if handling:
                widths.append((k, g))
                for f in basis.values():
                    reduce(f, pooled, True)
            else:
                assert not reduce(add(g, ROUND, -8), basis)
                assert not reduce(add(add(k, contrast()), ROUND, -6-i), basis)
                assert witness(pred, succ, rc, edges, path, root, 0) == (F(5+i, 8), 1)
                witnesses.append(witness(pred, succ, rc, edges, path, root, 1800*(-1)**i))

    assert words[0] == words[1] and len(words[0]) == 11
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
