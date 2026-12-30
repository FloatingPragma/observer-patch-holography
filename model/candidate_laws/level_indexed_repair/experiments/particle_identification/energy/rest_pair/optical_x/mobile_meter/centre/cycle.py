"""What can all common, constant-increment readings retain? Pure integer checks."""

from collections import Counter
from functools import cache
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
R = run_path(str(HERE / "rig.py"))
M, P, Y = (R[k] for k in ("M", "P", "Y"))
WORK, EDGES, READERS = (R[k] for k in ("WORK", "EDGES", "READERS"))
COUNT = 3 ** len(WORK)
UNITS = {u: 3**i for i, u in enumerate(WORK)}
# Reflect the two sides. Normalize a deposit at the far end to -1 modulo 30.
PRICE = {u: (11 * x) % 30 for x, pair in zip(
    (1, 2, 5, 8, 19), R["PAIRS"], strict=True
) for u in pair}


def orbits(perm):
    assert set(perm) == set(perm.values())
    left = set(perm)
    while left:
        u = left.pop()
        cycle = [u]
        while perm[cycle[-1]] != u:
            cycle.append(perm[cycle[-1]])
            left.remove(cycle[-1])
        yield cycle


def eight():
    """Trace each worker through recorded issues. Compare three Y probes with P."""
    books = M["load"](HERE.parent / "books.json.gz")
    survey = M["load"](HERE.parent / "phases.json.gz")
    settings = M["G"]["phases"]()
    workers = M["REMOTE"]
    index = {x: j for j, x in enumerate(settings)}
    assert len(index) == 2466
    assert set(books) == set(survey) == {f"{s}/{w}" for s in (-1, 1) for w in (3, 4)}
    for key, row in survey.items():
        M["phase_survey"](books[key], row, settings)
        shifts, outlets = {}, {}
        for u, price in ((P, -1), (Y, -3)):
            move, gain = {}, {}
            for j, (_, pulse) in enumerate(row["results"][str(u)]["shots"]):
                h = dict(zip(workers, settings[j], strict=True))
                v = u
                for out in bytes.fromhex(pulse)[::2]:
                    assert out == h[v]
                    h[v] = (out + 1) % 3
                    v = M["G"]["PEERS"](v)[out]
                assert v in M["OUT"]
                move[j] = index[tuple(h.values())]
                gain[j] = M["WEIGHTS"].get(v, 0)
            cycles = list(orbits(move))
            assert len(cycles) == 9
            assert all(len(c) == 274 and sum(gain[j] for j in c) == 274 * price
                       for c in cycles)
            shifts[u], outlets[u] = move, gain
        y = shifts[Y]
        for j in y:
            assert shifts[P][j] == y[y[y[j]]]
            assert sum(outlets[Y][i] for i in (j, y[j], y[y[j]])) == outlets[P][j] - 8
    return tuple(Counter(outlets[u].values()) for u in (P, Y))


def smallest():
    """Enumerate connected nonzero ternary support at the edge, including zeros fixed outside."""
    from itertools import product

    near = cache(M["G"]["PEERS"])

    def extend(prices):
        if sum(bool(a) for a in prices.values()) > len(WORK):
            return
        for u, weight in prices.items():
            if not weight:
                continue
            missing = [v for v in near(u) if v not in prices]
            total = sum(prices.get(v, 0) for v in near(u))
            if not missing:
                if total % 3:
                    return
                continue
            for values in product(range(3), repeat=len(missing)):
                if (total + sum(values)) % 3 == 0:
                    yield from extend({**prices, **dict(zip(missing, values, strict=True))})
            return
        yield tuple(sorted((u, k) for u, k in prices.items() if k))

    supports = set(extend({P: 2, Y: 2}))
    assert tuple(sorted((u, k % 3) for u, k in PRICE.items())) in supports
    return Counter(map(len, supports))


def alternative():
    """Keep the P-side far standard. Reverse just one part of the bipartite graph."""
    colours = {P: 1}
    todo = [P]
    while todo:
        u = todo.pop()
        for v in EDGES[u]:
            if v in WORK and v not in colours:
                colours[v] = -colours[u]
                todo.append(v)
    sign = {u: PRICE[u] * colours[u] % 6 for u in WORK}
    assert all((3 * sign[u] - sum(sign.get(v, 0) for v in EDGES[u])) % 6 == 0
               for u in WORK)
    assert sign[R["FAR"]] == sign[P] == 5 and sign[Y] == 1
    return sign


def value(x):
    return sum(PRICE[u] - PRICE.get(v, 0) for u in WORK
               for v in EDGES[u][:x // UNITS[u] % 3]) % 30


def pay(x, u):
    """Fixed-aperture calculation for a single surplus with all reserves present."""
    while u in UNITS:
        w = UNITS[u]
        k = x // w % 3
        x += w if k < 2 else -2 * w
        u = EDGES[u][k]
    return x, u


def windows():
    """Double the length of a repeated probe word by composing two half windows."""
    step, exits = zip(*(pay(x, R["FAR"]) for x in range(COUNT)), strict=True)
    words = [int(u == READERS[0][0]) + 2 * int(u == READERS[1][0]) for u in exits]
    # One bit per reader in each two-bit digit, first frame most significant.
    for j in range(8):
        if j == 7:
            tail, low = step, words
        words = [(w << (2 << j)) | words[y] for w, y in zip(words, step, strict=True)]
        step = [step[y] for y in step]
    assert R["FRAMES"] == 256 + 128
    return ([(w << 256) | low[y] for w, y in zip(words, step, strict=True)],
            [tail[y] for y in step])


@cache
def decoder():
    """The two independent word maps. No entrance, sense, path or initial doors."""
    for u in WORK:
        assert (3 * PRICE[u] - sum(PRICE.get(v, 0) for v in EDGES[u])) % 30 == 0
    assert PRICE[R["FAR"]] == 29
    words, after = windows()
    mask = (4 ** R["FRAMES"] - 1) // 3
    tables = ({}, {})
    for x, (w, y) in enumerate(zip(words, after, strict=True)):
        for i, table in enumerate(tables):
            key = (w >> i) & mask
            stored = table.setdefault(key, y)
            assert stored == y
    states = set(after)
    assert len(states) == 11880
    for table in tables:
        assert len(table) == len(states) and set(table.values()) == states
    return tables


def quotient():
    """Collapse P and Y only after checking their complete permutations."""
    states = set(decoder()[0].values())
    p, y = ({x: pay(x, u)[0] for x in states} for u in (P, Y))
    for move in (p, y):
        assert set(move.values()) == states
        assert Counter(map(len, orbits(move))) == {3960: 3}
    assert all(p[y[x]] == y[p[x]] for x in states)
    relative = {y[x]: p[x] for x in states}
    cycles = list(orbits(relative))
    assert Counter(map(len, cycles)) == {396: 30}
    labels = {x: value(x) for x in states}
    assert all((labels[p[x]] - labels[x]) % 30 == (labels[y[x]] - labels[x]) % 30
               == 11 for x in states)
    assert {labels[c[0]] for c in cycles} == set(range(30))
    return labels
