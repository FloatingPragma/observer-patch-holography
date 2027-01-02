"""Receipt intervals identifiable at one station from the neighbouring clocks."""
from collections import defaultdict
from fractions import Fraction as Q
from gzip import decompress
from hashlib import sha256
from itertools import pairwise
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
N = run_path(str(HERE / "network.py"))
S = N["S"]
Y = 12


def groups(books, memory=0):
    """Only signs and peers. Group matching launches by the local word."""
    paid, got = defaultdict(list), defaultdict(list)
    for u, word in books.items():
        last = None
        for i, (credit, v) in enumerate(word):
            if credit:
                last = u, i
                if Y in (u, v):
                    got[v, u].append(last)
            elif Y in (u, v):
                phrase = None if last is None else word[max(0, last[1] - memory):i + 1]
                paid[u, v].append((last, phrase))
    assert paid.keys() == got.keys()
    matched = defaultdict(list)
    for u, v in paid:
        for (start, phrase), end in zip(paid[u, v], got[u, v], strict=True):
            if start is not None:
                pair = (start, end) if u == Y else (end, start)
                matched[u, v, phrase].append(pair)
    return dict(matched)


def differences(vertices, matches, outside, calibration=None):
    """Propagate measured neighbour intervals, testing agreement on every cycle."""
    graph = defaultdict(list)
    shared = defaultdict(list)

    def join(group):
        for (i, a), (j, b) in pairwise(group):
            assert i[0] == j[0] == Y
            graph[i].append((j, b - a))
            graph[j].append((i, a - b))

    for key, group in matches.items():
        join([(i, outside[p]) for i, p in group])
        if calibration is not None and key in calibration:
            # At a common launch add the old target-minus-neighbour reading.
            # Only differences on the same direction enter the graph.
            i, p = group[0]
            shared[key[:2]].append((i, outside[p] + calibration[key]))
    for group in shared.values():
        join(group)
    origins, offsets = {}, {}
    for start in vertices:
        if start in origins:
            continue
        origins[start], offsets[start] = start, 0
        stack = [start]
        while stack:
            i = stack.pop()
            for j, d in graph[i]:
                t = offsets[i] + d
                if j in offsets:
                    if offsets[j] != t:
                        raise ValueError("Inconsistent external intervals")
                else:
                    origins[j], offsets[j] = start, t
                    stack.append(j)
    return origins, offsets


def directions(books, parent, prices, origins):
    """Realise each independent shift without moving any exterior receipt."""
    # Refine the positive price assignment to allow destination and prefix.
    edges, amounts = {}, {}
    for event, (p, key) in parent.items():
        if key[0] == "wait":
            u, i = event
            label = (u, books[u][p[1]:i + 1])
        else:
            label = key
        edges[event] = p, label
        assert amounts.setdefault(label, prices[key]) == prices[key]
    base = N["evaluate"](books, edges, amounts)
    arrival = {p: e for e, (p, label) in edges.items() if label[0] == "leg"}
    for anchor in set(origins.values()):
        changes = {}

        def move(e):
            return int(origins.get(e) == anchor)

        for event, (p, key) in edges.items():
            if key[0] == "leg":
                continue
            u, i = event
            v = books[u][i][1]
            # An issue to Y moves with its arrival. Other issues stay put.
            delta = move(arrival[event]) if v == Y else 0
            correction = delta - move(p)
            assert changes.setdefault(key, correction) == correction
        updated = {key: price + changes.get(key, 0) for key, price in amounts.items()}
        moved = N["evaluate"](books, edges, updated)
        for event, (p, key) in edges.items():
            if key[0] == "leg":
                assert moved[event] - base[event] == move(event)


def moved_rows():
    data = decompress((HERE / "listener.json.gz").read_bytes())
    assert sha256(data).hexdigest() == "6267614ea1b5c7fadab20126aa7462df2b159f339b413620259c3d6e095882da"
    rows = N["records"]()
    for name, updates in json.loads(data).items():
        row = rows[name]
        row["moved"] = updates["moved"]
        for u, (a, b, start) in row["moved"]["extra"].items():
            row["roster"][u] = [a, b]
            row["start"][u] = start
    return rows


def rank(rows):
    """Exact row reduction on the few remaining component translations."""
    basis = {}
    for row in rows:
        a = list(map(Q, row))
        for i in range(len(a)):
            x = a[i]
            if not x:
                continue
            if i not in basis:
                basis[i] = [t / x for t in a]
                break
            a = [t - x * u for t, u in zip(a, basis[i])]
    return len(basis)


def freedom(past, later):
    """Dimension of changed-run intervals left free by *all* external dates."""
    old, old_roots = past
    new, new_roots = later
    common = sorted(old.keys() & new.keys())
    directions = sorted({k[:2] for k in common})
    a = sorted(set(old_roots.values()))
    b = sorted(set(new_roots.values()))[2:]  # omit the two unconstrained starts
    rows = []
    for k in common:
        i = old_roots[old[k][0][0]]
        j = new_roots[new[k][0][0]]
        assert j in b
        rows.append([int(r == i) for r in a] + [int(d == k[:2]) for d in directions]
                    + [-int(r == j) for r in b])
    # Projection onto the new coordinates, modulo a common origin.
    return len(b) - 1 - rank(rows) + rank([r[:-len(b)] for r in rows])


def panel(row, kind, expected):
    """Use artificial dates only to verify reconstruction and its freedom."""
    books, index, parent = N["network"](row, kind)
    prices = N["assignment"](row, parent)
    y = sorted(e for e in index.values() if e[0] == Y)
    neighbours = {5, 25, 27}
    observations = {u: books[u] for u in neighbours | {Y}}
    dates = N["evaluate"](books, parent, prices)
    shift = -31 if kind == "collar" else 28
    outside = {e: dates[e] + shift * e[0] for e in index.values() if e[0] in neighbours}
    matches = groups(observations)
    roots, measures = differences(y, matches, outside)
    anchors = {r: dates[r] for r in set(roots.values())}
    assert (len(y), len(anchors)) == expected
    assert all(anchors[roots[i]] + measures[i] == dates[i] for i in y)
    directions(books, parent, prices, roots)
    for e in y[:2]:
        issue, _ = parent[e]
        assert parent[issue][0] is None
        assert all(e != start for start, _ in parent.values())
    return observations, index, y, outside, dates


def common_only(past, fresh, y, before, clock, after, actual):
    """Alternative on B. Supply all earlier dates but ignore words new to this run."""
    common = {k: g for k, g in fresh.items() if k in past}
    known = {k: clock[g[0][0]] - before[g[0][1]] for k, g in past.items()}
    assert len(common) == 21 and sum(map(len, common.values())) == 193
    assert sum(len(g) - 1 for g in past.values()) == 188

    def covers(keys):
        matches = {k: common[k] for k in keys}
        roots, delta = differences(y, matches, after, known)
        if len(set(roots.values())) != 3:
            return False
        assert all(delta[i] == actual[i] - actual[y[2]] for i in y[2:])
        return True

    assert covers(common)
    needed = {k for k in common if not covers(common.keys() - {k})}
    assert len(needed) == 17 and covers(needed)
    assert needed == {k for k in common if k[1] in (5, Y)}


def transfer(row, b):
    old, number, x, before, clock = panel(row, "collar", (104, 13 if b else 12))
    new, _, y, after, actual = panel(row, "moved", (105 if b else 107, 12))
    chosen = ((156, 157, 158, 161, 169, 175, 220, 227, 240) if b else
              (155, 157, 160, 171, 177, 185, 217, 226))
    past, fresh = groups(old), groups(new)
    orig, local = differences(x, past, before)
    later, _ = differences(y, fresh, after)
    assert freedom((past, orig), (fresh, later)) == len(chosen) - 1
    # Learn from just the specified intervals at 12 and neighbour differences.
    marks = {number[Y, j]: clock[number[Y, j]] - clock[x[2]] for j in chosen}
    assert all(orig[r] == r for r in marks)
    calibration = {}
    for key, group in past.items():
        i, p = group[0]
        if orig[i] in marks:
            calibration[key] = marks[orig[i]] + local[i] - before[p]

    # No target reading from the changed run enters the prediction.
    roots, predicted = differences(y, fresh, after, calibration)
    assert set(roots.values()) == set(y[:3])
    assert all(roots[i] == y[2] for i in y[2:])
    assert all(predicted[i] == actual[i] - actual[y[2]] for i in y[2:])
    shifted = {k: v + 17 * k[0] - 3 * k[1] for k, v in calibration.items()}
    assert (roots, predicted) == differences(y, fresh, after, shifted)

    if b:
        common_only(past, fresh, y, before, clock, after, actual)

    # With one more entry of memory, even the entire earlier book leaves a split.
    longer = {k: clock[g[0][0]] - before[g[0][1]] for k, g in groups(old, 1).items()}
    revised, _ = differences(y, groups(new, 1), after, longer)
    assert len(set(revised.values())) == 4
    return len(y) - 3


def units(row, kind):
    """First two consecutive comparisons on B, using the neighbours' own units."""
    books, index, parent = N["network"](row, kind)
    matches = groups({u: books[u] for u in (5, 12, 25, 27)})
    triples = {5: (153, 156, 159), 25: (104, 105, 108), 27: (105, 108, 111)}
    y = [index[12, j] for j in (156, 159, 162)]
    dates = N["evaluate"](books, parent, N["assignment"](row, parent))
    for u, abc in triples.items():
        events = [index[u, k] for k in abc]
        assert any(group[:3] == list(zip(y, events)) for group in matches.values())
        # Exercise conversion from an arbitrary affine scale at each reader.
        a, b, c = [u * dates[e] + 37 for e in events]
        scale = Q(dates[y[1]] - dates[y[0]], b - a)
        assert scale * (c - b) == dates[y[2]] - dates[y[1]]
    # Receipt number itself fails, even allowing one scale and origin per book.
    count = {e: Q(j - abc[0], abc[1] - abc[0])
             for u, abc in triples.items() for (home, j), e in index.items() if home == u}
    try:
        differences(sorted(e for e in index.values() if e[0] == Y), matches, count)
    except ValueError as exc:
        assert str(exc) == "Inconsistent external intervals"
    else:
        raise AssertionError("Equal receipt ticks passed the next comparison")


def check():
    rows = moved_rows()
    for label in "ABC":
        row = rows[S[label]]
        b = label == "B"
        gaps = transfer(row, b)
        print(label, gaps, "gaps fixed after the third receipt under repeated contrasts.")
        if b:
            for kind in ("collar", "moved"):
                units(row, kind)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
