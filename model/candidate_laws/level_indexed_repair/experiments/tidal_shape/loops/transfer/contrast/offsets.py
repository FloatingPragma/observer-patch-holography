"""Same-payer intervals on the first fifty and the 192 other two-buyer grants."""

from collections import Counter, defaultdict
from itertools import combinations
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
LAB = run_path(str(HERE / "compare.py"))
PULSE = run_path(str(HERE.parents[4] / "openRSI/switch/transit/intake/pulse/next.py"))
HAND, TEST = LAB["HAND"], LAB["TEST"]
add, reduce = HAND["add"], HAND["reduce"]


def other(third=False):
    for k, words, row, _ in PULSE["records"]():
        mode, arm, pair = k.split("/")
        if (arm == "C") != third:
            continue
        if not third and set(map(int, pair.split("-"))) <= {0, 5, 14}:
            continue
        assert mode == "plain"
        yield k, (words, row)


def dist(edges, x, y):
    adj = defaultdict(list)
    for a, b in edges:
        adj[a].append(b)
    depth = {x: 0}
    queue = [x]
    for v in queue:
        for u in adj[v]:
            if u not in depth:
                depth[u] = depth[v]+1
                queue.append(u)
            assert depth[u] == depth[v]+1
    return depth.get(y)


def read(data, early=False, traces=None):
    words, row = data
    pred, _, rc, edges = TEST["register"](data)
    if early:
        edges = [(x, y) for x, y in edges if 215 not in (x[0], y[0])]

    def received(u, k):
        a, b = LAB["interval"](words, row, u, k)
        assert a is not None
        return a

    def mark(event, v):
        past = TEST["R"]["reached"](pred, event)
        count = sum(words[t][j][0] for t, j in past if t == v)
        assert count
        return row["start"][str(v)][0]+count

    x, y = received(79, 29), received(79, 31)
    if traces is not None:
        before, after = traces
        assert row["start"]["79"][0] == 19 and row["start"]["110"][0] == 11
        for i in (23, 27, 29, 31):
            assert mark(received(79, i), 54) == before[i-20]
        assert mark(received(110, 22), 79) == after[10]
    m = mark(y, 54)-mark(x, 54)
    n = 2 if m == 4 else 1
    r = received(110, 22)
    live = y in TEST["R"]["reached"](pred, r)
    answer = mark(r, 79) if words[110][r[1]] == (1, 79) else None

    revised = (mark(received(79, 27), 54) - mark(received(79, 23), 54),
               mark(y, 54) - mark(received(79, 27), 54)) == (8, 7)
    path, root, basis = HAND["forest"](words, edges)

    def test(u, i, j, rounds):
        a, b = rc.get((u, i)), rc.get((u, j))
        if a not in root or root[a] != root.get(b):
            return False
        if not (HAND["width"](words, a) == HAND["width"](words, b) == 1
                and words[u][a[1]] == words[u][b[1]]):
            return False
        f = add(path[b], path[a], -1)
        return not reduce(add(f, HAND["CUT"]["ROUND"], -rounds), basis)

    return (m, answer, live, live and answer == 34+n, dist(edges, x, y),
            test(79, 29, 31, 2+n), test(79, 31, 33, 5),
            test(145, 6, 10, 9), test(108, 21, 24, 4), live and answer == (35 if revised else 36))


def archive(third):
    name, digest = (
        ("third", "49c0c9b9a86efb1d17f537e27eda96dc7930b0da12d7ad9771e3f8dcf5a33db2")
        if third else
        ("offsets", "a0b425d9cf0df177f490378b1976e7d5a4569e7d9d1234dfad536f84afc3ad83")
    )
    return PULSE["F"]["archive"](HERE, name, digest)


def minimal(records):
    # Can any two fixed positions in the registered prefix determine the answer?
    for i, j in combinations(range(12), 2):
        groups = defaultdict(set)
        for before, after in records.values():
            groups[before[i], before[j]].add(after[10])
        assert any(len(g) > 1 for g in groups.values())


def score(third):
    data = archive(third)
    if not third:
        minimal(data)
    outcome = Counter()
    misses = set()
    for key, panel in other(third):
        m, answer, order, hit, length, local, end, e, f, revised = read(panel, traces=data.pop(key))
        assert order and m in (3, 4) and length == 2*m and local and revised
        assert answer in (35, 36)
        if not hit:
            misses.add(key)
        outcome.update(dict(total=1, constant=answer == 35, reply=hit,
                            second=end, at145=e, at108=f))
    assert not data
    if third:
        assert misses == {"plain/C/29-50"}
        assert outcome == dict(total=66, constant=55, reply=65, second=65, at145=58, at108=58)
    else:
        assert misses == {"plain/A/29-50", "plain/B/0-29", "plain/B/0-50", "plain/B/29-50"}
        assert outcome == dict(total=126, constant=95, reply=122, second=122, at145=110, at108=109)
    print("C" if third else "A and B", dict(outcome))


def discovery():
    for stage in range(3):
        for p, _, _, data, _ in LAB["trials"](stage):
            m, answer, order, hit, length, local, end, e, f, _ = read(data, early=stage == 2)
            assert order and m in (0, 3, 4)
            assert hit and length == (8 if m == 4 else 6)
            assert local and end and e and f


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    discovery()
    score(False)
    score(True)
