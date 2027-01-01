"""Bracket a direct delivery by the reply on the same two ordinary books."""

from collections import Counter, defaultdict
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
BASE = next(p for p in HERE.parents if p.name == "level_indexed_repair")
LAB = (
    BASE
    / "experiments/tidal_shape/reply_area/three/echo/ring/pitch/transfer/list/click/arms/twins/exchange"
)
L = run_path(str(LAB / "limit.py"))
S, U = L["S"], L["U"]
P = S["P"]


def pair(w, pr):
    slots = P["slots"](pr)
    paid, got = defaultdict(list), defaultdict(list)
    for i, u in enumerate(U):
        for j, op in enumerate(w[u]):
            if op < 3:
                v = P["NEAR"][i][op]
                if v != 42:
                    paid[u, v].append((u, j))
            else:
                got[slots[u][op - 3], u].append((u, j))
    assert paid.keys() == got.keys()
    return {r: s for e in paid for s, r in zip(paid[e], got[e], strict=True)}


def select(w, origin, h, v):
    # Issue k at h, a receipt from v and two equal three-issue words.
    # At v require a reply after k immediately followed by booking k+1.
    tickets = [(i, j) for (b, j), (a, i) in origin.items() if (a, b) == (h, v)]
    tickets.sort()
    assert len(tickets) == 240 and tickets == sorted(tickets, key=lambda t: t[1])
    for k in range(203, 207):
        (s, x), (t, y), (u, z) = tickets[k - 1 : k + 2]
        if w[h][s + 1 : u + 1] != bytes([3, 0, 1, 2, 0, 1, 2]):
            continue
        if origin[h, s + 1] != (v, y - 1) or x >= y - 1 or z <= y + 1:
            continue
        assert t == s + 4 and u == s + 7
        assert w[v][x] == w[v][y] == w[v][z] >= 3
        assert w[v][y - 1] == 0
        return k, s, t, u, x, y, z
    raise AssertionError("No local comparison")


def orders(w, origin):
    # Identify each receipt with its matching issue plus a proposed delay.
    # These are feasibility examples, independent of any simulator dates.
    ids = {}
    parents = []
    links = []
    order = []
    indegree = []
    for h, book in w.items():
        for i, op in enumerate(book):
            if op < 3:
                ids[h, i] = len(parents)
                parents.append([])
                links.append([])
                indegree.append(0)
    for h, book in w.items():
        previous = None
        for i, op in enumerate(book):
            event = (h, i)
            index = ids[origin.get(event, event)]
            receive = op >= 3
            if previous is not None:
                j, old = previous
                parents[index].append((j, old, receive))
                links[j].append(index)
                indegree[index] += 1
            previous = index, receive
    order = [i for i, n in enumerate(indegree) if not n]
    for j in order:
        for i in links[j]:
            indegree[i] -= 1
            if indegree[i] == 0:
                order.append(i)
    assert len(order) == len(ids)
    return ids, parents, order


def example(w, origin, graph, h, v, cut, varying):
    """Extend one selected comparison to every signed event of this history."""
    ids, parents, order = graph
    _, s, t, u, x, y, z = cut
    delay = [1] * len(order)
    zero = ids[v, y - 1]  # issue of the reply
    anchors = {zero: 0, ids[h, t]: 101, ids[h, u]: 201}
    if varying:
        # Match the two single booking gaps (102), with 20 extra units
        # before the final gap. Only one payment needs a different delay.
        delay[ids[h, u]] = 23
        prev = (v, z - 1)
        j = ids[origin.get(prev, prev)]
        anchors[j] = 122 - (delay[j] if prev in origin else 0)
    dates = [-100000] * len(order)
    for i in order:
        for j, old, new in parents[i]:
            dates[i] = max(dates[i], dates[j] + old * delay[j] - new * delay[i] + 1)
        if i in anchors:
            assert dates[i] <= anchors[i]
            dates[i] = anchors[i]

    def date(a, i):
        event = (a, i)
        j = ids[origin.get(event, event)]
        return dates[j] + (delay[j] if event in origin else 0)

    for a, book in w.items():
        assert all(date(a, i) < date(a, i + 1) for i in range(len(book) - 1))
    a1 = date(h, t) - date(h, s + 1)
    a2 = date(h, u) - date(h, t)
    z1 = date(v, y) - date(v, y - 1)
    z2 = date(v, z) - date(v, y)
    d1 = date(v, y) - date(h, t)
    d2 = date(v, z) - date(h, u)
    e = date(h, s + 1) - date(v, y - 1)
    wait = date(v, y - 1) - date(v, x)
    assert date(h, s + 1) - date(h, s) == 1 + wait + e
    assert a1 == a2 == 100 and z1 == 102 and d1 == e == 1
    assert d2 - 2 * d1 - e == z2 - z1 + a1 - a2
    if varying:
        assert z2 == 122 and date(v, z) - date(v, z - 1) == z1 and d2 == 23
    else:
        assert z2 == 100 and d2 == 1 and date(v, z) - date(v, z - 1) < z1


def check():
    counts = Counter()
    settings = set()
    for gi, group in enumerate(L["read"]()):
        assert len(group) == 64
        for i, k, op, _, raw, marks, _ in group:
            settings.add((gi, i, k, op))
            words = tuple(map(bytes.fromhex, raw))
            assert marks == L["D"]["R"]["C"]["reports"](gi >= 2, words)
            w = dict(zip(U, words, strict=True))
            origin = pair(w, gi >= 2)
            graph = orders(w, origin)
            for h, v in ((19, 8), (40, 23)):
                cut = select(w, origin, h, v)
                j, s, t, u, x, y, z = cut
                counts[h, j] += 1
                if (gi, i, k, op) == (0, 20, 0, "XX"):
                    print(
                        h,
                        "turn",
                        j,
                        "entries",
                        s + 1,
                        s + 2,
                        t + 1,
                        u + 1,
                        "relay",
                        x + 1,
                        y,
                        y + 1,
                        z + 1,
                    )
                for varying in (False, True):
                    example(w, origin, graph, h, v, cut, varying)
    assert len(settings) == 256
    for h in (19, 40):
        assert [counts[h, k] for k in range(203, 207)] == [100, 92, 36, 28]
    print("256 histories, 512 comparisons, 1024 full order controls")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
