"""Paired group timing, omitted receivers, and incompatible local durations."""

from collections import Counter
from pathlib import Path
from runpy import run_path


HERE = Path(__file__).resolve().parent
B = run_path(str(HERE / "books.py"))
S = run_path(str(HERE / "system.py"))
M = run_path(str(HERE / "marks.py"))
W = run_path(str(HERE / "blind.py"))

# Rank, upper bound, ordered links carrying immediate returns, then
# checked pairs with different payers, possible such pairs, in one group.
EXPECTED = {
    63445: (70, 70, 108, 15706, 19915, 597),
    63446: (70, 70, 108, 16031, 20720, 603),
    63447: (39, 70, 69, 922, 2098, 39),
    63448: (70, 70, 101, 6454, 8340, 257),
    63449: (310, 310, 468, 2584416, 3200773, 16336),
    63450: (308, 310, 437, 208659, 329938, 1208),
}


def routes(graph, start, end, forward, omit=None):
    """Shortest comparison. If forward, require a causal sequence of offers."""
    assert start[0] != omit and end[0] != omit
    previous = {start: None}
    todo = [start]
    for u in todo:
        if u == end:
            break
        for v, sign in graph[u]:
            if v not in previous and v[0] != omit and (not forward or sign > 0):
                previous[v] = u
                todo.append(v)
    if end not in previous:
        return None
    path = []
    while end is not None:
        path.append(end)
        end = previous[end]
    return path[::-1]


def witness(books, system, target, first, last, steps, via):
    edges, _, _, graph, _, _, height = system
    a, b = (target, first), (target, last)
    path = routes(graph, a, b, True)
    assert len(path) == steps+1 and height[b]-height[a] == steps
    if steps <= 4:
        print("return", path)
    # Rebuild a second comparison. Use the final payer of each group.
    terminal = {n: row[-1] for n, row in books[target][0]}
    payers = {v: u for u, v in edges if v in (a, b) and u[0] == terminal[v[1]]}
    other = routes(graph, payers[a], payers[b], False, omit=target)
    if via is None:
        assert other is None
        return
    assert len(other)-1 == via
    signed = 0
    for u, v in zip(other, other[1:]):
        arc, = [k for w, k in graph[u] if v == w]
        signed += 1 if arc > 0 else -1
    assert signed == steps


def twins(data, books, system, u, a, b, code, lengths):
    raw = bytes.fromhex(data["tape"][u])
    cuts = [i for i, x in enumerate(raw) if x % 8 >= 3]
    groups = dict(books[u][0])
    assert groups[a] == groups[b] and groups[a+1] == groups[b+1]
    for credit, (steps, via) in zip((a, b), lengths, strict=True):
        assert raw[cuts[credit-1]:cuts[credit]+1].hex() == code
        witness(books, system, u, credit, credit+1, steps, via)


def special(seed, d, books, system, echoes):
    if seed == 63445:
        twins(d, books, system, 3, 29, 38, "fdfaf8fc", [(2, 6), (4, 16)])
        witness(books, system, 3, 18, 19, 2, 6)
        g = dict(books[3][0])
        assert (g[18], g[19]) == ((0, 6, 12), (0,))
    if seed == 63446:
        twins(d, books, system, 35, 23, 26, "fcf8fb", [(2, 12), (100, None)])
        ring = B["CYCLE"]
        links = set(system[0])
        for u, v in zip(ring, ring[1:]+ring[:1], strict=True):
            assert (u, v) in echoes and (v, u) in echoes
            relay, sender = (u, v) if u % 2 == 0 else (v, u)
            middle = (relay, 2 if relay == 32 else 3)
            assert ((sender, 3), middle) in links and (middle, (sender, 6)) in links
    if seed == 63448:
        witness(books, system, 3, 15, 17, 4, 6)
        g = dict(books[3][0])
        assert g[15] == g[17] == (0, 12) and 16 not in g


def compare(d, other):
    seed = d["options"]["seed"]
    assert other["graph"] == d["graph"]
    books, reverse = B["records"](d), B["records"](other)
    for (groups, got, sent), (flipped, received, issued) in zip(books, reverse, strict=True):
        assert got == received and sent == issued
        assert [(h, row[::-1]) for h, row in groups] == flipped
    system = S["forest"](books)
    edges, labels, _, _, _, roots, h = system
    assert len(set(roots.values())) == 1
    assert len(labels) == sum(v < len(books) for row in d["graph"] for v in row)
    for u, (groups, _, _) in enumerate(books):
        z = [h[u, c] for c, _ in groups]
        assert all(y > x and (y-x) % 2 == 0 for x, y in zip(z, z[1:]))
    rank, bound, echoes = S["measure"](len(books), system)
    special(seed, d, books, system, echoes)
    results = W["compare"](books, d["intake"])
    flipped = W["compare"](reverse, other["intake"])
    for one, two in zip(results, flipped, strict=True):
        assert not one["backwards"] and two["backwards"] == two["same"]
        two.pop("backwards")
        assert one == two
    total = sum(results, Counter())
    assert total["offers"] == len(edges)
    stats = (rank, bound, len(echoes), total["cross"], total["possible"], total["same"])
    assert stats == EXPECTED[seed]
    print(seed, len(h), len(edges), stats, flush=True)
    for c in (3, 21):
        counts = results[c]
        print("receiver", c, counts["cross"], counts["possible"], counts["same"])


def check():
    cases = B["load"]()
    B["check_costs"](cases)
    assert M["check"](cases, B["records"], B["read"]("marks")) == 352
    for ordinary, reverse in zip(cases[::2], cases[1::2], strict=True):
        compare(ordinary, reverse)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
