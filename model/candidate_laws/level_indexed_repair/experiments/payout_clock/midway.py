"""Audit three simultaneous issues. Measurements use the local words alone."""
from collections import Counter
from itertools import product
from pathlib import Path
from runpy import run_path

M = run_path(str(Path(__file__).with_name("mark.py")))
F = M["F"]
DIGEST = "a24d9544de00696bb3efdecffbcdf9c872f73dab41955a63d72ae89bf25b41e3"
O, I, J, W = 4468, 4452, 4455, 4448
MENU = list(product(range(-1, 2), range(-1, 2), range(-2, 3), range(-1, 2)))


def sign(x):
    return int(x > 0) - int(x < 0)


def names(u, words, links):
    """Incoming payer or negative outgoing destination, ignoring labels."""
    doors = links[u]
    return [sorted(doors)[d-3] if d >= 3 else -doors[d] for d in (w & 7 for w in words)]


def compare(pair, a, b):
    first, second = pair
    assert first in (a, b)
    if second > 0:
        assert {first, second} == {a, b}
        return 0
    return -1 if first == a else 1


def settings(hand, i, j, k, t):
    hand = hand.copy()
    hand.update({4478: 1, 4475: 2, 4458: 1, 4460: 0, 4395: 0, 4410: 1, 4415: 1,
                 4412: 2, 4406: 2, 1356: 1, 1359: 2, 1352: 2, 4361: 2, 1303: 1, 1300: 2,
                 4378: 1-i, 4450: (1, 0, 2)[j+1], 4435: 0 if k <= 0 else 2,
                 4524: 1 if k <= 0 else 2*(k-1), 4425: (1, 0, 2, 2, 0)[k+2],
                 4403: 1 if t < 0 else 2, 4401: 1 if t > 0 else 2})
    return hand


def design(key, links, opening):
    """Check the separate-route calculation without using it for the readings."""
    i, j, k, t = key
    hand = settings(opening, i, j, k, t)

    def follow(v, end):
        ready = hand.copy()
        path = [v]
        while path[-1] != end:
            assert len(path) <= 30
            u = path[-1]
            path.append(links[u][ready[u]])
            ready[u] = (ready[u] + 1) % 3
        return path

    p, q, d = follow(4427, O), follow(4471, O), follow(4475, W)
    assert (len(p), len(q), len(d)) == (26+2*k, 26+2*(i+j), 14+2*t)
    assert q.index(W)+1 == 14+2*i
    assert [n+1 for n, u in enumerate(q) if u == I] == [4, 12+2*i, 20+2*(i+j)]
    assert set(p) & set(q) == {O} and set(p+q) & set(d) == {W}
    assert [v for v in q if v in (W, J)] == [J, W, J, J]
    drain = follow(4361, 1300)
    assert links[1300][hand[1300]] not in links and set(drain).isdisjoint(p+q+d)


def replay(key, panel, links, opening, sink, reverse, words):
    count = 2 if panel == 0 else 3
    labels = Counter({4458: 0 if panel == 2 else 128})
    first = {}

    def stop(books, paid):
        if not first and O in paid:
            first.update({v: bytes(w) for v, w in books.items()})
        return (len(books[O]) >= count+2 and
                sum((w & 7) >= 3 for w in books.get(I, ())) >= 3)

    records = M["paid_prefix"](links, settings(opening, *key), sink, {O: count},
                               labels, reverse, stop)
    assert set(records).isdisjoint((0, 7, 2006, 3696, 9030, 5518))
    assert records == words and first
    return {u: names(u, w, links) for u, w in first.items()}


def projected(active):
    """Remove only the added route through the first outer intake."""
    added = {4475, 4458, 4463, 4460, 4395, 4410, 4415, 4412, 4403, 4406,
             4401, 1356, 1359, 1352, 4361, 1296, 1303, 1300}
    out = {v: row for v, row in active.items() if v not in added}
    assert out[O][2] == -4475
    out[O] = out[O][:2] + out[O][3:]
    out[W] = [v for v in out[W] if v not in (4401, -4361)]
    return out


def read(key, panels, links, opening, sink, rev):
    i, j, k, t = key
    base, live, muted = panels
    cuts = [replay(key, p, links, opening, sink, rev, b) for p, b in enumerate(panels)]
    assert muted == {u: bytes(w & 7 for w in row) for u, row in live.items()}
    at_probe = compare(names(W, live[W][:2], links), J, 4401)
    relay = compare(names(J, live[J][:2], links), I, W)
    assert at_probe == sign(i-t)
    assert relay == sign(i-t-1)
    before = compare(names(O, base[O][2:4], links), 4427, 4471)
    after = compare(names(O, live[O][3:5], links), 4427, 4471)
    assert before == sign(k-i-j)
    assert after == sign(k-i-j+(at_probe > 0))
    if at_probe <= 0:
        assert projected(cuts[1]) == cuts[0]
    assert names(I, live[I][:5], links) == [4477, -4363, 4363, -4455, 4455]
    bit = bool(live[I][4] & 128)
    assert bit == (at_probe >= 0)
    reports = [bool(w & 128) for w in live[O][3:5] if names(O, [w], links) == [4471]]
    assert reports == ([bit] if after >= 0 else [])
    return bit, before != after, after != sign(k-min(i, t)-j), bool(reports)


def assess(rows, links, hand, sink, rev):
    assert len(rows) == 3
    assert all([tuple(key) for key, _ in panel] == MENU for panel in rows)
    results = {}
    local = {}
    endpoint = {}
    observed = Counter()
    for key, records in zip(MENU, zip(*rows, strict=True), strict=True):
        panels = [F["unpack"](words) for _, words in records]
        results[key] = read(key, panels, links, hand, sink, rev)
        design(key, links, hand)
        local[key] = panels[1][I][:5]
        endpoint[key] = panels[1][I], panels[1][O]
        bit, changed, _, report = results[key]
        observed[bit, report] += 1
    assert observed == {(True, True): 57, (False, True): 33, (True, False): 33, (False, False): 12}
    assert set(local.values()) == {bytes([5, 0, 3, 1, 4]), bytes([5, 0, 3, 1, 132])}
    # A balanced probe and one strictly ahead have identical endpoint books.
    for t, j, k in product((-1, 0), range(-1, 2), range(-2, 3)):
        assert endpoint[t, j, k, t] == endpoint[t+1, j, k, t]
    # Retrospective protocol using the bit, with the same unknown preparation.
    queries = 0
    for i, j, k in product(range(-1, 2), range(-1, 2), range(-2, 3)):
        for t in (1, 0):
            bit, changed, _, _ = results[i, j, k, t]
            queries += 1
            assert not changed and i <= t
            if bit:
                break
        assert (t if bit else -1) == i
    return (sum(row[1] for row in results.values()), sum(row[2] for row in results.values()),
            sum(row[3] for row in results.values()), queries)


def check():
    links, hand, sink, _, _ = F["opening"]()
    first, second = F["read"]("midway", DIGEST)
    counts = assess(first, links, hand, sink, False)
    assert assess(second, links, hand, sink, True) == counts
    return counts


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    print("Misses for two alternatives, reports, adaptive queries", check())
