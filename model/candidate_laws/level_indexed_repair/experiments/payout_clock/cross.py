"""Two matching endpoint records, three reversed issue orders and a local comparison."""
from collections import defaultdict, deque
from fractions import Fraction as Q
from graphlib import TopologicalSorter
from gzip import decompress
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
P = run_path(str(HERE / "paths.py"))
A = P["A"]
DIGEST = "917f2c51fd2e70f3d8d89e55cdc2086fd063ec3fb2105cce6a4b714102d03eff"
# Index of the issue stream to carry, one direction on each path.
FORWARD = ((8, 21), (21, 38), (38, 23), (8, 3), (3, 10), (10, 23))
STREAM = {edge: 0 for edge in FORWARD} | {(v, u): 1 for u, v in FORWARD}
ISSUES = {(8, 19): 0, (23, 40): 1}


def carry(books, opening, *, forward_only=False):
    """Read each book in order with one FIFO per contact. No global date."""
    marks = {u: [a - 121, b - 122] for u, (a, b) in zip(A["D"], opening[1], strict=True)}
    issues = {u: [0, 0] for u in books}
    pos = dict.fromkeys(books, 0)
    mail = defaultdict(deque)
    readings = {}
    while True:
        progressed = False
        for u, book in books.items():
            if pos[u] == len(book):
                continue
            peer = book[pos[u]]
            if peer > 0 and not mail[peer, u]:
                continue
            pos[u] += 1
            progressed = True
            xy, ij = marks[u], issues[u]
            if peer > 0:
                other, tag = mail[peer, u].popleft()
                if tag is not None:
                    k = STREAM[peer, u]
                    ij[k] = max(ij[k], other[k] + tag)
                for k in (0, 1):
                    xy[k] = max(xy[k], other[k])
                    # A returned receipt also certifies its matching issue.
                    ij[k] = max(ij[k], xy[k])
                if u in (19, 40):
                    xy[int(u == 40)] += 1
            elif peer < 0:
                edge = u, -peer
                if edge in ISSUES:
                    ij[ISSUES[edge]] += 1
                    readings[u, pos[u]] = (*xy, *ij)
                tag = None
                if edge in (FORWARD if forward_only else STREAM):
                    k = STREAM[edge]
                    tag = ij[k] - xy[k]
                    assert 0 <= tag <= 3, (edge, xy, ij)
                mail[edge].append((tuple(xy), tag))
        if not progressed:
            break
    assert all(pos[u] == len(book) for u, book in books.items())
    assert not any(mail.values())
    return readings


def trace(words, raw, rev, opening):
    books = A["P"]["decode"](words, rev)
    graph = A["T"]["predecessors"](books)
    order = tuple(TopologicalSorter(graph).static_order())
    X, Y, W, U = chains = [
        [(u, n) for n, peer in enumerate(books[u], 1) if peer == v]
        for u, v in ((19, 8), (40, 23), (8, -19), (23, -40))
    ]
    prior = P["ancestors"](graph, order, *chains)
    local = carry(books, opening)
    assert local == carry(dict(reversed(books.items())), opening)
    reduced = carry(books, opening, forward_only=True)
    dates, one_way = {}, {}
    for k, (sent, received, marks, start) in enumerate(((W, X, raw[0], 122), (U, Y, raw[1], 121))):
        for n, (e, f, m) in enumerate(zip(sent, received, marks, strict=True), 1):
            x, y, i, j = prior[e]
            # Before the first new report, each sender holds -1 at the cut.
            i, j = (n, j) if k == 0 else (i, n)
            x, y = x or -1, y or -1
            assert local[e] == (x, y, i, j)
            assert m - start == (x if k else y)
            assert 0 <= i - x <= 3 and 0 <= j - y <= 3
            dates[e] = 6 * (x + y) + i + j
            dates[f] = 7 * (n + m - start)
            # Omit the reverse reports. On W only its own index matters.
            assert reduced[e][:3] == (x, y, i)
            if k:
                assert reduced[e][3] == j
            one_way[e] = 16 * (x + y) + 4 * (i - x) + (j - y if k else 0)
            one_way[f] = 16 * (n + m - start)
    assert P["RATES"]["possible"](graph, order, dates)
    assert P["RATES"]["possible"](graph, order, one_way)
    return books, prior, W, U, dates


def affine(prior, W, U, *, single=False):
    # At both issues the senders see the same pair of counts.
    pairs = [(2, 1), (14, 10), (20, 13), (41, 25)]
    if single:
        pairs = [(2, 1), (11, 10), (14, 13)]
    for x, y in pairs:
        i, j = x + 2, y + 3
        w, u = W[i - 1], U[j - 1]
        assert prior[w][:2] == prior[u][:2] == [x, y]
        if x == (11 if single else 20):
            assert prior[w][3] >= j
        else:
            assert prior[u][2] >= i
    if single:
        for a, b, c in zip(*pairs):
            assert a + 3 * c == 4 * b
    else:
        for a, b, c, d in zip(*pairs):
            assert a + 4 * b + 2 * d == 7 * c


def fraction(dates, chain):
    a, b, c = [dates[chain[k - 1]] for k in (2, 4, 6)]
    return Q(b - a, c - a)


def check():
    plans = run_path(str(HERE / "acquire.py"))
    targets = plans["CROSS"]
    data = decompress((HERE / "cross.json.gz").read_bytes())
    assert sha256(data).hexdigest() == DIGEST
    earlier = decompress((HERE / "paths.json.gz").read_bytes())
    assert sha256(earlier).hexdigest() == P["DIGEST"]
    line = decompress((HERE / "line.json.gz").read_bytes())
    assert sha256(line).hexdigest() == "41f6a57a1b52e46b5360b2c40ff9d8caa768cc08dd70bdb5045b2aa251c9691a"
    results = []
    for row, base, old, extra in zip(json.loads(data), P["SOURCE"]["read"](),
                                     json.loads(earlier), json.loads(line), strict=True):
        assert row[:2] == base[:2] == old[:2] == extra[:2]
        key, opening, *cases = row
        assert key == [bool(results), 0, 0, 1, 113, 118]
        words, raw = P["replay"](key, opening, old[2:])
        _, prior, W, U, _ = trace(words, raw, key[0], opening)
        affine(prior, W, U)
        words, raw = P["replay"](key, opening, extra[2:], plans["LINE"], [(16, 16)])
        _, prior, W, U, _ = trace(words, raw, key[0], opening)
        affine(prior, W, U, single=True)
        assert len(cases) == len(targets) == 6
        trials, ratios = [], []
        for offset in (0, 3):
            words, raw = P["replay"](key, opening, cases[offset:offset+3],
                                     targets[offset:offset+3], [(2, 2), (4, 4), (6, 6)])
            assert raw == [[121, 123, 123, 123, 126, 126], [120, 120, 123, 123, 123, 126]]
            books, prior, W, U, dates = trace(words, raw, key[0], opening)
            for k in (2, 4, 6):
                if (k == 4) == (offset == 0):
                    assert prior[U[k - 1]][2] >= k
                else:
                    assert prior[W[k - 1]][3] >= k
            trials.append(books)
            ratios.append((fraction(dates, W), fraction(dates, U)))
        for u in (19, 40, 8, 23):
            assert (trials[0][u] == trials[1][u]) == (u in (19, 40))
        assert ratios[0][0] < ratios[0][1] and ratios[1][0] > ratios[1][1]
        results.append(ratios)
    assert len(results) == 2 and results[0] == results[1]
    return results[0]


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    print("Fractions at 8 and 23 on A and B", check())
