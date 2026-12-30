"""Read the three consecutive receipts on one paid clock and replay all unclocked paths."""

from collections import Counter
from itertools import pairwise
from pathlib import Path
from runpy import run_path
import gzip
import json

HERE = Path(__file__).resolve().parent
PARENT = run_path(str(HERE.parents[1] / "read.py"))
E = (1706436, 1794662, 1882889)
S, W, M = 1091, 195, 152


def free(chart, base):
    old = PARENT["F"]["books"](202)
    source = 21
    target, workers = PARENT["setup"](old, source, True)
    assert [old["sites"][i] for i in (source, target, 8)] == [S, W, M]
    start = old["hands"].copy() + [0]
    PARENT["counted"](old, source, workers, start, E[0] - 1)
    stocksites = {old["sites"][i] for i in workers}
    doors = {old["sites"][i]: start[i] for i in workers}
    pos = Counter()
    actual = []
    cum = []
    total = 0
    for n in range(E[0], E[-1] + 1):
        u = S
        while u in stocksites:
            w = base[u][pos[u]]
            assert w == doors[u]
            doors[u] = (w + 1) % 3
            pos[u] += 1
            v = chart[u][0][w]
            got = base[v][pos[v]]
            assert 3 <= got < 6 and chart[v][1][got - 3] == u
            pos[v] += 1
            total += 1
            u = v
        if u == W:
            actual.append(n)
            cum.append(total)
    assert actual == list(E) and all(pos[u] == len(t) for u, t in base.items())
    return cum


def signed(words, chart):
    issued, received = Counter(), Counter()
    for u, book in words.items():
        groups = Counter(book)
        for w, n in groups.items():
            assert 0 <= w < 6
            if w < 3:
                issued[u, chart[u][0][w]] += n
            else:
                received[chart[u][1][w - 3], u] += n
    assert issued == received
    return issued


def check():
    data = json.loads(gzip.decompress((HERE / "books.json.gz").read_bytes()))
    chart = {int(u): s for u, s in data["chart"].items()}
    assert set(data["runs"]) == {"-1", "0", "3", "4"}
    base = {int(u): bytes.fromhex(w) for u, w in data["runs"]["-1"]["books"].items()}
    assert data["runs"]["-1"]["hits"] == list(E)
    cum = free(chart, base)
    assert cum == [14, 357404, 714789]
    for q in (0, 3, 4):
        row = data["runs"][str(q)]
        assert row["hits"] == list(E)
        words = {int(u): bytes.fromhex(w) for u, w in row["books"].items()}
        network = signed(words, chart)
        shift = chart[M][0].index(W)
        budget = cum[-1] + 3 * q * (E[-1] - E[0] + 1) + 3
        turn = bytes((shift, (shift + 1) % 3, (shift + 2) % 3))
        assert words[M] == (turn * (budget // 3 + 1))[:budget]
        assert sum(n for (u, v), n in network.items() if u == M) == budget
        projected = {}
        for u, tape in words.items():
            if u == M:
                continue
            delete = bytes([3 + chart[u][1].index(M)]) if M in chart[u][1] else b""
            science = tape.translate(None, delete)
            if science:
                projected[u] = science
        assert projected == base
        tick = 3 + chart[W][1].index(M)
        dates = []
        count = 0
        for w in words[W]:
            if w == tick:
                count += 1
            else:
                dates.append(count)
        assert count > dates[-1]
        assert dates == [
            (work + 2) // 3 + q * (n - E[0] + 1) for n, work in zip(E, cum, strict=True)
        ]
        gaps = [b - a for a, b in pairwise(dates)]
        expected = {0: [119130, 119128], 3: [383808, 383809], 4: [472034, 472036]}
        assert gaps == expected[q]
        print(
            q,
            "extra turns per source admission; preceding marks",
            dates,
            "differences",
            gaps,
        )
    print("All 176,454 ordinary shots and all signed motor payments retained.")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run with assertions enabled.")
    check()
