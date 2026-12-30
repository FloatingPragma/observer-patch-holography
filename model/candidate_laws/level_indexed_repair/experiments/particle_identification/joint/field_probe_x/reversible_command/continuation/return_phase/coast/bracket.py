"""Bound a remote science receipt on H's journal using only local order and paid links."""

from collections import defaultdict
from graphlib import TopologicalSorter
from pathlib import Path
import gzip
import json

HERE = Path(__file__).resolve().parent
N, Z, H = 33358336, 33358343, 33358338


def reachable(start, edges):
    found = {start}
    todo = [start]
    while todo:
        for v in edges[todo.pop()]:
            if v not in found:
                found.add(v)
                todo.append(v)
    return found


def bracket(arm):
    tickets = [t for _, t in arm["science"]] + arm["pilot"]
    streams = defaultdict(lambda: [[], []])
    edges = defaultdict(list)
    back = defaultdict(list)

    def add(a, b):
        edges[a].append(b)
        back[b].append(a)

    for u, v, ow, iw, no, ni in tickets:
        a, b = (u, "issue", no), (v, "receipt", ni)
        streams[u][0].append((a, ow, v))
        streams[v][1].append((b, iw, u))
        add(a, b)
    books = {}
    for u, pair in streams.items():
        for stream in pair:
            stream.sort()
        queue = list(map(iter, pair))
        events = []
        for w in bytes.fromhex(arm["pages"][str(u)]):
            event, code, peer = next(queue[int(w >= 3)])
            assert code == w
            if events:
                add(events[-1][0], event)
            events.append((event, peer))
        assert all(next(q, None) is None for q in queue)
        books[u] = events
    # Acyclicity makes an incomparable pair extensible in either order.
    assert len(tuple(TopologicalSorter(back).static_order())) == 2 * len(tickets)
    n3 = [e for e, p in books[Z] if p == N and e[1] == "receipt"][2]
    before, after = reachable(n3, back), reachable(n3, edges)
    assert before & after == {n3}
    lower = next(e for e, _ in reversed(books[H]) if e in before)
    upper = next(e for e, _ in books[H] if e in after)
    return n3, lower, upper, books[H], before, after


def compare():
    panels = json.loads(gzip.decompress((HERE / "held.json.gz").read_bytes()))
    for width, arms in panels.items():
        for order in ["NWPZ", "ZPWN"]:
            caught = bracket(arms[f"{order}/W-intact/36/1"])
            empty = bracket(arms[f"{order}/W-withdrawn/36/1"])
            assert caught[3] == empty[3]
            for key in ("before", "pages"):
                assert (
                    arms[f"{order}/W-intact/36/1"][key][str(H)]
                    == arms[f"{order}/W-withdrawn/36/1"][key][str(H)]
                )
            local = [e for e, _ in caught[3]]
            for credit, prev, nxt in [(8, 66, 67), (9, 75, 76)]:
                i = local.index((H, "receipt", credit))
                assert local[i - 1] == (H, "issue", prev) and local[i + 1] == (
                    H,
                    "issue",
                    nxt,
                )
            bounds = {"NWPZ": (25, 62, 27, 68), "ZPWN": (24, 59, 26, 65)}
            n, a, m, b = bounds[order]
            assert caught[:3] == ((Z, "receipt", n), (H, "issue", a), (H, "receipt", 8))
            assert empty[:3] == ((Z, "receipt", m), (H, "issue", b), (H, "receipt", 9))
            print(width, order, "caught", caught[:3], "withdrawn", empty[:3])
            h8 = (H, "receipt", 8)
            assert h8 in caught[5]
            if order == "NWPZ":
                assert h8 in empty[4]
                assert (H, "issue", 68) in empty[4] and (Z, "receipt", 26) in empty[4]
            else:
                assert h8 not in empty[4] and h8 not in empty[5]


if __name__ == "__main__":
    compare()
