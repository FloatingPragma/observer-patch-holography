"""Transfer the optical timing prescription from 1486 to the settled 1477 openings."""

from collections import Counter, defaultdict
from pathlib import Path
from runpy import run_path
from heapq import heappop, heappush

F = run_path(str(Path(__file__).with_name("full.py")))
D, R = F["D"], F["R"]
P = R["P"]


def openings():
    prior = P["PRIOR"]
    stock, hand, _, sink, _ = prior["input_opening"]()
    base = prior["BASE"]
    contacts = base["BASE"]["load_file"](base["FREE"] / "contacts.json.gz")["202/1477"]
    depth = base["P"]["FREE_READ"]["ranges"](
        0, {int(u): c for u, c in contacts.items()}, sink
    )
    # Extra home outside the five loaded layers. No prior entry there.
    assert depth[194] == 10 and 194 not in stock and 194 not in hand
    data, _, _, _, old, _ = prior["OLD"]["P"]["P"]["inputs"]()
    panel = data["panels"]["97"]
    for stage in (
        panel["source"],
        panel["trials"][base["WEAK"]]["books"],
        old["books"]["97"]["flights"]["0"],
    ):
        assert "194" not in stage
    stock[194] = 0
    for label, prefix, roster, end, _, _ in R["load"]():
        assert end == sink and "194" not in prefix
        assert sum(x >= 3 for x in bytes.fromhex(prefix["18"])) == (
            55 if label == R["B"] else 53
        )
        assert sum(x >= 3 for x in bytes.fromhex(prefix["35"])) == 36
        profile = (4, 1, 1, 0) if label == R["B"] else (3, 3, 0, 0)
        _, s, h = P["settle"](profile, stock, hand, roster, sink)
        yield label, roster, sink, s, h, D["follow"](prefix, roster, sink)[0]


def forecast(opening, n, k, late=False, gate="single", lag=None):
    label, roster, sink, stock, hand, _ = opening
    s, h = stock.copy(), hand.copy()
    ready = Counter()
    book = defaultdict(bytearray)
    sends = defaultdict(list)
    takes = defaultdict(list)
    every = defaultdict(list)
    todo = []

    def event(t, u, kind, arg=None):
        key = t, u, kind
        if key not in every:
            heappush(todo, key)
        every[key].append(arg)

    s[52] += 1
    event(0, 52, 1)
    while todo:
        t, u, kind = heappop(todo)
        jobs = every.pop((t, u, kind))
        if kind == 0:
            for slot in sorted(jobs):
                book[u].append(3 + slot)
                takes[u].append(t)
                s[u] += 1
            trigger = {
                "before": (35, 3),
                "earlier": (18, 1 if label == R["B"] else 3),
            }.get(gate)
            if (u, len(takes[u])) == trigger:
                # External grant at the comparison cut. Place its first
                # eligible use on 52's cycle, or use a fixed lag as control.
                turn = 4 * (t // 4 + 1) if lag is None else t + lag
                event(turn, 52, 1, n)
            if u == 52 and trigger is None:
                if len(takes[u]) == 1:
                    s[u] += k
                if len(takes[u]) == 2 and not late:
                    s[u] += n - k
            if s[u] > 1:
                event(max(ready[u], t + 1), u, 1)
            continue
        s[u] += sum(j for j in jobs if j is not None)
        if s[u] > 1 and t >= ready[u]:
            ready[u] = t + 4
            for _ in range(min(3, s[u] - 1)):
                w = h[u]
                book[u].append(w)
                sends[u].append(t)
                h[u] = (w + 1) % 3
                s[u] -= 1
                v = roster[u][0][w]
                if v != sink:
                    event(t + 1, v, 0, roster[v][1].index(u))
            if u == 52 and late and len(sends[u]) == 2:
                assert k == 0
                s[u] += n
            if s[u] > 1:
                event(ready[u], u, 1)
    return {str(u): word.hex() for u, word in book.items()}, sends, takes


def trials():
    base = D["archive"]("books.json.gz", D["BASE"])
    split = D["archive"]("split.json.gz", D["SPLIT"])
    full = D["archive"]("full.json.gz", F["DIGEST"])
    earlier = D["archive"](
        "earlier.json.gz",
        "9e4a634b208b418410c78cd3fb10bbddef77c5b5160372c0fdd1b8438a666771",
    )
    assert earlier.keys() == full.keys()
    for o in openings():
        label = o[0]
        assert set(earlier[label]) == {"15", "24", "36"}
        for amount, r in earlier[label].items():
            yield o, r, int(amount), 0, False, "earlier"
        for key, r in base[label].items():
            cut, n = map(int, key.split("/"))
            yield o, r, n, n if cut == 70 else 0, cut == 71, "single"
        for key, r in split[label].items():
            n, k = map(int, key.split("/"))
            yield o, r, n, k, False, "divided"
        for key, r in full[label].items():
            amount, gate = key.split("/")
            n = int(amount)
            yield (
                o,
                r,
                n,
                {"before": n, "on": n, "after": 0, "split": 12}[gate],
                gate == "after",
                gate,
            )


def check():
    counts = Counter()
    for o, r, n, k, late, gate in trials():
        words, send, take = forecast(o, n, k, late, gate)
        assert words == r["books"], (o[0], gate, n, k)
        _, marks, edge = D["follow"](words, o[1], o[2], o[-1])
        assert all(marks[key] == v for key, v in r["marks"].items())
        assert len(edge) == sum(map(len, take.values()))
        # Even issues, odd receipts and linked flights support the
        # monotone date change for arbitrary positive flight and response.
        assert all(t % 2 == 0 for row in send.values() for t in row)
        assert all(t % 2 == 1 for row in take.values() for t in row)
        dates = {}
        for site, word in words.items():
            h = int(site)
            paid, heard = iter(send[h]), iter(take[h])
            for j, op in enumerate(bytes.fromhex(word)):
                dates[h, j] = next(paid if op < 3 else heard)
            assert next(paid, None) is None and next(heard, None) is None
        assert all(
            dates[target] - dates[source] == 1 for target, source in edge.items()
        )
        counts[gate] += 1
        which = "new" if gate == "earlier" else "old"
        counts[which] += len(edge)
        counts["reports"] += sum(map(len, r["marks"].values()))
        if gate in ("single", "divided"):
            if not n:
                a, b, c = take[52][:3]
                assert (b - a, c - b) == (4, 8)
            continue
        assert len(r["marks"]) == 8
        v = send[52][2]
        assert take[79][:3] == [v + 1, v + 5, v + 5]
        assert send[79][:3] == [v + 2, v + 6, v + 6]
        assert take[110][0] == v + 3 and send[110][0] == v + 4
        assert take[52][2] == v + 7
        u = send[52][1]
        if gate == "earlier":
            j = 0 if o[0] == R["B"] else 2
            assert take[18][j] == u - 1
            assert send[18][j] == u
            assert send[52][1:4] == [u] * 3
            assert take[33][0] == u + 1 and send[33][0] == u + 2
            assert send[35][2] == u + 2
            assert forecast(o, n, k, late, gate, lag=1)[0] == words
            assert take[52][:2] == [u + 3, u + 3]
            assert bytes.fromhex(words["52"])[:6] == bytes([1, 2, 0, 1, 3, 4])
            assert edge[52, 4] == (33, 1) and edge[52, 5] == (35, 6)
            assert marks["79/52"][0] == 34
            assert edge[35, 5] == (52, 3) and edge[35, 4] == (18, 2 * j + 1)
            assert marks["52/35"][:2] == [36, 40] and take[35][2:4] == [u + 1] * 2
            other, _, _ = forecast(o, n, k, late, gate, lag=3)
            assert bytes.fromhex(other["52"])[:5] == bytes([1, 2, 0, 1, 4])
        else:
            assert take[52][:2] == [u - 1, u + 3]
            if gate == "before":
                assert take[35][2] == u - 3 and send[35][2] == u - 2
                assert forecast(o, n, k, late, gate, lag=3)[0] == words
                other, _, _ = forecast(o, n, k, late, gate, lag=1)
                assert bytes.fromhex(other["52"])[:2] == bytes([1, 2])
    assert counts["old"] == 84075 and counts["earlier"] == 9
    assert (
        sum(counts[g] for g in ("single", "divided", "before", "on", "split", "after"))
        == 141
    )
    assert counts["new"] == 10292 and counts["reports"] == 23046
    print(dict(counts))


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
