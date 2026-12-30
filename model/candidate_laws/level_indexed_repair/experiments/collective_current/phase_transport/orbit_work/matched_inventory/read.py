"""Verify matched real work, all enrolled tickets and the held independent reader."""

from collections import Counter
import gzip
import json
from pathlib import Path

HERE = Path(__file__).resolve().parent
PHASES = ("blank", "first", "opposite")
BUYERS = (65166, 65176, 65178, 65180)
WATCH, CLOCK = 65163, 65252


def groups(book, peers, pilot):
    """Keep a pilot group only once a following local issue closes it."""
    out = []
    batch = []
    for byte in book:
        w = byte % 8
        if w >= 3:
            batch.append(peers[1][w - 3])
        else:
            if pilot in batch:
                assert batch.count(pilot) == 1
                out.append(tuple(batch))
            batch = []
    return out


def edges(books, chart):
    paid, delivered = Counter(), Counter()
    for u, book in books.items():
        for byte in book:
            marks, w = divmod(byte, 8)
            assert w < 6
            if w < 3:
                paid[u, chart[u][0][w], marks] += 1
            else:
                delivered[chart[u][1][w - 3], u, marks] += 1
    return paid, delivered


def bytebooks(raw):
    return {int(u): bytes.fromhex(w) for u, w in raw.items()}


def price(u, trial, chart):
    books = bytebooks(trial["books"])
    paid, delivered = edges(books, chart)
    assert paid == delivered and sum(paid.values()) == 6
    assert all(h == u for h, v, k in paid)
    doors = [w % 8 for w in books[u]]
    assert doors == [(doors[0] + i) % 3 for i in range(6)]
    bids = trial["bids"]
    assert len(bids) == 6 and bids == sorted(bids)
    return sum(bids)


def check(label):
    data = json.loads(gzip.decompress((HERE / (label + ".json.gz")).read_bytes()))
    assert tuple(data["changed"]) == BUYERS and data["pilots"][str(WATCH)] == CLOCK
    probes = {int(k): u for k, u in data["pilots"].items()}
    chart = {int(u): x for u, x in data["chart"].items()}
    expected_net = None
    prefixes = {}
    for arm in PHASES:
        case = data["arms"][arm]
        net = Counter({int(u): n for u, n in case["grants"].items()})
        assert sum(net.values()) == 2 and all(n > 0 for n in net.values())
        route = []
        for a, b, w, k, outn, inn in case["early"]:
            u, v = int(a), int(b)
            assert (
                chart[u][0][w % 8] == v
                and chart[v][1][k % 8 - 3] == u
                and w // 8 == k // 8 == 0
            )
            assert w % 8 < 3 <= k % 8 < 6 and outn == inn == 1
            net[u] -= 1
            net[v] += 1
            route.append((u, v))
        assert (
            route
            == {
                "blank": [],
                "first": [(65178, 65183), (65183, 65180)],
                "opposite": [(65176, 65165), (65165, 65166)],
            }[arm]
        )
        if expected_net is None:
            expected_net = net
        assert net == expected_net == Counter({65166: 1, 65180: 1})
        assert [price(u, case["prices"][str(u)], chart) for u in BUYERS] == [3, 5, 4, 4]
        assert price(BUYERS[0], case["plus"], chart) == 2
        assert case["plus"]["books"] == case["prices"][str(BUYERS[0])]["books"]
        books = bytebooks(case["books"])
        at = case["at_receiver"]
        prefix = books[WATCH][: at["entries"]]
        k = 3 + chart[WATCH][1].index(CLOCK)
        assert sum(w % 8 == k for w in prefix) == 11 and prefix[-1] % 8 == k
        assert books[WATCH][len(prefix)] % 8 < 3
        net_work = sum(1 if w % 8 >= 3 else -1 for w in prefix)
        assert net_work == (3 if arm == "blank" else 2)
        late_price = price(WATCH, at["jobs"], chart)
        assert late_price == (3 if arm == "blank" else 4)
        assert price(WATCH, at["plus"], chart) == late_price - 1
        assert at["jobs"]["books"] == at["plus"]["books"]
        paid, received = edges(books, chart)
        for u in (*probes, *probes.values()):
            for v in chart[u][0]:
                for i, j in ((u, v), (v, u)):
                    assert {k: q for k, q in paid.items() if k[:2] == (i, j)} == {
                        k: q for k, q in received.items() if k[:2] == (i, j)
                    }
        traces = {u: groups(books[u], chart[u], v) for u, v in probes.items()}
        x = traces[WATCH]
        assert x[0] == ((CLOCK,) if arm == "blank" else (65178, CLOCK))
        assert (
            x[10]
            == {
                "blank": (65166, 65178, CLOCK),
                "first": (65166, CLOCK),
                "opposite": (65178, CLOCK),
            }[arm]
        )
        if arm != "blank":
            assert traces[65178][0] == (
                (65163, 65173) if arm == "first" else (65163, 65173, 65183)
            )
            assert tuple(65183 in g for g in traces[65180][:4]) == (
                (0, 0, 1, 1) if arm == "first" else (1, 0, 0, 0)
            )
        door = chart[CLOCK][0].index(WATCH)
        marks = [i for i, w in enumerate(books[CLOCK]) if w % 8 == door]
        prefixes[arm] = (books[CLOCK][: marks[10] + 1], books[WATCH])
    p, q = prefixes["first"], prefixes["opposite"]
    assert p[0] == q[0] and len(p[0]) == 66
    assert p[1][:63] == q[1][:63] and p[1][63] != q[1][63]
    print(
        label,
        "equal prices 3/5/4/4; 65163 reads 65166 versus 65178 at the eleventh independent mark.",
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    for exposure in ("narrow", "wide"):
        check(exposure)
