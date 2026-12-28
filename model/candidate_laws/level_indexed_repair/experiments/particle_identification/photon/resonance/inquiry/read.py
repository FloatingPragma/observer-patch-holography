"""Read post-capture issues and credit order from unmarked native receipts."""

from collections import Counter
import gzip
import json
from pathlib import Path

HERE = Path(__file__).resolve().parent
D = 160


def load(path):
    with gzip.open(path, "rt") as stream:
        return json.load(stream)


def book(entries, rosters):
    issued, received = Counter(), Counter()
    for key, data in entries.items():
        u = int(key)
        peers = rosters[key]
        slots = sorted(v for v in peers if v // 2 % 257 != 139)
        for w in bytes.fromhex(data):
            assert w < 6
            if w < 3:
                issued[u, peers[w]] += 1
            else:
                received[slots[w - 3], u] += 1
    assert (
        Counter({e: n for e, n in issued.items() if e[1] // 2 % 257 != 139}) == received
    )
    return issued


def prefix(earlier, later):
    assert all(later[u].startswith(raw) for u, raw in earlier.items())


def follow(issued, source):
    track = [source]
    while track[-1] != D:
        matches = [(v, n) for (u, v), n in issued.items() if u == track[-1]]
        ((peer, amount),) = matches
        assert amount == 1 and peer not in track
        track.append(peer)
    assert len(track) == issued.total() + 1
    return track


def score():
    archive = load(HERE / "books.json.gz")
    shots, r = archive["cases"], archive["rosters"]
    past = load(HERE.parent / "books.json.gz")["cases"]
    srcs = {"flight": 1940, "replacement": 417, "320": 320, "1984": 1984}
    payers = sorted(r["160"])
    order, steps, captures = {}, {}, {}
    for key, row in shots.items():
        which, raw_budget = key.split("/")
        k = int(raw_budget)
        source = srcs[which]
        readings = {cut: book(entries, r) for cut, entries in row.items()}
        paid = readings["capture"]
        trajectory = follow(paid, source)
        captures[which] = paid
        assert trajectory[-2:] == [417, 160] and row["capture"]["160"] == "04"
        if which in ("flight", "replacement"):
            assert row["capture"] == past[which + "/0"]["capture"]
        # Initial extra unit at source and captured-flow balances establish the
        # same final occupation of every station in all four source preparations.
        balance = Counter({source: 1})
        for (u, v), n in paid.items():
            balance[u] -= n
            balance[v] += n
        assert {u: v for u, v in balance.items() if v} == {160: 1}
        prefix(row["capture"], row["end"])
        local = bytes.fromhex(row["end"]["160"])
        order[key] = tuple(payers[w - 3] for w in local if w >= 3)
        if k == 5:
            cuts = ("capture", "firstTwo", "firstThree", "thirdReceipt", "end")
            for a, b in zip(cuts, cuts[1:]):
                prefix(row[a], row[b])
            # A native intake can write several receipts in the same half. Here
            # the first cut reaching three has exactly three recorded credits.
            raw = bytes.fromhex(row["thirdReceipt"]["160"])
            assert tuple(payers[w - 3] for w in raw if w >= 3) == order[key][:3]
            steps[which] = [readings[cut] - paid for cut in ("firstTwo", "firstThree")]
    assert len(shots) == 14
    for n in range(5):
        a, b = [order[f"{source}/{n}"] for source in ("flight", "replacement")]
        assert all(x == y for x, y in zip(a, b))
        tapes = [
            shots[f"{source}/{n}"]["end"]["160"] for source in ("flight", "replacement")
        ]
        assert (tapes[0] == tapes[1]) == (n in (0, 1, 4))
    assert [len(order[f"{s}/2"]) for s in ("flight", "replacement")] == [2, 7]
    assert {s: order[f"{s}/5"][:3] for s in srcs} == {
        "flight": (417, 1601, 167),
        "replacement": (417, 1601, 417),
        "320": (417, 1601, 167),
        "1984": (417, 1601, 1601),
    }
    assert shots["flight/5"]["end"]["160"] == shots["320/5"]["end"]["160"]
    assert captures["320"] - captures["replacement"] == {(320, 417): 1}
    assert not (captures["replacement"] - captures["320"])
    for s in srcs:
        assert steps[s][0] == steps["replacement"][0]
    f, replacement, close = (steps[s][1] for s in ("flight", "replacement", "320"))
    assert f - replacement == {(320, 1825): 1, (1984, 1601): 1}
    assert replacement - f == {(320, 417): 1, (1984, 1825): 1}
    assert close - replacement == {(320, 1825): 1} and replacement - close == {
        (320, 417): 1
    }
    print(
        "Smallest batch with different terminal books: 2; with different payers at a common credit: 5."
    )
    print(
        "Credit 3 at 160: flight 167; replacement 417; two-link suffix 167; four-link suffix 1601."
    )
    print(
        "Two-link suffix reproduces the entire local book of the sixteen-payment flight."
    )


if __name__ == "__main__":
    score()
