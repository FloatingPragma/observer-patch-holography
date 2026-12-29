"""Decode both ends of all tickets, the held source dates and the source-order control."""

from collections import Counter
import gzip
import json
from pathlib import Path

HERE = Path(__file__).resolve().parent
PI = HERE.parents[2]


def load(path):
    with gzip.open(path, "rt") as stream:
        return json.load(stream)


def main():
    d = load(HERE / "books.json.gz")
    old = load(
        PI
        / "propagation/ordinary_front/single_issue/unprepared/concurrent_clock/spatial_response/books.json.gz"
    )
    src, dst = d["source"], d["target"]
    a, b = d["donors"]
    dummy, closer = d["dummy"], d["closer"]
    names, near, priority = d["names"], d["near"], d["priority"]
    assert (src, dst, a, b, dummy, closer) == (1459, 3432, 1578, 1340, 50, 3621)
    assert (
        d["sourceCredit"] == 1016
        and d["targetCredit"] == 1379
        and d["initialReport"] == 1009
    )
    old_route = [old["opening"], *old["route"]]

    def check(t):
        u, v, w, r, di, c = t
        assert 0 <= w % 8 < 3 and 3 <= r % 8 <= 5
        assert near[str(u)][w % 8] == v and priority[str(v)][r % 8 - 3] == u
        assert w // 8 == r // 8 == 31 and di > 0 and c > 0

    def prep(tickets, order):
        assert len(tickets) == 3 * len(order)
        for j, u in enumerate(order):
            batch = tickets[3 * j : 3 * j + 3]
            for t in batch:
                check(t)
            assert all(t[0] == u for t in batch)
            assert set(t[1] for t in batch) == set(near[str(u)])
            assert [t[4] - batch[0][4] for t in batch] == [0, 1, 2]
            assert set(t[1] for t in batch).isdisjoint(d["route"][1:])
        return [t for t in tickets if t[1] == src]

    def endpoint(row, live, date):
        flight = row["flight"]
        for t in flight:
            check(t)
        if live:
            assert len(flight) == len(old_route) == 19
            assert [
                [names[str(t[0])], names[str(t[1])], *t[2:]] for t in flight
            ] == old_route
            assert row["credit"] == 1380 and row["report"] == date
            check(row["onward"])
            assert row["onward"] == [3432, 3249, 250, 253, 1383, 1405]
        else:
            assert not flight and row["credit"] == 1379 and row["report"] == 1009
            assert "onward" not in row
        for t in row["closing"]:
            check(t)
        assert all(t[0] == closer for t in row["closing"])
        assert len(set(t[1] for t in row["closing"])) == 3
        (close,) = [t for t in row["closing"] if t[1] == dst]
        assert close[-1] == row["credit"] + 1 and row["closeReport"] == row["report"]

    anchor = d["trials"]["0/0"]["live"]["report"]
    assert set(d["trials"]) == {f"{m}/{r}" for m in range(4) for r in range(2)}
    hits = []
    for m in range(4):
        paired = []
        for r in range(2):
            arm = d["trials"][f"{m}/{r}"]
            local = prep(
                arm["prep"], ([b, a] if r else [a, b]) + [a] * m + [dummy] * (3 - m)
            )
            words = bytes.fromhex(arm["sourcePrefix"])
            assert [t[3] for t in local] == list(words)
            assert [t[-1] for t in local] == list(range(1017, 1019 + m))
            assert arm["date"] == 1018 + m and arm["live"]["finalSource"] == arm["date"]
            for kind in ("live", "dark"):
                endpoint(arm[kind], kind == "live", arm["date"])
            assert not arm["live"]["later"] and not arm["dark"]["later"]
            hits.append(arm["live"]["report"] - anchor == m)
            paired.append(arm)
        assert paired[0]["sourcePrefix"] != paired[1]["sourcePrefix"]
        assert Counter(
            map(tuple, [(t[0], t[1]) for t in paired[0]["prep"]])
        ) == Counter((t[0], t[1]) for t in paired[1]["prep"])
        assert (
            paired[0]["live"] == paired[1]["live"]
            and paired[0]["dark"] == paired[1]["dark"]
        )
        held = d["delayed"][str(m)]
        first = prep(held["prep"], [a, b] + [a] * m)
        later = prep(held["live"]["later"], [a] * (3 - m))
        assert [t[-1] for t in first + later] == list(range(1017, 1022))
        assert held["date"] == first[-1][-1] and held["live"]["finalSource"] == 1021
        endpoint(held["live"], True, held["date"])
        hits.append(held["live"]["report"] - anchor == m)
    assert len(hits) == 12 and all(hits)
    print(
        "12/12 clock symbols, including the four held delayed writes; 8/8 parked closes report 1009."
    )
    print(
        "Both source orders are distinguishable at 1459 and identical at 3432 at each emitted date."
    )


if __name__ == "__main__":
    assert __debug__
    main()
