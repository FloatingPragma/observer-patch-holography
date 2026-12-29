"""Test opposed causal nesting and the origin-labelled forward prediction."""

from itertools import pairwise
from pathlib import Path
from runpy import run_path
import gzip
import json

HERE = Path(__file__).resolve().parent
OLD = run_path(str(HERE.parent / "read.py"))


def load(path):
    return json.loads(gzip.decompress(path.read_bytes()))


def route(home, shot, chart):
    tickets = OLD["flight"](home, shot, chart, [])
    assert all(t[1] == q[0] for t, q in pairwise(tickets))
    return [home, *(v for _, v, _ in tickets)]


def main():
    data = load(HERE / "books.json.gz")
    old = load(HERE.parent / "books.json.gz")
    trial = old["rows"]["B3"]["trials"]["None"]["probes"]["20"]["signal"]
    previous = route(20, trial, old["roster"])
    i = previous.index(0)
    circle = previous[i : i + 10]
    assert len(set(circle)) == 10 and previous[i + 10] == 0
    assert previous[i : i + 21] == [*circle, 0, *circle[:0:-1], 0]
    chart = data["roster"]
    homes = data["homes"]
    sources = sorted(set(data["sources"]) - {0, 1})
    labels = {1 << n: h for n, h in enumerate(sources)}
    reference = {}
    for arm, row in data["rows"].items():
        opening = OLD["prices"](row["prices"], homes, chart)
        assert opening == {"B3": (1, 2), "C3": (2, 1), "blank": (2, 2)}[arm]
        books = {}
        outer = {}
        for s, shot in row["shots"].items():
            h = int(s)
            payment = route(h, shot["signal"], chart)
            j = circle.index(h)
            circuit = circle[j:] + circle[:j]
            expected = [*circuit, h, *circuit[:0:-1], h]
            assert payment[:21] == expected and set(homes).isdisjoint(expected)
            starts = tuple(shot["opening"][str(station)] for station in circle)
            assert reference.setdefault(h, starts) == starts
            if arm == "B3":
                assert OLD["prices"](shot["after"], homes, chart) == opening
            if h not in sources:
                continue

            windows = []
            predictions = []
            for station in (0, 1):
                journal = shot["passive"][str(station)]
                assert books.setdefault(station, journal) == journal
                arrivals = [e for e in journal if e["kind"] == "credit"]
                assert [e["kind"] for e in journal] == [
                    "opening",
                    "credit",
                    "debit",
                    "credit",
                ]
                assert [e["clock"]["credit"] for e in journal] == [0, 1, 1, 2]
                assert all(e["packetLabels"] == 0 for e in journal[1:])
                bare = bytes(
                    op % 8
                    for op in bytes.fromhex(shot["signal"]["words"][str(station)])[:3]
                )
                assert bare.hex() == "040205"
                if station == 0:
                    assert [e["latestForeignCredit"] for e in arrivals] == [0, 0]
                assert len(arrivals) == 2 and journal[-1] == arrivals[-1]
                assert shot["opening"][str(station)] == 0
                positions = [k for k in range(1, 21) if payment[k] == station]
                assert len(positions) == 2
                windows.append(tuple(positions))
                for event, k in zip(arrivals, positions, strict=True):
                    assert event["peer"] == [
                        str(payment[k - 1] // 2),
                        payment[k - 1] % 2,
                    ]
                tagged = bytes.fromhex(shot["identified"][str(station)])
                first = next(w for w in tagged if w % 8 >= 3)
                announced = labels[first >> 3]
                assert announced == h
                k = (circle.index(station) - circle.index(announced)) % 10
                predictions.append((k, 20 - k))
            assert windows == predictions
            (a, b), (c, d) = windows
            assert (a < c < d < b) or (c < a < b < d)
            outer[h] = int(c < a)
            assert route(h, dict(words=shot["identified"], loss=0), chart) == payment
            print(
                arm,
                str(h)[-8:],
                "receipts 1–2 at 0 then 1:",
                windows,
                "enclosing interval at",
                outer[h],
            )
        assert set(outer.values()) == {0, 1} and len(outer) == 4
    print(
        "All 18 reciprocal circuits contain the same ten links in both directions. "
        "Identical unlabelled local books at 0 and 1 force incompatible duration assignments. "
        "The first marked receipts predict all twelve neighbour-launch orderings."
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
