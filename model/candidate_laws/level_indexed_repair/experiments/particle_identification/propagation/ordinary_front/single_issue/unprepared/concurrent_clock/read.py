"""Read bilateral payments, both source gates, and the receiver's own dates."""

from collections import defaultdict
from itertools import pairwise
from pathlib import Path
import gzip
import json

HERE = Path(__file__).resolve().parent


def load(path):
    return json.loads(gzip.decompress(path.read_bytes()))


def decode(row):
    books = {int(u): b for u, b in row["books"].items()}
    local, sent, received = {}, defaultdict(list), defaultdict(list)
    for u, b in books.items():
        credit, issue = b["credit"], b["issue"]
        events = []
        for byte in bytes.fromhex(b["words"]):
            op = byte & 7
            if op < 3:
                v = b["doors"][op]
                issue += 1
                sent[u, v].append(byte >> 3)
                events.append(("out", v, issue))
            else:
                assert op < 6
                v = b["priority"][op - 3]
                credit += 1
                received[v, u].append(byte >> 3)
                events.append(("in", v, credit))
        local[u] = events
    assert sent == received
    return local


def paying(local, u):
    return [v for kind, v, _ in local[u] if kind == "out"]


def arrivals(local, u):
    return [(v, c) for kind, v, c in local[u] if kind == "in"]


def closed_paths(row, local):
    # A vacant destination holds the first deposit. There is no onward payment
    # before the second arrives. Thus every post-gate word on both arms is predicted.
    science, ref = row["science"], row["reference"]
    assert not set(science[1:-1]).intersection(ref[1:-1])
    assert row["emptyReceiver"] and local[3432][0][0] == "in"
    paths = [science]
    if row["funded"]:
        paths.append(ref)
    expected = defaultdict(list)
    for path in paths:
        for u, v in pairwise(path):
            expected[u].append(("out", v))
            expected[v].append(("in", u))
            if v == row["hole"]:
                break
    for u, events in local.items():
        actual = [(kind, peer) for kind, peer, _ in events]
        if u == 3432:
            assert sorted(actual) == sorted(expected[u])
        else:
            assert actual == expected[u]


def run():
    data = load(HERE / "books.json.gz")
    original = load(HERE.parent / "seeds202.json.gz")["1480"]["lastWalk"]
    clocks = {key: decode(row) for key, row in data.items()}
    assert len(data) == 42
    pilot, science = 3251, 3249

    def inputs(key):
        return [u for u, _ in arrivals(clocks[key], 3432)]

    for arm, expected, reverse in (
        ("caught25", [pilot, science], [pilot, science]),
        ("bracket25", [pilot, science], [pilot, science]),
        ("bracket27", [science, pilot], [pilot, science]),
        ("bracket29", [science, pilot], [science, pilot]),
        ("joined", [science, pilot], [pilot, science]),
        ("2410", [science, pilot], [pilot, science]),
        ("2261", [science, pilot], [science, pilot]),
        ("2112", [science, pilot], [science, pilot]),
    ):
        assert (
            inputs(arm + "/both") == expected and inputs(arm + "/reversed") == reverse
        )
    for k, row in data.items():
        prefix = k.split("/")[0]
        path = row["science"]
        start = 349 - (len(path) - 1) if path[-1] == 3432 else 330
        window = original[start : start + len(path) - 1]
        books = row["books"]
        assert [books[str(u)]["address"] for u in path] == [t[0] for t in window] + [
            window[-1][1]
        ]
        assert not set(row["guideChanges"]).intersection(path)
        if prefix == "caught25":
            local = clocks[k]
            closed_paths(row, local)
            assert local[1687][0] == ("out", 1560, 787)
            if row["funded"]:
                assert local[1687][1] == ("out", 1558, 788)
            if k.endswith("/both") or k.endswith("/reversed"):
                assert ("out", 1711, 806) in local[1582]
                assert arrivals(local, 3432) == [(pilot, 1380), (science, 1381)]
                # Match every original issue and deposit of the long science flight
                # at its published local ordinal apart from the extra first arrival at 3432.
                for (u, v), ticket in zip(pairwise(path), window, strict=True):
                    assert ("out", v, ticket[4]) in local[u]
                    ordinal = ticket[5] + int(v == 3432)
                    assert ("in", u, ordinal) in local[v]
    for prefix in ("caught25", "bracket27", "bracket29", "joined"):
        assert inputs(prefix + "/stop-science") == [pilot]
        assert inputs(prefix + "/stop-reference") == [science]
        assert inputs(prefix + "/science") == [science]
    assert inputs("bracket25/stop-science") == inputs("bracket25/both")
    assert (
        data["bracket25/stop-science"]["books"]["3432"]["words"]
        == data["bracket25/both"]["books"]["3432"]["words"]
    )
    assert inputs("2112/science") == inputs("2112/both")
    assert inputs("2410/science") == inputs("2261/science") == [science]
    assert inputs("2410/reference") == inputs("2261/reference") == [pilot]
    for trial, channels in {
        "both": [1707, 1711],
        "reversed": [1711, 1707],
        "stop-science": [1707],
        "stop-reference": [1711],
        "science": [1711],
    }.items():
        local = clocks["merge/" + trial]
        assert [u for u, _ in arrivals(local, 1840)] == channels
        assert paying(local, 1459) == ([1582] if trial == "science" else [1582, 1578])
    print(
        "42 native continuations. 1687 issues 787 and 788; 3432 receives the pilot at 1380 and the natural arm at 1381."
    )
    print(
        "All 27 science payments verified through the emptied receiver; the 18-contact shortest segment ends there."
    )
    print(
        "Equal-arm order reverses with intake priority. With the resident present, the pilot can reproduce both receipts alone."
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions for the independent reader.")
    run()
