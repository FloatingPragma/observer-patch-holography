"""Replay the three-region order test with two separate intermediate records.

The middle outcomes are marginalized in the readout. There is no extra physical
operation joining them. The spacetime charts are fits to the signed histories.
"""

from gzip import decompress
from hashlib import sha256
from itertools import product
import json
from pathlib import Path
from runpy import run_path

FIELD = Path(__file__).resolve().parents[2] / "experiments" / "four_body_field"
CONTROL = FIELD / "contact_deadline"
READER = run_path(str(CONTROL / "read.py"))
ORDER = run_path(str(FIELD / "hidden_paths.py"))
METRIC = run_path(str(FIELD / "metric.py"))
ARMS = ("withheld", "armed")

# Each event is (station, absolute journal entry, lifetime credit).
# Tickets give (payer, side, directed ordinal).
CASES = {
    1879: dict(
        source=((10, 232, 115), (10, 232, 115), (10, 233, 115)),
        left=(15, 218, 108),
        right=((4, 234, 116), (4, 235, 116)),
        target=(9, 220, 109),
        first=(9, 224, 111),
        tickets=((10, 0, 40), (4, 2, 40), (6, 0, 40)),
        counts=(57, 18, 57),
    ),
    1901: dict(
        source=((1, 253, 124), (1, 254, 125), (1, 256, 125)),
        left=(2, 246, 122),
        right=((15, 224, 111), (15, 225, 111)),
        target=(12, 232, 115),
        first=(12, 234, 116),
        tickets=((1, 0, 44), (15, 0, 38), (23, 2, 33)),
        counts=(30, 27, 15),
    ),
}


def archive(path, digest):
    data = path.read_bytes()
    assert sha256(data).hexdigest() == digest
    return json.loads(decompress(data))


def check(book, trial, chart):
    seed = book["seed"]
    case = CASES[seed]
    assert trial["seed"] == chart["seed"] == seed
    assert book["plan"] == chart["plan"] == [1, 1, 1]
    parents, tickets, credits, _ = ORDER["endpoints"](book)
    past = ORDER["past_sets"](parents)
    pts = {
        tuple(t): p
        for t, p in zip(chart["events"], chart["integerCoordinates"], strict=True)
    }
    xy = {}
    receipts = set()
    for ticket, ends in tickets.items():
        for role, (event, _) in ends.items():
            if role == "receipt":
                receipts.add(event)
            xy[event] = pts[(*ticket, int(role == "receipt"))]
    assert xy.keys() == parents.keys()

    # The switch changes only the reserved bit. Replay the complete bilateral
    # matching on both switched books, then transfer the chart by event key.
    words = {}
    for name in ARMS:
        run = trial["arms"][name]
        paid = run["paidWords"]
        books = {u: dict(b, words=paid[u]) for u, b in book["books"].items()}
        par, _, cr, _ = ORDER["endpoints"](dict(book, books=books))
        assert par == parents and cr == credits
        for u, b in books.items():
            start = b["credit"] + b["debit"]
            for i, byte in enumerate(bytes.fromhex(b["words"]), start + 1):
                words[name, (int(u), i)] = byte

    def pair(e):
        return tuple(words[name, e] for name in ARMS)

    def read(row):
        u, i, credit = row
        assert credits[u, i] == credit
        return u, i

    def precedes(a, b):
        return a in past[b]

    def separate(a, b):
        return a != b and not precedes(a, b) and not precedes(b, a)

    def check_cross(xs, ys):
        for a, b in product(xs, ys):
            assert separate(a, b)
            assert METRIC["interval"](xy[a], xy[b]) < 0

    start, callback, send = map(read, case["source"])
    left = read(case["left"])
    right, pay = map(read, case["right"])
    target, first = read(case["target"]), read(case["first"])
    a, b, c = (tickets[t] for t in case["tickets"])
    assert (a["issue"][0], a["receipt"][0]) == (send, left)
    assert (b["issue"][0], b["receipt"][0]) == (pay, target)
    assert c["receipt"][0] == first
    assert {start, callback, left, right, target, first} <= receipts
    assert send in parents[left] and parents[pay] == {right} and pay in parents[target]
    assert precedes(left, first) and precedes(target, first)
    assert start[0] == callback[0] == send[0] and start[1] <= callback[1] < send[1]
    source = [(start[0], i) for i in range(start[1], send[1] + 1)]
    check_cross(source + [left], [right, pay, target])
    assert pair(send) == (120, 248) and pair(left) == (123, 251)
    assert pair(right) == ((125, 125) if seed == 1879 else (123, 123))
    assert pair(pay) == ((122, 122) if seed == 1879 else (120, 120))
    assert pair(target) == ((123, 123) if seed == 1879 else (124, 124))
    assert pair(first) == ((124, 252) if seed == 1879 else (125, 253))

    # Only the receiver's journal is kept. The two deterministic arms are
    # compared on every record through the last unchanged entry, without
    # conditioning on either intermediate outcome.
    for name in ARMS:
        actual = trial["arms"][name]["activation"]
        assert actual == dict(
            selectedEntry=start[1],
            callbackAfterEntry=callback[1],
            callbackCredit=credits[callback],
        )
    off, on = (trial["arms"][name]["destinationJournal"] for name in ARMS)
    assert off[: first[1]] == on[: first[1]] and first[1] > target[1]
    for event in (target, first):
        for journal, raw in zip((off, on), pair(event), strict=True):
            entry = journal[event[1]]
            assert entry["clock"]["credit"] == credits[event]
            assert entry["packetLabels"] == raw >> 3
    assert off[first[1]] != on[first[1]]

    # The shifted cuts below are local detector calibrations. We do not
    # transplant the fitted spacelike comparisons to those other events.
    credit = credits[target]
    future = credits[first] - credit
    assert future == (2 if seed == 1879 else 1)

    def windows(journal):
        marks = {
            e["clock"]["credit"]: int(bool(e["packetLabels"] & READER["BIT"]))
            for e in journal
            if e["kind"] == "credit"
        }
        return {
            c: tuple(marks[c + j] for j in range(3))
            for c in range(credit - 1, credits[first] + 1)
        }

    armed = windows(on)
    assert set(windows(off).values()) == {(0, 0, 0)}
    assert armed[credit] == ((0, 0, 1) if seed == 1879 else (0, 1, 1))
    assert armed[credits[first] - 2] == (0, 0, 1)
    assert armed[credits[first] - 1] == (0, 1, 1)
    assert armed[credits[first]] == (1, 1, 1)
    for c, row in armed.items():
        assert row == tuple(int(c + j >= credits[first]) for j in range(3))
    print(seed, "three successive local marks by starting credit", armed)

    # Keep the source callback and the receiver's early record fixed. Enumerate
    # ordered pairs of intermediate receipts on four distinct stations. This
    # counts placements on one history. Each seed provides one switch comparison.
    splits = []
    for lobe, other in product(receipts, repeat=2):
        if len({start[0], target[0], lobe[0], other[0]}) != 4:
            continue
        if not (precedes(callback, lobe) and precedes(other, target)):
            continue
        if not all(
            separate(x, y) for x, y in product((start, callback, lobe), (other, target))
        ):
            continue
        check_cross([start, callback, lobe], [other, target])
        assert pair(lobe)[1] - pair(lobe)[0] == 128
        assert pair(other)[0] == pair(other)[1]
        splits.append((lobe, other))
    assert (left, right) in splits
    counts = (
        len(splits),
        len({(x[0], y[0]) for x, y in splits}),
        sum(precedes(x, first) for x, _ in splits),
    )
    assert counts == case["counts"]
    print(
        seed,
        "sender-side receipt",
        case["left"],
        "bytes",
        pair(left),
        "receiver-side receipt",
        case["right"][0],
    )
    print(
        "  receiver",
        case["target"],
        "identical through entry",
        first[1] - 1,
        "first change",
        case["first"],
        "bytes",
        pair(first),
    )
    print(
        "  splits",
        counts[0],
        "station pairs",
        counts[1],
        "sender-side receipt precedes change",
        counts[2],
    )
    return METRIC["check"](book, chart)


def main():
    evidence = json.loads((CONTROL / "readings.json").read_text())
    metric = json.loads((FIELD / "triple-metric-summary.json").read_text())
    assert json.loads(json.dumps(READER["check"]())) == evidence
    assert evidence["originalSHA256"] == metric["booksSHA256"]
    books = archive(FIELD / "triple-records.json.gz", metric["booksSHA256"])
    trials = archive(CONTROL / "books.json.gz", evidence["switchArchiveSHA256"])
    charts = archive(FIELD / "triple-charts.json.gz", metric["chartsSHA256"])
    assert [b["seed"] for b in books] == sorted(CASES)
    summaries = [check(b, t, c) for b, t, c in zip(books, trials, charts, strict=True)]
    assert summaries == metric["arms"]


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
