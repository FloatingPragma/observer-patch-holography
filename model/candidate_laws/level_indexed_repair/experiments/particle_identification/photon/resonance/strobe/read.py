"""Decode source and receiver receipts and test the strobe without the simulator."""

from collections import Counter
from fractions import Fraction
import gzip
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
if not __debug__:
    raise SystemExit("Enable assertions.")
CHART = run_path(str(HERE.parents[1] / "charged_target/read.py"))
SOURCE = CHART["load"](HERE.parents[1] / "angular_aperture/work/books.json.gz")
D, R, S, RM, SM, V, W = 160, 167, 417, 162, 422, 1601, 1606
books = json.loads(gzip.decompress((HERE / "books.json.gz").read_bytes()))
schedules = {
    "six": (6, 12, 18, 40),
    "thirteen": (13, 26, 39, 40),
    "irregular": (8, 12, 19, 40),
    "off": (),
}


def decode(case, site, stream):
    for word in bytes.fromhex(stream):
        op = word & 7
        assert op < 6
        if op < 3:
            yield site, CHART["neighbours"](site)[op], word >> 3
        else:
            yield CHART["inbound"](site)[op - 3], site, word >> 3


def events(case, u):
    return list(decode(case, u, case["books"].get(str(u), "")))


def check(key, case):
    seed, markers, t, shape = key.split("/")
    schedule = schedules[shape]
    t = int(t)
    if seed == "flight":
        assert case["capture"] == SOURCE["cases"]["flight/2/1/2/0"]["capture"]
    else:
        assert seed == "replacement"
        assert CHART["path_of"](case["capture"], S) == [S, D]
    sent, received = Counter(), Counter()
    for name, tape in case["books"].items():
        u = int(name)
        for event in decode(case, u, tape):
            (sent if u == event[0] else received)[event] += 1
    assert sent == received
    for u in (D, R, S, RM, SM, V, W):
        old = case["capture"].get(str(u), "")
        assert case["books"][str(u)].startswith(old)
        assert tuple(case["sides"][str(u)]) == CHART["neighbours"](u)
        assert tuple(case["priority"][str(u)]) == CHART["inbound"](u)
    for u, tag, count in ((R, RM, t), (S, SM, 1 + sum(n <= t for n in schedule))):
        ledger = events(case, u)
        positions = [j for j, (a, _, _) in enumerate(ledger) if a == tag]
        assert len(positions) == 1
        assert sum(b == D for _, b, _ in ledger[: positions[0]]) == count
    assert [int(x) for x in bytes.fromhex(case["capture"][str(D)])] == [4]
    target_book = events(case, D)
    credit, debit, stock, _ = case["terminal"][str(D)]
    prefix = target_book[: credit + debit]
    paid = [(u, mask) for u, v, mask in prefix if v == D]
    assert [u for u, _ in paid] == [S] + [
        u for n in range(1, 41) for u in ((R, S) if n in schedule else (R,))
    ]
    assert (
        len(paid) == 41 + len(schedule) and debit == 40 + len(schedule) and stock == 1
    )
    assert case["lastTargetReceipt"] == 3 + case["priority"][str(D)].index(paid[-1][0])
    # The first admitted labels at the target must be on distinct paid inputs.
    seen = 0
    first = None
    for tick, (_, mask) in enumerate(paid, 1):
        seen |= mask
        if seen == 3 and first is None:
            first = [D, tick]
    if markers == "both" and schedule:
        j, n = next((j, n) for j, n in enumerate(schedule, 1) if n > t)
        assert first == [D, 1 + n + j]
    else:
        assert first is None
    assert case["target"] == first == case["delivered"]
    assert case["ack"] == (2 if first else 0)
    assert case["terminal"][str(W)][:2] == [0, 0]
    assert case["front"] == [case["terminal"][str(V)][0] + i for i in (0, 1)]
    assert [(u, v) for u, v, _ in events(case, W)] == [(V, W), (W, V), (V, W)]
    assert case["receiver"] == case["books"][str(W)]
    assert (
        case["relay"] == case["books"][str(V)]
        and case["targetBook"] == case["books"][str(D)]
    )
    if first:
        assert [mask for _, _, mask in events(case, W)] == [7, 7, 7]
    return None if first is None else first[1]


assert len(books) == 138
dates = {k: check(k, v) for k, v in books.items()}


def scan(shape):
    return [dates[f"flight/both/{t}/{shape}"] for t in range(40)]


for shape, truth in schedules.items():
    if shape == "off":
        continue
    dates_by_offset = scan(shape)
    reconstructed = [
        t for t in range(1, 40) if dates_by_offset[t] != dates_by_offset[t - 1]
    ]
    assert reconstructed == list(truth[:-1])
    reached = sorted(set(dates_by_offset))
    assert [date - 1 - j for j, date in enumerate(reached, 1)] == list(truth)
    print(
        shape,
        "fired at pilot slots",
        truth,
        "; recovered from the delivered dates",
        reached,
    )
for key, case in books.items():
    if key.startswith("replacement/"):
        original = books[key.replace("replacement/", "flight/")]
        for k in (
            "target",
            "delivered",
            "ack",
            "terminal",
            "receiver",
            "relay",
            "targetBook",
            "front",
            "lastTargetReceipt",
        ):
            assert case[k] == original[k]
fast, slow = scan("six"), scan("thirteen")
ties = [i for i in range(40) if fast[i] == slow[i]]
assert ties == [6, 7, 8, 9, 10, 11, 39]
assert Fraction(sum((Counter(fast) | Counter(slow)).values()), 80) == Fraction(73, 80)
for t in range(40):
    a, b = (books[f"flight/both/{t}/{s}"] for s in ("six", "thirteen"))
    for k in ("terminal", "receiver", "front", "lastTargetReceipt"):
        assert a[k] == b[k]
assert all(books[f"flight/both/{t}/six"]["receiver"] == "3b3a3b" for t in range(40))
print(
    "138 exposures; agreed post-drive receipt words; independent uniform hidden-offset/hidden-source success 73/80."
)
