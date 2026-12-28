"""Read a remote source increment, then open all the bilateral records."""

from collections import Counter, defaultdict, deque
from itertools import product
from pathlib import Path
import gzip
import json
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent.parent))
from read import calibrate, read_meter, verify  # noqa: E402

W, CATCH, LEAD, FORK = 32674305, 33360900, 32676876, 32676889
A, B, C = 32676864, 32674310, 33360896
ANSWER = {A: 0, B: 1, C: 2}
LEADS = {
    32670746,
    32670751,
    32670748,
    32670739,
    32676884,
    32676891,
    32676874,
    32676879,
    32670726,
    32670725,
}
DONORS = (32670746, 32676884, 32670726)


def load(path):
    return json.loads(gzip.decompress(path.read_bytes()))


def report(stages, chart):
    """Only the local contact words of W, from opening onward."""
    doors, payers = chart[str(W)]
    book = b"".join(bytes.fromhex(stage.get(str(W), "")) for stage in stages)
    complete = tuple(-doors[k] if k < 3 else payers[k - 3] for k in book)
    return complete, tuple(v for v in complete if v > 0)


def local_reader(credits):
    # Only equality of incoming letters, invariant to receipt priority.
    one, two = credits[:2]
    assert one != two
    mode = "serial" if credits[3] == one or credits[4] not in (one, two) else "batch"
    if mode == "serial":
        return mode, {one: 1, two: 2}.get(credits[21], 0)
    return mode, None


def trace(stage, chart, stocks, hands):
    """Follow one cleared input by pairing its two local entries at each step."""
    (u,) = stage["grants"]
    assert stocks[u] == 1 and max(stocks.values()) == 1
    records = {int(v): deque(bytes.fromhex(s)) for v, s in stage["books"].items()}
    path = [u]
    while stocks[u]:
        k = records[u].popleft()
        assert 0 <= k < 3
        v = chart[str(u)][0][k]
        path.append(v)
        if v not in records:
            assert v // 2 % 257 == 139
            break
        slot = records[v].popleft()
        assert 3 <= slot < 6 and chart[str(v)][1][slot - 3] == u
        u = v
    assert not any(records.values())
    tickets, lost = verify(stage, chart, stocks, hands)
    assert sum(tickets.values()) == len(path) - 1 and lost <= 1
    return path, tickets


def assay(raw, chart, stocks, hands, offsets):
    stage = dict(grants=sorted(offsets), books=raw)
    assert all(stocks[s] == 1 for s in offsets)
    verify(stage, chart, stocks.copy(), hands.copy())
    return read_meter(stage, offsets)


def audit(case, original, d, chart, q, offsets, late, y, reports):
    assert case["prep"] == original["prep"]
    parked = Counter(case["parked"])
    assert parked + Counter([LEAD] * late) == Counter(original["parked"])
    hands = {}
    verify(case["prep"], chart, parked, hands)
    assert len(case["initial"]) == late
    initial = [case["prep"]["books"]]
    if late:
        hands[LEAD] = chart[str(LEAD)][0].index(FORK)
        start = case["initial"][0]
        initial.append(start["books"])
        early, _ = trace(start, chart, parked, hands)
        assert early[0] == FORK and early[-1] == CATCH and len(early) == 10
        assert str(LEAD) not in start["books"]
    assert parked[CATCH] == late and parked[LEAD] == 1 - late
    base = assay(case["blank"], chart, parked, hands, offsets)
    assert set(map(int, case["rows"])) == set(DONORS)
    row = case["rows"][str(d)]
    launch = row["launch"]
    history = initial + [launch["books"]]
    ordered, bunched = row["probes"], row["burst"]
    assert len(ordered) == 46
    readings = []
    for mode, seq in (("serial", ordered), ("batch", [bunched])):
        journal, credits = report(history + seq, chart)
        observed, answer = local_reader(credits)
        assert observed == mode and credits[:2] == (B, C)
        if mode == "serial":
            assert answer == ANSWER[credits[21]]
            readings.append(answer)
        reports.append((mode, d, journal, credits))
    path, _ = trace(launch, chart, parked, hands)
    assert path[0] == d and parked[CATCH] == parked[LEAD] == 1
    if late:
        assert len(path) == 5 and path[-1] == LEAD and str(CATCH) not in launch["books"]
        path += early
    prior = original["trials"][str(d)]["legs"]
    assert path == [d] + [leg[2] for leg in prior]
    reading = (assay(row["assay"], chart, parked, hands, offsets) - base) % 3
    assert readings == [reading] == [q.get(d, 0)] == [DONORS.index(d)]
    if not late:
        assert row["assay"] == original["trials"][str(d)]["meter"]
    stock, hand = parked.copy(), hands.copy()
    payments = Counter()
    paths = []
    for book in ordered:
        walk, tickets = trace(dict(grants=[CATCH], books=book), chart, stock, hand)
        paths.append(walk)
        payments.update(tickets)
    first = next(
        (i, u) for i, walk in enumerate(paths, 1) for u in walk[:-1] if u in LEADS
    )
    assert first == ((5 if y else 13), 32670725)
    burst, _ = verify(dict(grants=[CATCH] * 46, books=bunched), chart, parked, hands)
    assert burst == payments and parked == stock and hands == hand
    return paths


def check_limits(reports):
    assert len(reports) == 96
    serial = {c[:4] for m, d, j, c in reports if m == "serial"}
    batch = {c[:4] for m, d, j, c in reports if m == "batch"}
    assert serial & batch
    prefixes = defaultdict(set)
    complete = defaultdict(Counter)
    for mode, donor, journal, credits in reports:
        assert (len(credits) >= 25) == (donor == DONORS[2])
        assert 23 <= len(credits) <= 26
        complete[journal][donor] += 1
        if mode == "serial":
            prefixes[credits[:21]].add(donor)
    assert any(len(ds) > 1 for ds in prefixes.values())
    assert sum(max(counts.values()) for counts in complete.values()) == 88
    assert Counter((d, c[21]) for m, d, j, c in reports if m == "batch") == {
        (DONORS[0], A): 16,
        (DONORS[1], A): 16,
        (DONORS[2], A): 14,
        (DONORS[2], B): 2,
    }


def main():
    archive = load(HERE / "returns.json.gz")
    earlier = load(HERE.parent / "books.json.gz")
    q, offsets = calibrate(load(HERE.parent.parent / "books.json.gz"))
    reports = []
    assert len(archive["cases"]) == 16
    for p, x, y in product(range(2), repeat=3):
        chart = archive["rosters"][p]
        for u in chart.keys() & earlier["rosters"][p].keys():
            assert chart[u] == earlier["rosters"][p][u]
        original = earlier["cases"][f"{p}/1/{x}/{y}"]
        cases = [archive["cases"][f"{p}/{x}/{y}/{late}"] for late in (0, 1)]
        for d in DONORS:
            paths = [
                audit(case, original, d, chart, q, offsets, late, y, reports)
                for late, case in enumerate(cases)
            ]
            assert paths[0] == paths[1]
            for k in ("probes", "burst"):
                assert cases[0]["rows"][str(d)][k] == cases[1]["rows"][str(d)][k]
        for case in cases:
            # Identical actual local records even with the apparatus settings known.
            def full(d):
                row = case["rows"][str(d)]
                stages = [case["prep"], *case["initial"], row["launch"]]
                return [s["books"].get(str(W), "") for s in stages] + [
                    row["burst"][str(W)]
                ]

            assert (full(DONORS[0]) == full(DONORS[1])) == bool(y)
    check_limits(reports)
    print(
        "96 schedules recognized. All 48 serial answers match the source assay, including 24 late choices."
    )
    print(
        "All inquiry books agree across donor timing. Directed counts agree across schedules."
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
