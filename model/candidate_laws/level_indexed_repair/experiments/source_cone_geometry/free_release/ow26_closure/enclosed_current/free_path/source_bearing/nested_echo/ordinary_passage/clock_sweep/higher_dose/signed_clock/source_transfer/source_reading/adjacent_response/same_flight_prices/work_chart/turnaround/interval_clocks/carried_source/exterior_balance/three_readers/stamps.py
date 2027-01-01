"""Rebuild carried maxima from signed local books. No simulator, scheduler or timing fit."""
from collections import Counter, defaultdict, deque
from pathlib import Path
from runpy import run_path
import json

HERE = Path(__file__).resolve().parent
BASE = run_path(str(HERE/"check.py"))
BANK, SOURCE = BASE["BANK"], BASE["SOURCE"]
archived = BASE["METER"]["archived"]
READERS = (14, 31, 46)
BUYERS = (7, 52)


def opening(snapshot, roster, sink):
    """Pair by contact ordinal. Block each reader until its next payer has issued."""
    queues = defaultdict(deque)
    books = {}
    for key, (near, priority, word) in snapshot.items():
        h = int(key)
        if h in roster:
            assert list(roster[h][0]) == near and list(roster[h][1]) == priority
        books[h] = deque(bytes.fromhex(word))
    # At each home the reporter's own entry is its own receipt count.
    marks = defaultdict(Counter)
    while any(books.values()):
        progressed = False
        for h, book in books.items():
            near, priority, _ = snapshot[str(h)]
            while book:
                op = book[0] & 7
                assert op < 6
                if op < 3:
                    v = near[op]
                    if v != sink:
                        queues[h, v].append(marks[h].copy())
                else:
                    v = priority[op-3]
                    if not queues[v, h]:
                        break
                    deliver(marks, h, queues[v, h].popleft())
                book.popleft()
                progressed = True
        assert progressed
    assert not any(queues.values())
    return marks


def deliver(marks, h, payload):
    current = marks[h]
    assert payload[h] <= current[h]
    for u, value in payload.items():
        if current[u] < value:
            current[u] = value
    current[h] += 1


def replay(start, path, item):
    """Retain every hypothetical column. Match both native columns and own credits."""
    marks = defaultdict(Counter, {h: row.copy() for h, row in start.items()})

    def local(h):
        return [marks[h][h], marks[h][0], marks[h][5]]

    launch = {str(u): local(u) for u in (0, 5, *READERS)}
    assert item["second"] == 5 and launch == item["launch"]
    rows = {str(h): [] for h in READERS}
    seen = {h: [] for h in READERS}
    for j, (u, v) in enumerate(zip(path, path[1:]), 1):
        assert u != v
        deliver(marks, v, marks[u])
        if v in READERS:
            rows[str(v)].append([u, local(u), local(v)])
            seen[v].append((j, marks[v].copy()))
    assert rows == item["receipts"]
    return seen


def result(seen):
    a, b = seen[14], seen[46]
    if len(b) < 3:
        return "14 alone" if len(a) >= 4 else "neither"
    if len(a) < 4:
        return "46 alone"
    return "46 first" if b[2][0] < a[3][0] else "14 first"


def before(seen):
    # Compare receipt k only if it precedes both targets in both continuations.
    end = min(seen[14][3][0], seen[46][2][0])
    return {h: [marks for j, marks in rows if j < end] for h, rows in seen.items()}


def differences(pair, common):
    left, right = (before(pair[u]) for u in BUYERS)
    assert [min(len(left[h]), len(right[h])) for h in READERS] == [3, 3, 1]
    return {(h, k, v) for h in READERS
            for k, (a, b) in enumerate(zip(left[h], right[h]), 1)
            for v in common if a[v] != b[v]}


def audit():
    _, reference = BASE["measured"]()
    left, right = (reference[str(u)]["books"] for u in BUYERS)
    common = {int(h) for h in left if left[h] == right.get(h)} - set(BUYERS)
    assert len(common) == 64
    actual = archived(BANK/"books.json.gz")
    prior = archived(BANK.parent/"books.json.gz")
    _, _, roster, sink, _ = SOURCE["F"]["F"]["PRIOR"]["input_opening"]()
    for extra in (prior["enrolled"], actual["roster"]):
        SOURCE["R"]["register"](roster, extra)
    past = archived(HERE/"past.json.gz")
    reports = json.loads((HERE/"stamps.json").read_text())
    assert len(past) == 10 and len(reports) == 20
    for label, arms in actual["cuts"].items():
        for arm, trial in arms.items():
            tag = f"{label}/{arm}"
            start = opening(past[tag], roster, sink)
            pair = {}
            for buyer in BUYERS:
                probe = trial["probes"][str(buyer)]
                path, _ = SOURCE["ROUTE"](buyer, probe["books"], roster, sink)
                assert len(past[tag][str(buyer)][2])//2 == probe["purchase"][1]
                item = reports[f"{tag}/{buyer}"]
                pair[buyer] = replay(start, path, item)
            if all(len(x[46]) >= 3 for x in pair.values()):
                delta = differences(pair, common)
                assert delta == {(14, 1, 3), (14, 1, 10)}
                assert [[(r[3], r[10]) for _, r in case[14][:2]] for case in pair.values()] == [
                    [(101, 90), (101, 90)], [(98, 89), (101, 90)]]
            if tag == "at25/parked":
                for h in READERS:
                    assert past[tag][str(h)] == past["at25/original"][str(h)]
                    for u in BUYERS:
                        a, b = (reports[f"at25/{x}/{u}"] for x in ("original", "parked"))
                        assert a["launch"] == b["launch"]
                        rows = b["receipts"][str(h)]
                        assert a["receipts"][str(h)][:len(rows)] == rows
                        original = actual["cuts"][label]["original"]["probes"][str(u)]
                        word = trial["probes"][str(u)]["books"][str(h)]
                        assert original["books"][str(h)].startswith(word)
            yield label, arm, trial, start, pair


def prediction(mark0, withdrawn):
    assert mark0 in (156, 157)
    if withdrawn:
        return "neither" if mark0 == 157 else "14 alone"
    return "46 first" if mark0 == 157 else "14 first"


def price(trial):
    meter = trial["meters"][2]
    word = bytes.fromhex(meter["books"][str(meter["feeder"])])
    i, = (j for j, op in enumerate(word) if (op & 7) >= 3)
    assert i % 3 == 0
    return i//3


def check():
    scores, counts = Counter(), Counter()
    cuts = {}
    for label, arm, trial, start, pair in audit():
        if label == "at25":
            cuts[arm] = (start, pair)
        mobile = label != "rest" and arm == "parked"
        for buyer, seen in pair.items():
            a, b = seen[14][:2]
            c, d = seen[31][0], seen[46][0]
            assert a[0] < b[0] < c[0] < d[0]
            assert all(j > d[0] for h, k in ((14, 4), (46, 3)) for j, _ in seen[h][k-1:k])
            assert b[1][0] == c[1][0] == d[1][0]
            assert b[1][0] - a[1][0] == (0 if buyer == 7 else 2)
            for h in READERS:
                r = seen[h][0][1]
                assert start[h][0] == 153
                expected = 157 if buyer == 7 else (154 if h == 14 else 156)
                assert r[0] == expected
                forecast = r[0] == start[0][0]+1
                group = label if mobile else "paired"
                scores[group, forecast == (buyer == 7)] += 1
                tie = r[5] == pair[52 if buyer == 7 else 7][h][0][1][5]
                assert tie == (group != "first12" or h != 14)
            answer = result(seen)
            if arm != "reference-control":
                withdrawn = trial["meters"][2]["target"] in (12, 25) and price(trial) == 3
                assert prediction(c[1][0], withdrawn) == answer
                counts[answer] += 1
            else:
                assert prediction(c[1][0], False) == answer
            if label == "at25":
                assert b[1][25] == c[1][25] == d[1][25] == 111 + price(trial)
                assert (a[1][14], b[1][14], c[1][31], d[1][46]) == (158, 159, 105, 90)
    assert scores == {("paired", True): 48, ("at25", True): 6,
                      ("first12", True): 2, ("first12", False): 4}
    assert counts == {"46 first": 7, "14 first": 7, "14 alone": 2, "neither": 2}
    for buyer in BUYERS:
        for h in READERS:
            (s, x), (t, y) = cuts["original"], cuts["parked"]
            assert s[h] == t[h]
            for k, ((_, a), (_, b)) in enumerate(zip(x[buyer][h], y[buyer][h]), 1):
                diff = {u for u in a.keys() | b.keys() if a[u] != b[u]}
                assert diff == (set() if (h, k) == (14, 1) else {25})
    print("First marks match 48/48 paired forecasts. Mobile withdrawals give 6/6 and 2/6.")
    print("Price plus mark separates all four outcomes on 18 metered probes.")
    print("Only 3 and 10 among 64 common reporters distinguish buyers before the reversal.")
    print("At 31 only 25 distinguishes the at25 withdrawal on receipt one at fixed buyer.")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
