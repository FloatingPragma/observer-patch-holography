"""Reconstruct the suppressed six books' counts using external receipts."""

from collections import Counter
from pathlib import Path
import runpy

HERE = Path(__file__).resolve().parent
F = runpy.run_path(str(HERE / "feedback.py"))
RESOLVE = runpy.run_path(str(HERE / "resolve.py"))


def calibrate(table):
    sites = table.archive["ring"] + table.archive["rim"]
    return [
        tuple(sites.index(v) for v in table.archive["charts"][str(u)][0])
        for u in sites[:6]
    ]


def infer(table, before, after, outward, inward):
    """Pure prediction. Inputs have no preparation labels or hidden words."""
    tickets = Counter()
    rows = calibrate(table)
    for i, row in enumerate(rows):
        start = table.hands[before][i]
        tail = (table.hands[after][i] - start) % 3
        extra = {(start + j) % 3 for j in range(tail)}
        turns = outward[i] - int(row.index(i + 6) in extra)
        assert turns >= 0
        for door, v in enumerate(row):
            tickets[i, v] = turns + int(door in extra)
        tickets[i + 6, i] = inward[i]
    credits = tuple(sum(tickets[u, i] for u in row) for i, row in enumerate(rows))
    grants = tuple(
        sum(tickets[i, v] for v in row) - credits[i] for i, row in enumerate(rows)
    )
    assert min(grants) >= 0
    return tickets, credits, grants


def score(prediction, records, sites, roster, funding):
    """Only now open the interior words at both ends of each reconstructed edge."""
    tickets, credits, grants = prediction
    assert grants == funding
    index = {v: i for i, v in enumerate(sites)}
    debit, credit = Counter(), Counter()
    for words in records:
        for i, v in enumerate(sites):
            if str(v) not in words:
                continue
            doors, slots = roster[str(v)]
            for w in bytes.fromhex(words[str(v)]):
                assert w < 6
                if w < 3 and doors[w] in index:
                    debit[i, index[doors[w]]] += 1
                if w >= 3 and slots[w - 3] in index:
                    credit[index[slots[w - 3]], i] += 1
    assert tickets == debit == credit
    assert credits == tuple(sum(n for (u, v), n in credit.items() if v == i) for i in range(6))


def check(table, meter, data, kind):
    receiver = data["rim"]
    sites = data["ring"] + receiver
    patterns = runpy.run_path(str(HERE / "turns.py"))["PATTERNS"]
    patterns["C"] = "1124"
    frames = [
        F["exterior"](frame, data["ring"], receiver, data["roster"])
        for frame in data["frames"]
    ]
    total = Counter()
    for key, runs, trials in data["rows"]:
        door = 2 if kind == "second" else (1 if key else 3)
        rotation = key if kind == "second" else 0
        origin = meter.read(F["EMPTY"], door, tuple(frames[f][0] for p in trials[""] for f in p))
        for arm, pairs in trials.items():
            refs = [runs[arm[:k + 1]] for k in range(len(arm))]
            exits = returns = F["EMPTY"]
            for f in refs:
                exits = F["combine"](exits, frames[f][0])
                returns = F["combine"](returns, frames[f][1])
            reports = tuple(frames[f][0] for pair in pairs for f in pair)
            end = meter.read(exits, door, reports)
            prediction = infer(table, origin, end, exits, returns)
            grants = F["deposits"]((int(i) + rotation) % 6 for c in arm for i in patterns[c])
            score(prediction, (data["frames"][f] for f in refs), sites, data["roster"], grants)
            total["trials"] += 1
            total["active"] += bool(arm)
            total["returns"] += sum(returns)
            total["credits"] += sum(prediction[1])
    assert F["read_frames"](data, table) == frames
    return total


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    table = F["Response"]()
    reader = RESOLVE["Meter"](table)
    for name in ("books", "second", "turns"):
        data = F["OLD"]["load"](HERE / (name + ".json.gz"))
        print(name, check(table, reader, data, name))
