"""Read the clock contacts with the original payer priority and directed ordinal."""

from collections import Counter
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
ACTIVE = run_path(str(HERE.parent / "active.py"))
LOG = ACTIVE["LOG"]
READER = ACTIVE["READER"]
load, signed = READER["load"], READER["signed"]
MULTI = {u for u, w in LOG.items() if all(a == "in" for a, _, _ in w)
         and len({v for _, v, _ in w}) > 1}
SINGLE = {u for u, w in LOG.items() if len(w) == 1 and w[0][0] == "in"}


def starts(word):
    return [i for i, (side, _, _) in enumerate(word) if side == "in"]


def orientation(word):
    """Two payers followed by three issues. Positive follows the local turn."""
    a, b = starts(word)
    assert len(word) == 5
    i, j = (a, b) if b == a+1 else (b, a)
    assert (i+1) % 5 == j
    doors = [v for direction, v, _ in word if direction == "out"]
    assert len(set(doors)) == 3
    return (doors.index(word[j][1])-doors.index(word[i][1])) % 3


def enrolled():
    pairs = {}
    for u in sorted(SINGLE):
        h = LOG[u][0][1]
        if len(LOG[h]) == 5 and len(starts(LOG[h])) == 2:
            pairs[h] = u, orientation(LOG[h])
    assert len(pairs) == 359
    return pairs


def side(entry, u):
    return u if entry[0] == "out" else entry[1]


def block(raw, old, drives, n):
    """Strip only the named payments. Check original bytes and both ends."""
    log, issues = decode(raw, 300)
    assert issues == n + 3*300*len(drives)
    baseline = {}
    recurring = {}
    for u, word in log.items():
        tape = bytes.fromhex(raw[str(u)])
        remaining = bytes(x for x, e in zip(tape, word, strict=True) if side(e, u) not in drives)
        if remaining:
            baseline[str(u)] = remaining.hex()
        if u in {1945, 1947, 1949, 1950}:
            assert remaining == tape
        else:
            row = word[:len(word)//150]
            assert word == row*150
            recurring[u] = row
    assert baseline == old
    for u in drives:
        out = [v for a, v, _ in recurring[u] if a == "out"]
        assert len(out) == 6 and len(set(out)) == 3 and out[:3] == out[3:]
    return recurring


def turn_gaps(u, word, drives):
    """Count driver turns between successive ordinary receipts, including wrap."""
    flow = [e for e in word if e[0] == "out" or e[1] not in drives]
    ins = starts(flow)
    counts = tuple((b-a-1) % len(flow) for a, b in zip(ins, ins[1:]+ins[:1]))
    assert sum(counts) == 6 and all(not n % 3 for n in counts)
    return tuple(n//3 for n in counts)


def decode(raw, turns):
    """Match all delivered entries. Preserve the two drain issues on senders only."""
    active = dict(raw)
    drains = {}
    if any(door in bytes.fromhex(raw.get(str(u), "")) for u, door in ((56724, 0), (56828, 2))):
        for u, door in ((56724, 0), (56828, 2)):
            word = bytes.fromhex(raw[str(u)])
            assert word.count(door) == turns
            active[str(u)] = bytes(x for x in word if x != door).hex()
            drains[u] = (word, door)
    log, paid = signed(active, False)
    for u, (word, door) in drains.items():
        events = iter(log[u])
        log[u] = [("out", 56819, 0) if x == door else next(events) for x in word]
        assert next(events, None) is None
    return log, len(paid)+turns*len(drains)


def check(full=False):
    data = load(HERE / ("all.json.gz" if full else "books.json.gz"))
    seed = load(HERE.parent / "active.json.gz")
    drives = MULTI | SINGLE if full else MULTI
    assert len(MULTI) == 7 and len(SINGLE) == 364
    bare, issues = decode(data["alone"], 700)
    assert issues == len(drives)*2100
    assert {u for u, w in bare.items() if any(a == "out" for a, _, _ in w)} == drives
    for h in drives:
        out = [v for a, v, _ in bare[h] if a == "out"]
        assert len(out) == 2100 and out == out[:3]*700 and len(set(out)) == 3
    rows = block(data["dense"], seed["dense"], drives, 171894)
    assert rows == block(data["mixed"], seed["mixed"], drives, 171030)
    assert len([(u,v) for u in MULTI for _,v,_ in LOG[u]]) == 15
    for u in MULTI:
        for _, v, _ in LOG[u]:
            marks = [i for i, e in enumerate(rows[v]) if e[:2] == ("in", u)]
            assert len(marks) == 2
    print("Ordinary gaps in turns", {u: turn_gaps(u, rows[u], drives) for u in sorted(MULTI)})
    return rows


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:]:
        raise SystemExit("Enable assertions and run without arguments.")
    check()
    print("Forecast by local turn", Counter(q for d, q in enrolled().values()))
