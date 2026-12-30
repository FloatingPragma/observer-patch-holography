"""Cross-check clocks on direct contacts in cold openings, without further grants."""

from collections import Counter
import gzip
from hashlib import sha256
from itertools import product
import json
from pathlib import Path
from runpy import run_path
import sys


HERE = Path(__file__).resolve().parent
reader = run_path(str(HERE / "read.py"))
cap = reader["capture"]
ARCHIVE = HERE / "cold.json.gz"
TRIALS = list(product(range(4), range(109061, 109069), (False, True)))


def cold(trial, reverse):
    level, seed, priority = trial
    prepare, settlement, _, _ = cap["cap"]["library"]()
    a = prepare(level, seed=seed, reverse_priority=priority)
    bank = settlement(a).advance(reverse=reverse)
    assert bank.settled
    fields = [cap["direct"](bank, u, v) for u, v in ((0, a.bea), (a.bea, 0))]
    books = [bank.words(u).tobytes().hex() for u in (0, a.bea)]
    return [trial, books, fields, bank.fingerprint()]


def acquire():
    for trial in TRIALS:
        row = cold(trial, False)
        assert row == cold(trial, True)
        yield row


def readings(a, u, v, book, fields):
    """Select solely from the observer's own received prefix in local order."""
    out = list(a.near[u]).index(v)
    slot = 3 + list(a.priority[u]).index(v)
    remote = list(a.near[v]).index(u)
    log = reader["read"](u, v, out, slot, remote, book, fields)
    # Lane zero drains on its first service. On lane one require a witness.
    drained = v % 2 == 0
    start, intake, credit, paid, hand = 0, 0, 0, 0, None
    for entry in log:
        event = entry.contact
        for i in range(start, entry.index+1):
            side = book[i] & 7
            if side < 3:
                hand = (side + 1) % 3
                paid += 1
            else:
                credit += 1
                intake += int(i == 0 or (book[i-1] & 7) < 3)
        start = entry.index+1
        assert credit == entry.local_credit and event.rank == 0
        select = False
        if event.sender == v:
            remains = 3 + event.date - event.paid
            assert remains >= 0
            cover = min(3, 3 + credit - paid)
            select = (drained and event.date > 0 and remains == 2 and hand is not None
                      and (out-hand) % 3 < cover)
            drained |= remains == 0
        yield entry, intake, select


def evaluate(row):
    trial, books, fields, digest = row
    level, _, priority = trial
    assert len(bytes.fromhex(digest)) == 32
    a = reader["prepare"](level, reverse_priority=priority)
    tape = dict(zip((0, a.bea), map(bytes.fromhex, books), strict=True))
    logs = {u: list(readings(a, u, v, tape[u], f))
            for (u, v), f in zip(((0, a.bea), (a.bea, 0)), fields, strict=True)}
    assert [r.contact for r, _, _ in logs[0]] == [r.contact for r, _, _ in logs[a.bea]]
    stats, first = Counter(), {}
    for u, v in ((0, a.bea), (a.bea, 0)):
        records = []
        for i, (entry, date, select) in enumerate(logs[v]):
            if entry.contact.sender == u:
                issue, issued, _ = logs[u][i]
                records.append((i, issued, date, entry.contact.date, entry.local_credit,
                                select, issue.index))
        for j, (i, t, s, c, r, selected, cut) in enumerate(records):
            stats["receipts"] += 1
            if selected:
                assert j+1 < len(records)
                stats["selected"] += 1
                stats["from_ada"] += int(u == 0)
            if j+1 == len(records) or not c:
                continue
            h, t1, s1, c1, r1, again, stop = records[j+1]
            stats["adjacent"] += 1
            if t1-t != s1-s:
                stats["unequal"] += 1
                first.setdefault("unequal", (u, j+1, t, t1, s, s1))
            if not selected:
                continue
            assert t1 == t+1 and s1 == s+1
            # Verify the causal reply and the hidden group in the sender's book.
            assert h == i+2 and logs[v][i+1][0].contact.sender == v
            reply = logs[u][i+1][0]
            assert cut+3 <= reply.index < stop
            assert 1 <= c1-c <= 3 and stop == cut+3+(c1-c)
            assert all((x & 7) < 3 for x in tape[u][cut:cut+3])
            assert all((x & 7) >= 3 for x in tape[u][cut+3:stop])
            stats["raw_mismatch"] += int(c1-c != r1-r)
            if again:
                _, t2, s2, c2, r2, _, _ = records[j+2]
                assert (t2-t)*(s1-s) == (s2-s)*(t1-t) and (t2-t, s2-s) == (2, 2)
                stats["third"] += 1
                if (c2-c)*(r1-r) != (r2-r)*(c1-c):
                    stats["raw_third_mismatch"] += 1
                    first.setdefault("raw", (u, j+1, t, s, c, c1, c2, r, r1, r2))
    return stats, first


def reports(raw):
    for trial, row in zip(TRIALS, json.loads(raw), strict=True):
        assert tuple(row[0]) == trial
        yield trial, evaluate(row)


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"], ["--read"]):
        raise SystemExit("Use assertions. Omit --record to verify.")
    if "--read" not in sys.argv:
        data = json.dumps(list(acquire()), separators=(",", ":")).encode()
        if "--record" in sys.argv:
            with ARCHIVE.open("xb") as f:
                f.write(gzip.compress(data, mtime=0))
        assert gzip.decompress(ARCHIVE.read_bytes()) == data
    raw = gzip.decompress(ARCHIVE.read_bytes())
    print(sha256(raw).hexdigest(), len(raw), ARCHIVE.stat().st_size)
    results = list(reports(raw))
    for level in range(4):
        print(level, sum((s for t, (s, _) in results if t[0] == level), Counter()))
    for key in ("unequal", "raw"):
        print(key, next(((t, f[key]) for t, (_, f) in results if key in f), None))
