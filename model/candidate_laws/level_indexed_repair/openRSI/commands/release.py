"""Release mounted G payments by comparing adjacent books during ordinary service."""

from collections import Counter
from gzip import compress, decompress
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
ST = run_path(str(HERE / "stamps.py"))
OLD = ST["OLD"]


def release(b, seats, k, payers, omit=""):
    u, c, z, h, v, d, w = seats[:7]

    def give(j, p):
        return list(b.near[j]).index(p)

    def take(j, p):
        return 3 + list(b.priority[j]).index(p)

    def book(j):
        return bytes(b.words(j) % 8)

    bc, cb = give(z, c), take(z, c)
    wc, wd = take(w, c), take(w, d)
    ve = next(j for j, p in enumerate(b.near[v]) if p not in (h, d))
    shift = {
        u: -int(book(u)[1] == give(u, c)),
        z: -1 - int(book(z)[0] == bc),
        h: -4 + 2 * int(book(h)[0] == take(h, v)),
        v: {ve: -2, give(v, h): -1, give(v, d): 1}[book(v)[0]],
        w: -int(book(w)[0] == give(w, d)),
    }

    def ready(j):
        return len(book(j)) == 6 * k + shift[j]

    decisions = {}
    events = []
    pending = {}
    paid = set()

    def offer(j, r, accept):
        # A waiting offer is a bit in the instrument. Only a payment writes a book.
        if j in paid:
            return
        if j not in pending:
            pending[j] = len(book(r))
        if not accept:
            return
        assert b.near[j, b.hand[j]] == r
        events.append(
            ["BHWC"[(z, h, w, c).index(j)], len(book(j)), pending[j], len(book(r))]
        )
        OLD["mounted"](ST["K"], b, [j])
        paid.add(j)

    def step():
        if z not in decisions and book(z).count(bc) == k:
            x, y = ST["read_b"](book(z), bc, cb, k, int(b.known[z, 0]))
            decisions[z] = x == y
        if w not in decisions and ready(w):
            decisions[w] = ST["read_w"](book(w), wc, wd, k, int(b.known[w, 1])) == 1
        if decisions.get(z) and ready(z):
            offer(z, h, ready(h))
        if z in paid:
            offer(h, v, omit == "V" or ready(v))
        if decisions.get(w):
            offer(w, c, True)
        if w in paid:
            offer(c, u, omit == "U" or ready(u))

    # Batch ordinary actions that cannot change a watched book.
    watched = set(seats[:7])
    candidates = watched | {int(p) for j in watched for p in b.priority[j]}
    for lane in (0, 1):
        if lane:
            payers = OLD["permissions"](b, 1, {})
        start = 0
        for t, j in enumerate(payers, 1):
            if j in candidates:
                OLD["mounted"](ST["K"], b, payers[start:t])
                start = t
                step()
        if start < len(payers):
            OLD["mounted"](ST["K"], b, payers[start:])
        if not lane:
            assert not paid
    assert paid == (
        ({z, h} if decisions[z] else set()) | ({w, c} if decisions[w] else set())
    )
    return events


def check(omit=""):
    stats = Counter()
    record = []

    def local(*args):
        return release(*args, omit=omit)

    for key, i, make, a, seats, rev, arch in ST["trials"]():
        a, seats = ST["place"](a, seats)
        for word, (ref, books, _) in arch.items():
            if "G" not in word:
                continue
            out, cuts, logs = ST["play"](make, a, seats, rev, word, release=local)
            skip = {5 * k - t for k in out for t in (3, 4)}
            assert cuts == [row for j, row in enumerate(ref) if j not in skip]
            changed = [q for q in range(14) if logs[q] != books[q]]
            assert not changed or (omit and changed == ["UCBHVDW".index(omit)])
            if changed:
                stats["changed"] += 1
            stats["runs"] += 1
            for k, events in out.items():
                stats["commands"] += 1
                for payer, _, offer, actual in events:
                    stats[payer + str(actual - offer)] += 1
            record.append([key, i, word, list(out.items()), logs])
    data = json.dumps(record, separators=(",", ":")).encode()
    print(omit, len(data), sha256(data).hexdigest(), stats, flush=True)
    assert stats["commands"] == 432 and stats["runs"] == 408
    assert stats["changed"] == (210 if omit == "V" else 0)
    path = HERE / ("early.json.gz" if omit == "V" else "release.json.gz")
    if "--record" in sys.argv and omit != "U" and not path.exists():
        path.write_bytes(compress(data, mtime=0))
    assert decompress(path.read_bytes()) == data


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    for mode in ("", "U", "V"):
        check(mode)
