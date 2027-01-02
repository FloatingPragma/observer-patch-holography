"""Three chains of paid contacts. No dates or transmitted marks in the reader."""

from bisect import bisect_right
from collections import Counter, defaultdict
from gzip import decompress
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path
import sys

LOCAL = Path(__file__).resolve().parents[2] / "rhythm/frequency/local"
L = run_path(str(LOCAL / "read.py"))
ROUTES = (
    (32, 21, 22, 13, 2, 7, 8, 25, 26, 17, 18),
    (32, 21, 22, 13, 14, 29, 34, 23, 12, 15, 10, 1, 4, 17, 18),
    (32, 25, 8, 7, 2, 13, 22, 21, 6, 9, 4, 17, 18),
)


def arrival(book, pos):
    """Contact 17 to 18 only. Compare the identities of the terminal receipts."""
    last = book.got[18][17]
    return tuple(last.index(book.via(pos, route)) for route in ROUTES)


def reports(book):
    """Independent score from the unabridged pages, including the later issues."""
    return [
        [bisect_right(book.ticks[18], got), sent - bisect_right(book.ticks[11], sent)]
        for sent, got in zip(book.sent[11][18], book.got[18][11], strict=True)
    ]


def trial(book, prefix, start, n):
    at18 = reports(book)
    assert at18[: len(prefix)] == prefix
    last = book.got[18][17]
    times = [bisect_right(book.ticks[18], r) for r in last]
    events = []
    controls = 0
    for block in range(n):
        first = start + 6 * block
        received = sorted(i for src in book.got[32].values() for i in src)
        (pos,) = [
            i + 1
            for i in received[first - 1 : first + 5]
            if i in book.got[32][21] and i + 1 in book.sent[32][21]
        ]
        r, u, v = arrival(book, pos)
        a, b = int(u != r), int(v != r)
        assert (u - r, v - r) == (2 * a, 2 * b)
        t = times[r]
        assert times[u] - t == 6 * a and times[v] - t == 6 * b
        assert times[r + 4] - t == 12
        assert at18[-1][0] > t + 30
        # Start after every arrival in the comparison. Test every issue.
        assert L["phase_reading"](at18, t, 7) == sorted([8, 20] * a + [14, 26] * b)
        events.append((a, b, r, t))
        # Same paths one receipt later. Count failures of the displacement rule.
        later = received[received.index(pos - 1) + 1] + 1
        x, y, z = arrival(book, later)
        controls += (y - x, z - x) != (2 * a, 2 * b)
    a, b, r, t = events[0]
    assert events == [(a, b, r + 4 * j, t + 12 * j) for j in range(n)]
    return a, b, controls


def selection(flag, cold, _, runs):
    """Retrospective calibration. Use only the blank, B and A in that order."""
    slots, _, _ = L["X"]["initial"](1744, flag, cold)
    sample = {
        tuple(job): L["Books"](slots, data[3])
        for job, data in runs
        if job[3] == 300 and set(job[:2]) <= {0, 12} and not all(job[:2])
    }
    books = [sample[x, y, 0, 300] for x, y in ((0, 0), (0, 12), (12, 0))]
    paths = [(32,)]
    classes = defaultdict(list)
    for _ in range(14):
        paths = [
            p + (v,)
            for p in paths if p[-1] != 18
            for v in books[0].sent[p[-1]] if v not in (*p, 0, 11)
        ]
        for p in paths:
            if p[-2:] == (17, 18):
                row = tuple(g.got[18][17].index(g.via(264, p)) for g in books)
                classes[row].append(p)
    assert sum(map(len, classes.values())) == 98 and len(classes) == 34
    (group,) = [
        (ps, classes[r, b, a + 2], classes[r, b + 2, a])
        for (r, b, a), ps in classes.items()
        if (r, b, a + 2) in classes and (r, b + 2, a) in classes
    ]
    assert tuple(map(len, group)) == (26, 1, 1)
    assert tuple(min(ps, key=lambda p: (len(p), p)) for ps in group) == ROUTES


def settings():
    """Test the same instrument with the appointment at 32 changed or absent."""
    tally = Counter()
    for flag, cold, known, runs in L["archive"]():
        slots, h, lane = L["X"]["initial"](1744, flag, cold)
        origin = [len(bytes.fromhex(cold[str(v)])) for v in L["V"]]
        for job, data in runs:
            donor, grants, k, _, _ = job
            if "--full" in sys.argv:
                L["replay"](job, data, slots, h, lane, origin, known)
            g = L["Books"](slots, data[3])
            if grants == 2:
                a, b, _ = trial(g, data[2], 77 + 6 * k, 1)
                assert (a, b) == (donor == 34, donor == 37)
                tally["two"] += 1
                continue
            received = sorted(i for src in g.got[32].values() for i in src)
            starts = [
                i + 1 for i in received[76 + 6 * k : 82 + 6 * k]
                if i in g.got[32][21] and i + 1 in g.sent[32][21]
            ]
            if not starts:
                tally["missing"] += 1
                continue
            (pos,) = starts
            r, u, v = arrival(g, pos)
            assert (u - r, v - r) != (2 * (donor == 34), 2 * (donor == 37))
            tally["wrong"] += 1
            if (donor, grants) == (37, 1):
                assert r == u == v
                t = bisect_right(g.ticks[18], g.got[18][17][r])
                assert L["phase_reading"](reports(g), t, 7) == [14, 26]
                tally["false quiet"] += 1
    assert tally == {"two": 48, "missing": 48, "wrong": 48, "false quiet": 12}
    print("Separate setting controls:", tally)


def panel(name, digest, n, size):
    raw = decompress((LOCAL / (name + ".json.gz")).read_bytes())
    assert sha256(raw).hexdigest() == digest
    result = Counter()
    failures = 0
    panels = json.loads(raw)
    if name == "start":
        selection(*panels[0])
    for flag, cold, known, runs in panels:
        slots, h, lane = L["X"]["initial"](1744, flag, cold)
        origin = [len(bytes.fromhex(cold[str(v)])) for v in L["V"]]
        for job, data in runs:
            _, _, prefix, pages, _, _ = data
            blind = name == "start"
            first = 131 if blind else 77 + 6 * job[2]
            a, b, errors = trial(L["Books"](slots, pages), prefix, first, n)
            assert (a, b) == tuple(map(bool, job[:2]))
            if "--full" in sys.argv:
                # Includes price by trying 0, 1 and 2 bids after the restoration.
                L["replay"](job, data, slots, h, lane, origin, known, blind=blind)
            result[a, b] += n
            failures += errors
    assert result.total() == size * n and failures
    print(name, result, "one-receipt shift errors:", failures, "/", size * n)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    panel("start", "78d9274acc607335983425715109b1c91977c77f2c5576b6d8340156d8b60156", 4, 100)
    panel("both", "8a03bac398158f663e90f6dcfdf808706156aac140afe665e6fba9ee631bb154", 2, 288)
    settings()
