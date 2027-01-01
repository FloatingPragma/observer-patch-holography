"""Which causal interval records repeat on the returning trains?"""

from collections import Counter, defaultdict
from fractions import Fraction
from hashlib import sha256
from itertools import accumulate
from pathlib import Path
from runpy import run_path
import gzip
import json

HERE = Path(__file__).resolve().parent
READER = run_path(str(HERE.parent / "return_phase" / "read.py"))
LOOPS = run_path(str(HERE.parent / "loop_test" / "check.py"))
LAB = LOOPS["LAB"]
A, B, C = (LAB[x] for x in "ABC")


def panels(held):
    if held:
        path, digest, designs = (
            READER["SETUP"]["PATH"],
            READER["HELD"],
            READER["SETUP"]["trials"](),
        )
    else:
        path, digest, designs = (
            LAB["LAB"]["TRAIN"],
            LAB["TRAIN"],
            LAB["LAB"]["trials"](True),
        )
    raw = gzip.decompress(path.read_bytes())
    assert sha256(raw).hexdigest() == digest
    decode = LAB["BOOK"]["READ"]["READ"]["decode"]
    for (design, logs, marks, _), expected in zip(
        json.loads(raw), designs, strict=True
    ):
        assert tuple(design) == expected
        level, rot, desc, _, q = design
        _, sites, keep, _, offsets = LAB["LAB"]["panel"](level, rot, False)
        assert len(keep) == 85
        words, tags, stamps = {}, {}, defaultdict(list)
        for x, word in zip(keep, logs, strict=True):
            h = sites[x]
            ops = bytes.fromhex(word)
            tags[x] = tuple(b >> 3 for b in ops)
            encoded = bytes(b & 7 for b in ops)
            words[x] = tuple(decode(h, offsets[h], desc, encoded.hex()))
            assert len(words[x]) == len(tags[x])
        for (_, readings), start in zip(marks, (A, C), strict=True):
            for x, seq in zip((start, B), readings, strict=True):
                assert len(seq) == sum(op >= 3 for op in words[x])
                stamps[x].append(seq)
        yield (level, rot, desc, q), words, tags, stamps


def intervals(words, tags, stamps):
    out, inc, sends, receives = LOOPS["graph"](words)
    counts = {
        x: list(accumulate(int(op >= 3) for op in row)) for x, row in words.items()
    }
    cuts = [
        j + 1
        for j, op in enumerate(words[A])
        if op >= 3 and counts[A][j] in range(3, 28, 3)
    ]
    assert len(cuts) == 9
    assert all(j < len(words[A]) for j in cuts)
    first = [LOOPS["closure"](out, (A, j)) for j in cuts]
    last = [LOOPS["closure"](inc, (A, j - 1)) for j in cuts]
    paid = {event: receives[key] for key, event in sends.items()}

    def record(events, c):
        # Order within each observer. Preserve the actual observer identities.
        by_site = defaultdict(list)
        for x, i in sorted(events):
            by_site[x].append(i)
        offsets = {x: group[0] for x, group in by_site.items()}
        table, flags, edges = [], [], []
        for x, group in by_site.items():
            assert group == list(range(group[0], group[-1] + 1))
            for i in group:
                j = i - offsets[x]
                op = words[x][i]
                n = counts[x][i]
                table.append((x, j, op, tags[x][i], n - c))
                if op >= 3:
                    for slot, seq in enumerate(stamps.get(x, ())):
                        mark = seq[n - 1]
                        flags.append((x, j, slot, mark - c if mark else None))
                elif (x, i) in paid and paid[x, i] in events:
                    y, k = paid[x, i]
                    edges.append((x, j, y, k - offsets[y]))
        return (table, edges), flags

    for width in range(1, 5):
        windows = [
            record(f & b, 3 * j + 3)
            for j, (f, b) in enumerate(zip(first, last[width:]))
        ]
        assert len(windows) == 9 - width
        yield width, windows


def signal(words):
    """Compare N's issue dates to A's incoming stream in directed order."""
    n = (-1, -1)
    assert LOOPS["step"](A, 2) == n and LOOPS["step"](n, 2) == A
    dates = []
    count = 0
    for op in words[n]:
        if op >= 3:
            count += 1
        elif op == 2:
            dates.append(count)
    arrivals = {}
    count = k = 0
    for op in words[A]:
        if op < 3:
            continue
        count += 1
        if op == 5:
            k += 1
            last = count
        if count in range(3, 28, 3):
            assert k and count - 2 <= last <= count
            arrivals[count] = count - dates[k - 1]
    assert k == len(dates) and len(arrivals) == 9
    return tuple(arrivals.values())


def audit(held):
    stats = defaultdict(Counter)
    for (level, rot, desc, q), words, tags, stamps in panels(held):
        n = stats[level, rot, desc]
        n["panels"] += 1
        assert signal({u: words[u] for u in (A, (-1, -1))}) == ((q >> 3) & 1,) * 9
        n["source readings"] += 9
        if level == 202:
            assert all(not any(row) for row in tags.values())
        for width, windows in intervals(words, tags, stamps):
            for j, (past, future) in enumerate(zip(windows, windows[4:])):
                n["pairs"] += 1
                n["match"] += past[0] == future[0]
                n["stamped"] += past == future
                n["after"] += j > 0
                n["after stamped"] += j > 0 and past == future
                if level == 202:
                    assert past[0] == future[0]
                    if j:
                        assert past == future
    for (level, rot, desc), s in stats.items():
        assert s["panels"] == (16 if held else 32)
        assert s["source readings"] == 9 * s["panels"]
        assert s["pairs"] == 10 * s["panels"] and s["after"] == 6 * s["panels"]
        if level == 202:
            assert s["match"] == s["pairs"] and s["after stamped"] == s["after"]
            assert s["stamped"] == {1: 236, 0: 102, 2: 118}[rot]
        else:
            assert level == 5 and s["match"] == (24 if held else 32)
    return stats


def controls():
    # A reversible two-state chain has these raw correlations for its sign.
    for eigenvalue in (Fraction(1, 2), Fraction(1)):
        values = [eigenvalue**lag for lag in range(6)]
        assert values[3] >= values[4]
        assert values[3] * values[5] >= values[4] ** 2
    # A repeating phase with one zero has a positive raw moment at lag three
    # but its increase at lag four violates a positive contraction.
    cycles = [(1, 1, 1, 0)[i:] + (1, 1, 1, 0)[:i] for i in range(4)]

    def moment(lag):
        return Fraction(sum(t[0] * t[lag % 4] for t in cycles), 4)

    assert moment(4) - moment(3) == Fraction(1, 4)
    assert moment(3) * moment(5) < moment(4) ** 2


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run with assertions enabled.")
    controls()
    for held in (False, True):
        for k, v in audit(held).items():
            print(k, dict(v), flush=True)
