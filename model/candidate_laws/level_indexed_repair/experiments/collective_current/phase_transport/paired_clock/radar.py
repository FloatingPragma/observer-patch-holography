"""Two-way comparison. A received stamp and a closed acknowledging intake."""

from bisect import bisect_left
from collections import Counter
import gzip
from hashlib import sha256
from itertools import groupby, product
import json
from pathlib import Path
from runpy import run_path


HERE = Path(__file__).resolve().parent
LAB = run_path(str(HERE / "radar_run.py"))
BOOKS = run_path(str(HERE / "read.py"))
DIGEST = "eb7c4025383e4491f7b417e46973b8a14f9e0a8ea724887c5913e13474abba06"
FOLLOWUP = "90f81bf4fa17b2ad834d3b38f1cec17f974e1e14139ea5ca5997c39c1e675910"


def read(pair, c):
    """F, first acknowledgement, end of the first closed acknowledging intake."""
    (_, word, back), (_, _, there) = pair
    answer = bisect_left(back, c)+1
    n = 0
    for op in bytes.fromhex(word):
        if op % 8 >= 3:
            n += 1
        elif n >= answer:
            return there[c-1], answer, n
    return there[c-1], answer if n >= answer else None, None



def records(extra=False):
    path = HERE / "followup.json.gz" if extra else LAB["FILE"]
    raw = gzip.decompress(path.read_bytes())
    assert sha256(raw).hexdigest() == (FOLLOWUP if extra else DIGEST)
    primary = LAB["LAB"]
    reference = gzip.decompress(primary["FILE"].read_bytes())
    assert sha256(reference).hexdigest() == BOOKS["DIGEST"]
    pins = {tuple(d): (inner, outer) for d, inner, outer, _, _ in json.loads(reference)}
    for (design, reverse, sha, panel), (expected, wide) in zip(
            json.loads(raw), product(LAB["followup" if extra else "samples"](), (False, True)), strict=True):
        assert tuple(design) == expected and reverse == wide
        if expected in pins:
            assert pins[expected][wide] == sha
        else:
            assert extra and expected[1:3] == (1, True)
        assert len(panel) == 6
        yield expected, wide, panel


def gate_count(word, c):
    """Count arrivals in the closed group starting with credit c−2, less one."""
    n = 0
    for received, group in groupby(bytes.fromhex(word), key=lambda op: op % 8 >= 3):
        if received:
            count = len(list(group))
            n += count
        elif n >= c-2:
            assert n-count == c-3, "the reader would start inside an intake"
            return count-1
    raise AssertionError("no confirming debit")


def side_one(gate, rot, c):
    """Read the actual gate credit at the next side-1 issue."""
    (home, lane), word, _ = gate
    assert lane == 1
    offset = BOOKS["READ"]["lab"]["chart"](202, rot)[2][int(home)]
    credit = 0
    for op in bytes.fromhex(word):
        if op % 8 >= 3:
            credit += 1
        elif credit >= c-2 and (op % 8 + offset) % 3 == 1:
            return credit
    raise AssertionError("missing side-1 issue")


def check_names(rot, panel):
    clocks, gates = LAB["CLOCKS"], LAB["LAB"]["GATES"][:2]
    ids = LAB["LAB"]["PROBE"]["rim"](202, rot, 7)
    for pair, sites in zip(panel, product(clocks, gates), strict=True):
        for (address, _, _), x in zip(pair, sites, strict=True):
            assert address == [str(ids[x]//2), ids[x] % 2]


def compare():
    controls, stats = {}, Counter()
    for extra in (False, True):
        for (_, rot, desc, q), wide, panel in records(extra):
            check_names(rot, panel)
            key = q % 4, rot, desc, wide
            if q in (0, 3):
                controls[key] = panel
            base = controls[key]
            series = "original" if not extra else "held" if q % 4 == 3 else "off"
            stats[series, "windows"] += 1
            for i, pair in enumerate(panel):
                for k, c in enumerate((9, 15)):
                    # Score the observer's answer against the two opening switches.
                    shift = 2*(k+2-i % 2)
                    supplied = ((q >> shift) & 3).bit_count()
                    count = gate_count(pair[1][1], c)
                    assert 0 <= count <= 2 and count == supplied
                    f, first, close = read(base[i], c)
                    seen = pair[0][2][close-1]
                    assert seen == c - (count % 2) == side_one(pair[1], rot, c)
                    delay = 3*(count % 2)
                    assert read(pair, c) == (f, first+delay, close+delay)
                    stats[series, count] += 1
            # One receiver predicts a later site using only the early intake.
            assert gate_count(panel[0][1][1], 9) == gate_count(panel[1][1][1], 15)
            raw, firsts = [], []
            fixed = True
            for i in range(0, 6, 2):
                start, stop = read(panel[i], 9), read(panel[i+1], 15)
                raw.append(stop[0]+stop[2]-start[0]-start[2])
                firsts.append(stop[0]+stop[1]-start[0]-start[1])
                for pair in panel[i:i+2]:
                    a, b = read(pair, 9), read(pair, 15)
                    fixed &= b[0]-a[0] == b[2]-a[2] == 6
            stats[series, "cross", tuple(raw)] += 1
            stats[series, "first", tuple(firsts)] += 1
            stats[series, "fixed", fixed] += 1
    return stats


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run with assertions enabled")
    for item in sorted(compare().items(), key=str):
        print(*item)
