"""Read the paid clock and companion contact from each observer's own closed groups."""

from collections import Counter
import gzip
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
LAB = run_path(str(HERE / "apparatus.py"))
READ = run_path(str(HERE.parent / "read.py"))
FIRST = (0, 1, 1, 0)
BLANK = (1, 0, 0, 0)


def expected(arm, index, tick):
    if arm == "blank":
        return BLANK[index]
    if arm == "both":
        return 1 - BLANK[index]
    return FIRST[index] ^ (arm == "opposite") ^ (tick % 2)


def read_clock(book, clock, companion):
    groups = READ["groups"](book)
    out = []
    for group in groups:
        if str(clock) in group:
            assert group.count(str(clock)) == 1
            out.append(int(str(companion) in group))
    return out


def audit():
    LAB["proof"]()
    for arm, phases in LAB["ARMS"].items():
        for i, (phase, clock, companion) in enumerate(LAB["READERS"]):
            w = LAB["predicted_word"](LAB["ORBIT"][phase], phases)
            bits = read_clock(w, clock, companion)
            assert bits[:7] == [expected(arm, i, k) for k in range(7)]
    data = json.loads(gzip.decompress((HERE / "books.json.gz").read_bytes()))
    assert len(data) == 24
    checks, correct, spans, after = Counter(), Counter(), {}, {}
    rhythms = {}
    for label, arms in data.items():
        level, rotation, descending, reverse = map(int, label.split("/"))
        numbers, roster = LAB["layout"](level, rotation)
        budget = 4 if level == 202 else 2
        assert arms.keys() == LAB["ARMS"].keys()
        assert len({row["total"] for row in arms.values()}) == 1
        for arm, row in arms.items():
            visits = [(numbers[(p+j)%8], numbers[(p+j+1)%8])
                      for p in LAB["ARMS"][arm] for j in (-2, -1)]
            assert [tuple(map(int, t[:2])) for t in row["early"]] == visits
            words = {}
            for number, (home, offset) in roster.items():
                raw = bytes.fromhex(row["books"][str(number)])
                sides = bytes(w % 8 for w in raw).hex()
                words[number] = tuple(READ["decode"](home, offset, descending, sides))
            local = []
            for index, (phase, clock, companion) in enumerate(LAB["READERS"]):
                src = numbers[phase]
                home, offset = roster[src]
                n = READ["near"](home)[(clock - offset) % 3]
                watcher = 2*n + 1-src%2
                from_slot = (READ["near"](n).index(home) + roster[watcher][1]) % 3
                assert words[watcher].count(from_slot) == words[src].count(clock + 3) > 0
                bits = read_clock(words[src], clock, companion)
                assert len(bits) >= budget
                first_bad = next((i for i,v in enumerate(bits) if v != expected(arm,index,i)),len(bits))
                key = (level, arm)
                lo, hi = spans.get(key, (1000000, 0))
                spans[key] = (min(lo,first_bad), max(hi,first_bad))
                after[key] = after.get(key,0) + int(first_bad < len(bits))
                assert first_bad >= budget, (label,arm,index,bits,budget)
                checks[level] += budget
                local.append(bits[:budget])
                if arm in ("first", "opposite"):
                    # The first receiver's first local tick sets the sole phase
                    # bit. No held reader or later clock contributes to its fit.
                    y = local[0][0]
                    for i in range(budget):
                        if index or i:
                            assert bits[i] == y ^ FIRST[index] ^ (i % 2)
                            correct[level] += 1
                # The off-orbit clock payers record the same compact prefix
                # whether the mode is launched, phase shifted, doubled or absent.
                dark = bytes.fromhex(arms["blank"]["books"][str(watcher)])
                active = bytes.fromhex(row["books"][str(watcher)])
                assert len(dark) >= 6 * budget
                assert active[:6 * budget] == dark[:6 * budget]
            no_layout = level, rotation, arm
            signature = tuple(map(tuple,local))
            assert rhythms.setdefault(no_layout,signature)==signature
    return checks, correct, spans, after


if __name__ == "__main__":
    assert __debug__
    for item in audit():
        print(item)
