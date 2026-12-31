"""An integrated phase test from two endpoint books and matched transfer ordinals."""

from fractions import Fraction as F
import gzip
from hashlib import sha256
import json
from math import gcd
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
G = run_path(str(HERE / "geometry.py"))
SPINE, ZERO = G["SPINE"], G["BASE"]
TRAIN = G["P"]["W"]["C"]["train"]
PIN = "81aa242315a96d1125d853d569f3ecadb51f4e073ce2e83b1a1d131f4c07f700"
N = 840
RATES = {
    197: {198: F(1), 220: F(20, 21), 770: F(5, 8)},
    774: {769: F(1), 771: F(2, 3), 773: F(52, 55)},
}


def rows():
    raw = (HERE / "trains.json.gz").read_bytes()
    assert sha256(raw).hexdigest() == PIN
    data = json.loads(gzip.decompress(raw))
    assert [(r["seed"], r["reverse"]) for r in data] == [(59183, False), (59183, True)]
    return data


def appointments(row, u):
    """Retain the exact order of the intake between first issues of two triples."""
    near, order = row["contacts"][str(u)]
    word = bytes.fromhex(row["words"][str(u)])
    marks = [i for i, x in enumerate(word) if x % 8 < 3][::3][:ZERO+N+1]
    assert len(marks) == ZERO+N+1
    sent = tuple(near[x % 8] for x in word[marks[0]:marks[0]+3])
    assert set(sent) == set(near)
    for i in marks:
        assert tuple(near[x % 8] for x in word[i:i+3]) == sent
    gaps = []
    for i, j in zip(marks, marks[1:]):
        slots = [x % 8-3 for x in word[i+3:j]]
        assert slots == sorted(set(slots)) and all(0 <= s < 3 for s in slots)
        gaps.append(tuple(order[s] for s in slots))
    return sent, gaps


def predict(row, u):
    """Fix the three words and their priority using only the preceding 110 intakes."""
    _, gaps = appointments(row, u)
    prefix = gaps[ZERO-110:ZERO]
    # The longest intake must witness the order of all three payers.
    order = max(prefix, key=len)
    assert set(order) == RATES[u].keys()
    words = {v: TRAIN(tuple(int(v in gap) for gap in prefix)) for v in order}
    assert {v: F(sum(w), len(w)) for v, w in words.items()} == RATES[u]
    assert all(gcd(len(w), len(words[v])) == 1 for k, w in words.items() for v in words if k != v)
    held = [tuple(v for v, w in words.items() if w[i % len(w)]) for i in range(N)]
    assert gaps[ZERO:] == held
    return words, held


def displacements(w):
    """Crossing time relative to the gap start before choosing a phase."""
    positions = [i for i, x in enumerate(w) if x]
    period = F(len(w), len(positions))
    return [n*period-i for n, i in enumerate(positions)]


def widths(words):
    offsets = {v: displacements(w) for v, w in words.items()}
    return {v: max(z)-min(z) for v, z in offsets.items()}


def critical(spans):
    """Infima for a prescribed order and for one set of phases under either order."""
    a, b, c = sorted(spans.values(), reverse=True)
    return max(F(0), a-1, (a+b-1)/2, (a+b+c-1)/3), max(a-1, (a+b)/2)


def phase_table(words, delay, floor=F(0)):
    """Centre the range of incident phases for reports inside (floor, 1)."""
    table = {}
    for v, w in words.items():
        z = displacements(w)
        table[v] = (1+floor-delay-min(z)-max(z))/2
    return table


def ordered(earliest, latest):
    """An explicit strictly increasing choice in a list of open intervals."""
    t = []
    for x, y in zip(earliest, latest):
        t.append(max(t[-1], x) if t else x)
        assert t[-1] < y
    unit = min(y-x for x, y in zip(t, latest))/(len(t)+1)
    result = [x+(j+1)*unit for j, x in enumerate(t)]
    assert all(x < z < y for x, z, y in zip(earliest, result, latest))
    assert all(x < y for x, y in zip(result, result[1:]))
    return result


def reports(u, gaps, phases, delay, floor=F(0)):
    """Give each crossing a date in the actual order, after the incident pulse."""
    seen = dict.fromkeys(phases, 0)
    for i, gap in enumerate(gaps):
        hits = [phases[v]+seen[v]/RATES[u][v]-i for v in gap]
        ordered([max(x, floor) for x in hits], [min(x+delay, 1) for x in hits])
        for v in gap:
            seen[v] += 1
    return seen


def enclosed(a, b):
    """Five whole cycles at 774, with the three counts at 197 kept separate."""
    answer = []
    for i in range(9):
        n = {v: sum(v in gap for gap in a[i:i+832]) for v in RATES[197]}
        total = sum(map(len, b[i+4:i+829]))
        limit = max((n[v]+1)/r+2 for v, r in RATES[197].items())
        assert limit < F(total*168, 433)
        # Which final marks have all three next pulses inside the retained window?
        bracketed = all(any(v in gap for gap in a[i+832:]) for v in n)
        answer.append((tuple(n.values()), total, limit, bracketed))
    return answer


def check():
    data = rows()
    by_end = {}
    for u in RATES:
        words, normal = predict(data[0], u)
        reverse_words, reverse = predict(data[1], u)
        assert words == reverse_words
        # Prefix training contains the pulse before mark zero for every input.
        assert all(any(w) for w in words.values())
        assert reverse == [gap[::-1] for gap in normal]
        w = widths(words)
        assert critical(w) == (F(3, 8), F(7, 8))
        table = phase_table(words, F(8, 9))
        for gaps in (normal, reverse):
            reports(u, gaps, table, F(8, 9))
        by_end[u] = normal
    for row in data:
        assert G["chains"](row, N) == 47012
    return enclosed(by_end[197], by_end[774])


if __name__ == "__main__":
    if not __debug__:
        sys.exit("Enable assertions.")
    print(check())
