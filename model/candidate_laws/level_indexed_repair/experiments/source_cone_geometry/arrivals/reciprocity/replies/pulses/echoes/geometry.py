"""What the eight funded stations can require of proper-time interpretations."""

from bisect import bisect_left
from collections import defaultdict
from fractions import Fraction
from hashlib import sha256
import gzip
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
P = run_path(str(HERE / "phases.py"))
SPINE = (197, 198, 193, 32, 641, 896, 769, 774)
BASE = 119


def letters(row, n):
    """Match directly by directed ordinal, without decoding visits at a relay."""
    issues, receipts = defaultdict(list), defaultdict(list)
    marks = {}
    for u in SPINE:
        near, slot = row["contacts"][str(u)]
        word = bytes.fromhex(row["words"][str(u)])
        sent = []
        for i, letter in enumerate(word):
            payload, op = divmod(letter, 8)
            if op < 3:
                sent.append(i)
                issues[u, near[op]].append((i, payload))
            else:
                receipts[slot[op-3], u].append((i, payload))
        marks[u] = sent[3*BASE:3*(BASE+n+1):3]
        assert len(marks[u]) == n+1
        for j in marks[u]:
            assert {x % 8 for x in word[j:j+3]} == {0, 1, 2}
    return marks, issues, receipts


def chains(row, n):
    marks, issues, receipts = letters(row, n)
    count = 0
    for route in (SPINE, SPINE[::-1]):
        for h, u in enumerate(route[:-1]):
            for k, at in enumerate(marks[u][:n+1]):
                for length in range(1, len(route)-h):
                    v = route[h+length]
                    reach = k+(length+u % 2)//2
                    if reach > n:
                        break
                    edge = route[h+length-1], v
                    j = bisect_left(issues[edge], (at, -1))
                    ticket, payload = receipts[edge][j]
                    assert payload == issues[edge][j][1]
                    assert bisect_left(marks[v], ticket) == reach
                    at = ticket+1
                    count += 1
    # The number of credits between first issues follows by dropping the
    # three paid letters for each intervening gap.
    for u, period, total in ((197, 168, 433), (774, 165, 431)):
        m = marks[u][:n+1]
        assert len(m) == n+1
        assert all(y-x-3*period == total for x, y in zip(m, m[period:]))
    return count


def excess(n, gaps):
    """Enclosed B duration minus enclosing A duration at the specified starts."""
    assert len(gaps) == 168 and min(gaps) > 0 and sum(gaps) == 433
    last = {715: 45, 716: 49, 720: 53}[n]
    four = [*range(0, last+1, 5)]
    if last != four[-1]:
        four.append(last)
    date = [0]
    for k in range(n):
        date.append(date[-1]+gaps[k % 168])
    values = []
    for cycles, starts in ((4, four), (3, range(last+2, 164, 2))):
        for i in starts:
            end = i+7+165*cycles
            values.append(cycles*431-(date[end]-date[i]))
    return values


def gain(n):
    """Remove the positive overlap in the last two five-gap intervals."""
    sample = [Fraction(433, 168)]*168
    values = excess(n, sample)
    overlap = {715: 0, 716: 1, 720: 2}[n]
    return (sum(values)-overlap*sample[0])/len(values)


def check():
    # In half-step units a separation of h contacts permits a time
    # difference h or more. The next smaller possible difference is h-2.
    for h in range(1, len(SPINE)):
        assert 7*(h-2) < 6*h < 7*h
    raw = (HERE / "phases.json.gz").read_bytes()
    assert sha256(raw).hexdigest() == P["PIN"]
    rows = json.loads(gzip.decompress(raw))
    counts = [chains(row, 560) for row in P["W"]["archive"]()]
    counts.extend(chains(row, 720) for row in rows)
    b = Fraction(431, 165)/Fraction(433, 168)
    assert b > 1 and 0 < 1-1/b**2 < 1
    return counts, gain(716), gain(720), 713*Fraction(431, 165)-720*Fraction(433, 168)


if __name__ == "__main__":
    if not __debug__:
        sys.exit("Enable assertions.")
    print(check())
