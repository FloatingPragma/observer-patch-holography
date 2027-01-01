"""Cyclic side correlations and a causal forecast on the sponsor's own clock."""

from collections import Counter
from gzip import decompress
from hashlib import sha256
from itertools import groupby
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
S = run_path(str(HERE / "split.py"))
P, D, IDS = (S[name] for name in ("P", "D", "IDS"))


def arrivals(raw, pr, pair):
    _, _, relay, other, _, sponsor = D["outside"](tuple(pair))
    peers = P["slots"](pr)[relay]
    sponsor_slot, left, right = (3 + peers.index(u) for u in (sponsor, pair[1], other))
    groups = groupby(bytes.fromhex(raw[IDS.index(relay)]), lambda d: d >= 3)
    rows = []
    for incoming, word in groups:
        word = tuple(word)
        assert incoming and word.count(sponsor_slot) == 1
        flag, charges = next(groups, (False, ()))
        assert not flag
        rows.append((word.count(left), word.count(right), tuple(charges)))
    assert len(rows) == 160
    book = bytes.fromhex(raw[IDS.index(sponsor)])
    turns = [0] * 160
    issues = 0
    for d in book:
        if d < 3:
            issues += 1
        else:
            assert issues and not issues % 3 and P["slots"](pr)[sponsor][d - 3] == relay
            turns[issues // 3 - 1] += 1
    assert issues == 480 and all(n in (0, 1) for n in turns)
    return rows, turns


def forecast(rows):
    left, right, doors = zip(*rows[80:84], strict=True)
    assert sum(left) == sum(right) == 1
    x, y = left.index(1), right.index(1)
    h = doors[0][0]
    assert 0 <= h < 3
    bits = []
    for a, b in zip(left, right, strict=True):
        length = 1 + a + b
        bits.append(int((-h) % 3 < length))
        h = (h + length) % 3
    assert h == doors[0][0]
    return x, (y - x) % 4, tuple(bits)


def check_row(raw, pr, pair, after):
    rows, turns = arrivals(raw, pr, pair)
    x, d, word = forecast(rows)
    assert tuple(turns[120:152]) == word * 8
    # The calibration is already in the sponsor's causal past. Count the next
    # direct payment after intake 84 and its receipt before turn 121 begins.
    prior = sum(door.count(0) for _, _, door in rows[:84])
    assert prior < sum(turns[:120])
    assert all(len(z) == 1 + a + b for a, b, z in rows[80:152])
    assert rows[80:152] == rows[80:84] * 18
    bitword = word[x:] + word[:x]
    if after:
        assert d in (1, 3)
        assert bitword == ((1, 1, 0, 0) if d == 1 else (0, 1, 0, 1))
        test(rows, d)
    return d, bitword


def test(rows, d):
    x, y, _ = zip(*rows[80:152], strict=True)
    b = [2 * (u + v) - 1 for u, v in zip(x, y, strict=True)]
    assert set(b) == {-1, 1}
    assert all(b[i + 2] == -b[i] for i in range(len(b) - 2))
    # The two marginal word histograms are identical in a single run.
    assert sorted(x[i : i + 20] for i in range(4)) == sorted(
        y[i : i + 20] for i in range(4)
    )
    pair = sorted((x[i : i + 20], y[i : i + 20]) for i in range(4))
    assert pair == sorted((v[::-1], u[::-1]) for u, v in pair)
    assert pair != sorted((u[::-1], v[::-1]) for u, v in pair)
    # Use non-wrapping products, exactly 16 full cycles per lag.
    for lag, val in enumerate((1, 0, -1, 0, 1, 0, -1, 0, 1)):
        assert sum(b[i] * b[i + lag] for i in range(64)) == 64 * val
    orient = sum(x[i] * y[i + 1] - y[i] * x[i + 1] for i in range(64))
    assert orient == (16 if d == 1 else -16)


def audit():
    data = decompress(S["OUT"].read_bytes())
    assert sha256(data).hexdigest() == S["SHA"]
    count = Counter()
    for pr, pair, h, first, s, grant, marks, raw, _ in json.loads(data):
        d, word = check_row(raw, pr, pair, True)
        count[d] += 1
    assert count == {1: 40, 3: 40}
    controls = Counter()
    for pr, pair, h, k, init, sales, tests in D["records"]():
        for raw, _ in tests:
            d, word = check_row(raw, pr, pair, False)
            controls[d, word] += 1
    assert sum(controls.values()) == 3240
    single = run_path(str(HERE / "second.py"))
    raw = decompress((HERE / "pulse.json.gz").read_bytes())
    assert sha256(raw).hexdigest() == single["SHA"]
    n = 0
    for pr, pair, h, first, u, r, m, at, b, _ in json.loads(raw):
        check_row(b, pr, pair, False)
        n += 1
    assert n == 360
    # A phase-only shortcut has no unique output on the passive menu.
    assert controls[1, (1, 1, 0, 0)] == 788 and controls[1, (1, 0, 1, 0)] == 108
    assert controls[1, (0, 1, 0, 1)] == 152
    raw = decompress((HERE / "visits" / "books.json.gz").read_bytes())
    assert (
        sha256(raw).hexdigest()
        == "e2506589d6a11c93ca070611bb5d0a63174f3c3aab9918c84853d9e7001e4bdc"
    )
    hold = Counter()
    for pr, pair, h, first, u, amount, threshold, pos, b, _ in json.loads(raw):
        if threshold != 48:
            continue
        d, word = check_row(b, pr, pair, False)
        hold[d, word] += 1
    assert hold == {
        (0, (1, 1, 0, 0)): 80,
        (2, (1, 0, 1, 0)): 60,
        (2, (0, 1, 0, 1)): 20,
        (1, (1, 0, 1, 0)): 40,
    }
    print(
        "Split orientations",
        count,
        "Passive and pulse releases",
        sum(controls.values()),
        n,
    )
    print("Withheld 48-receipt panel", hold)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    audit()
