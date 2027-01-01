"""Advance only on exterior matches and a feeder count. Reveal B for scoring."""

from bisect import bisect_right
from collections import Counter, defaultdict
from gzip import decompress
from hashlib import sha256
from itertools import product
import json
from math import gcd
from pathlib import Path
from runpy import run_path
import sys

FOUR = Path(__file__).resolve().parents[3] / "experiments/tidal_shape/reply_area/four"
R = run_path(str(FOUR / "read.py"))
FUEL = 72000
N = 55
START = 81
CENSUS = 36 * N
LIMIT = (1 + 36 + 27) * N
# SHA256 of the full native output rows, including the seven journals.
DIGEST = {
    (7, 96, False): "68c1429eea7ae811dc0024c6d46407f6e6dbf0adeee54cec972e953686b543e2",
    (7, 96, True): "6fa7ad78449e8a7b9ddbe4bdb8dd69b48c9fcee50bad4accb5927e5f002d0ebd",
    (7, 4, False): "051bfd5685a29804b0b7db1a25c7c1cdd9d4e46385acbee21a6b1291757e3511",
    (7, 4, True): "5f1d2de78e5106b183e4542d563b8bffe06a2f7db9da3061b8ff08341a0fe037",
    (3, 12, False): "7a9e3d776fa595a46123c8e00ab6d215e4fb1e81c5c1d448a3f127e183f326c9",
    (3, 12, True): "57e40bc11ffabe450f41be60379f9440773acaacf2dac5f644521f049502c382",
    (3, 10, False): "1e669ff6342ee0d08f5bcbf515001c2b30bb8e3b9e0ae3b0e99b0eb1908d8eff",
    (3, 10, True): "39a523a271b117408f18f04c26cdb6c4aa786da21f986ed15906b7bc05db111b",
    (
        76,
        179,
        False,
    ): "095a17d25076d84052c544fb9bc9c6f6dd850e5cdd6510057a9902ec4e686b92",
    (76, 179, True): "0040bfff19692948f30592cc625bc82662d53e51b2879b2eb5b97e14d310b03b",
    (76, 51, False): "cf38d52a186aaafd0e9e3e9425696ee85ccaffef42af3202e3428e46086bbe15",
    (76, 51, True): "c390f756e9b73cdc470f70a3656c0429dc79181ace750d9a7c14c396c7a77fc2",
}


def dates(row):
    """Latest Q→P payment received before each P→A issue. Read Q there."""
    t, q, p, a = row["sites"][:4]
    tq = 3 + row["inlets"][1].index(t)
    qp = row["doors"][1].index(p)
    incoming = 3 + row["inlets"][2].index(q)
    pa = row["doors"][2].index(a)
    marks = [None]
    count = 0
    for entry in bytes.fromhex(row["books"][1]):
        count += int(entry in (tq, qp))
        if entry == qp:
            marks.append(count)
    seen = 0
    out = []
    for entry in bytes.fromhex(row["books"][2]):
        seen += int(entry == incoming)
        if entry == pa:
            out.append(marks[seen])
    assert seen + 1 == len(marks)
    return out


def select(exterior, clock, offset=0):
    """No B information. Restart at the current index at every lag."""
    widths = Counter(exterior[:N])
    assert Counter(widths.values()) == {1: 3, 2: 11, 3: 10}
    visits = defaultdict(list)
    for i, label in enumerate(exterior):
        visits[label].append(i)

    def next_index(i, gated):
        label = exterior[i]
        d = widths[label]
        j = clock[i] % d
        k = clock[i] // d % d
        matches = visits[label]
        first = bisect_right(matches, i)
        for rank in range(j or d, d**3 + 1, d):
            hit = matches[first + rank - 1]
            if not gated or clock[hit] % (d * d) == k + d * ((offset - j - k) % d):
                return hit
        raise AssertionError("Clock condition not met in one complete cycle")

    rows = []
    for i in range(N, N + CENSUS):
        hits = visits[exterior[i]]
        ordinary = hits[bisect_right(hits, i)]
        a = next_index(i, True)
        b = next_index(a, True)
        c = next_index(b, True)
        u = next_index(i, False)
        v = next_index(u, False)
        rows.append((i, a, b, c, ordinary, u, v))
    return rows


def score(states, clock):
    outside = [s[:1] + s[2:] for s in states]
    rows = select(outside, clock)
    choices = defaultdict(set)
    joint = defaultdict(Counter)
    short = defaultdict(Counter)
    for s, e in zip(states[:N], outside[:N], strict=True):
        choices[e].add(s[1])
    for i, a, b, c, first, u, v in rows:
        e = outside[i]
        assert all(outside[h] == e for h in (a, b, c, first, u, v))
        joint[e][tuple(states[h][1] for h in (i, a, b))] += 1
        short[e][tuple(states[h][1] for h in (i, u, v))] += 1
        assert states[c] == states[i]
        d = len(choices[e])
        assert clock[c] % (d * d) == clock[i] % (d * d)
    for e, doors in choices.items():
        d = len(doors)
        assert joint[e] == Counter({p: 36 // (d * d) for p in product(doors, repeat=3)})
        assert len(short[e]) == d * d
        assert Counter({(x, y): n for (x, y, _), n in short[e].items()}) == Counter(
            {p: 36 // d for p in product(doors, repeat=2)}
        )
    repeats = tuple(
        sum(states[row[0]] == states[row[k]] for row in rows) for k in range(1, 7)
    )
    assert repeats[:5] == (864, 864, 1980, 108, 864)
    assert repeats[5] == {521: 546, 509: 666}[clock[N] - clock[0]]
    return repeats[-1]


def book(row):
    w, ports, words, n, overlap = R["replay"](row)
    assert not overlap
    doors = R["trips"](ports, words, n)
    marks = dates(row)
    assert len(marks) == n
    delta = 521 if w == 2 else 509
    assert gcd(delta, 36) == 1
    end = START + (LIMIT if row["funds"] == FUEL else 3 * N)
    assert end <= n
    states, clock = doors[START:end], marks[START:end]
    assert len(set(states[:N])) == N and all(None not in s for s in states)
    assert states[N:] == states[:-N]
    assert all(t + delta == u for t, u in zip(clock[:-N], clock[N:], strict=True))
    return states, clock, delta


def main(native):
    raw = decompress((FOUR / "books.json.gz").read_bytes())
    assert (
        sha256(raw).hexdigest()
        == "264a80bc1e7e97ea3a82ae38d42497f719d4813bf87177f1c2fc5c1645bc4028"
    )
    if native:
        acquire = run_path(str(FOUR / "acquire.py"))
    checked = {}
    for row in json.loads(raw):
        if row["funds"] != 5400:
            continue
        path, extra = row["sites"][:-1], row["sites"][-1]
        key = path[3], extra, row["reverse"]
        s, t, delta = book(row)
        states = [s[i % N] for i in range(LIMIT)]
        clock = [t[i % N] + (i // N) * delta for i in range(LIMIT)]
        if native:
            long = acquire["measure"](row["level"], path, extra, FUEL, row["reverse"])
            assert (
                sha256(json.dumps(long, sort_keys=True).encode()).hexdigest()
                == DIGEST[key]
            )
            measured, dates_q, step = book(long)
            assert measured == states and dates_q == clock and step == delta
            states, clock = measured, dates_q
        checked[key] = score(states, clock)
    assert checked.keys() == DIGEST.keys()
    print(
        "Native releases"
        if native
        else "Periodic predictions from three archived tours"
    )
    print("12 openings. Repeats at lags 1,2,3: 864,864,1980 of 1980.")
    print(
        "First match 108. First condition alone, lag two:",
        sorted(set(checked.values())),
    )


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--native"]):
        raise SystemExit("Run with assertions. Optional: --native")
    main(bool(sys.argv[1:]))
