"""Read the signed continuations, including both ends and both clocks."""

from collections import Counter
from hashlib import sha256
from itertools import product
from math import gcd
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
D = run_path(str(HERE.parent / "phase_marks/doors.py"))
IDS = D["IDS"]
LINKS = D["LINKS"]
KEYS = [(p, 0, 0, c, 113, 118) for p in (False, True) for c in (0, 1)]
RESULT = [
    "d46ebee8aaa62302cf4c7589472b5f5bffc2a71fefc4a17913c38324351bfb70",
    "bbbb795985d6cf409f68d727e94bf71f4610af6d62eced29056322c42de8e23e",
]


def archives():
    rows = D["loads"](
        D["EX"] / "two_readings.json.gz",
        "30251170b43298fcbcd99198dc8603ec7d034cbc3ab37ac8ed466e6fff42b2b5",
    )
    arms = D["loads"](
        D["TIDE"] / "registration/sky/drives.json.gz",
        "ca4bda8fdc27a93df4b947952d74ed48e01a52a29d07ae732a393d43775070fc",
    )
    found = {}
    for r, paths in zip(rows, arms, strict=True):
        key = tuple(r[:6])
        hand = []
        for u, begin, end in zip(IDS, r[7], paths[0], strict=True):
            w = bytes.fromhex(begin + end)
            sent = [b for b in w if b < 3]
            assert all(d == (sent[0] + j) % 3 for j, d in enumerate(sent))
            paid = 600 * (u in (19, 40)) + r[2] * ((u == 3) - (u == 10))
            paid += sum(n for v, _, n in r[6] if v == u)
            assert 2 * len(sent) - len(w) == paid
            hand.append((sent[-1] + 1) % 3)
        h = tuple(hand)
        assert D["forest"](h)
        assert D["number"](h) == ((640, 1) if r[2] == r[3] else (350, 0))
        if key in KEYS:
            found[key] = h
    assert len(found) == 4
    return found


def read(initial, records, pr, paired):
    """Forecast from the last issued doors and account for actual arrivals."""
    hand = initial
    order = D["PLAN"]["slots"](pr)
    grants = (0, 0, 0, 0, 0, 1, int(paired), 0)
    first = bytearray()
    ticks = []
    n = 20 if paired else 1040
    assert len(records) == 2 * n and records[:n] == records[n:]
    for j, seq in enumerate(records):
        forecast, counts = D["advance"](hand, grants)
        incoming = Counter()
        outgoing = Counter()
        assert len(seq) == 8
        for i, raw in enumerate(seq):
            u = IDS[i]
            credit = debit = 0
            for b in bytes.fromhex(raw):
                assert b < 6
                if b < 3:
                    assert b == (hand[i] + debit) % 3 and debit < grants[i] + credit
                    v = LINKS[i][b]
                    if v < 8:
                        outgoing[u, IDS[v]] += 1
                    if u == 10:
                        if not debit:
                            first.append(b)
                        ticks.append(int(not debit and b == 1))
                    debit += 1
                else:
                    incoming[order[u][b - 3], u] += 1
                    credit += 1
            assert debit - credit == grants[i] and debit == counts[i]
        assert incoming == outgoing
        hand = forecast
        assert (hand == initial) == ((j + 1) % n == 0)
    assert first[:n] == first[n:] and len(first) == 2 * n
    assert ticks[: len(ticks) // 2] == ticks[len(ticks) // 2 :]
    return bytes(first[:n]), bytes(ticks[: len(ticks) // 2])


def lags(b):
    yes = {i for i, t in enumerate(b) if t}
    return tuple(sum((i + j) % len(b) in yes for i in yes) for j in range(len(b)))


def divide(a, b):
    """Integer polynomial division by a monic polynomial. Lowest degree first."""
    r = list(a)
    q = [0] * max(0, len(r) - len(b) + 1)
    assert b[-1] == 1
    for k in reversed(range(len(q))):
        x = q[k] = r.pop()
        if x:
            for i, c in enumerate(b[:-1]):
                r[k + i] -= x * c
    return q, r


def spectrum(words):
    """Check that no nonconstant Fourier mode of either word vanishes."""
    cyclo = {}
    for m in range(1, 1041):
        if 1040 % m:
            continue
        q = [-1] + [0] * (m - 1) + [1]
        for k, poly in cyclo.items():
            if m % k == 0:
                q, r = divide(q, poly)
                assert not any(r)
        cyclo[m] = q
        if m > 1:
            for w in words:
                folded = [sum(w[i::m]) for i in range(m)]
                assert any(divide(folded, q)[1])
    assert sum(len(p) - 1 for p in cyclo.values()) == 1040


def windows(words):
    rows = sorted(
        ((w + w)[j : j + 1040], a, j) for a, w in enumerate(words) for j in range(1040)
    )
    # Adjacent lexicographic words attain the longest shared prefix.
    return max(
        (next(i for i, (p, q) in enumerate(zip(x[0], y[0])) if p != q), x[1:], y[1:])
        for x, y in zip(rows, rows[1:])
    )


def check():
    openings = archives()
    measured = D["loads"](
        HERE / "cycles.json.gz",
        "e28c0ed162301200042b44fa5514c11dd88c4a62b44c1279f4c6e2832779f3fc",
    )
    assert [tuple(v[0]) for v in measured] == KEYS
    reports = {}
    positions = set()
    assert IDS[5] == 10 and LINKS[5] == (4, 8, 6) and IDS[4] == 23 and IDS[6] == 3
    for key, a, b in measured:
        initial = openings[tuple(key)]
        pr, c = key[0], key[3]
        first, full = read(initial, a, pr, False)
        short, issues = read(initial, b, pr, True)
        assert reports.setdefault(c, first) == first
        assert sha256(first).hexdigest() == RESULT[c] and len(full) == 1449
        assert len(issues) == 39
        if c == 0:
            assert "".join(map(str, short)) == "20010220200200200202"
            assert short.count(1) == 1 and short[3] == 1 and sum(issues) == 1
            assert lags(issues) == (1,) + (0,) * 38
        else:
            assert short.count(1) == 9
        for i in range(1040):
            positions.add(D["added"](D["number"](initial), (483 * i, i)))
    assert positions == {
        D["number"](h) for h in product(range(3), repeat=8) if D["forest"](h)
    }
    assert len(positions) == 2080
    print("Both intake priorities. First doors, full 1040 cycles", RESULT)
    words = [reports[c] for c in (0, 1)]
    assert windows(words)[0] == 241
    for j, common in enumerate((241, 242, 274)):
        binary = [bytes(x == j for x in w) for w in words]
        sample = windows(binary)
        assert sample[0] == common
        if j == 0:
            assert sample[1:] == ((0, 314), (1, 517))
        print("Door, longest common prefix and starting offsets", j, sample)
    binary = [bytes(x == 2 for x in w) for w in words]
    spectrum(binary)
    a, b = map(lags, binary)
    assert a[:2] == (483, 86) and b[:2] == (483, 88)
    assert gcd(483, 1040) == 1
    assert min(a) == 86 and min(b) == 88
    units = tuple(i for i in range(1040) if gcd(i, 1040) == 1)
    assert all(a[i] != 88 and b[i] != 86 for i in units)
    print("Counts", a[:2], b[:2], "candidate rate multipliers excluded", len(units))


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
