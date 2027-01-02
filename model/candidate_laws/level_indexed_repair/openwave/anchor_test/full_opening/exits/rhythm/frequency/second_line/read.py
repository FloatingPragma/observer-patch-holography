"""Issue gaps at worker 32 between receipts from 21. No clock payloads."""

from collections import Counter
from itertools import product
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
F = run_path(str(HERE.parent / "read.py"))
R, X, D = F["R"], F["X"], F["D"]
V = range(38)
TRIPLE = ((1, 2, 3), (2, 3, 1), (3, 1, 2))


def measure(block, payer):
    times = []
    spent = 0
    for x in block:
        if x == payer:
            times.append(spent)
        spent += x < 251
    gaps = tuple(b - a for a, b in zip(times, times[1:]))
    assert len(gaps) >= 8 and gaps[3:] == gaps[:-3], gaps
    return gaps[:3]


def prefix(h, lane):
    # With no self funding at 32 it spends all receipts at the next
    # opportunity. It cannot carry a surplus across those visits.
    hand = h.copy()
    funds = [0, 240] + [0] * 36
    zero = 0
    loaded = False
    out = bytearray()
    while len(out) < 168:
        deliveries = []
        for v in range(lane, 38, 2):
            for _ in range(min(3, funds[v])):
                d = hand[v]
                hand[v] = (d + 1) % 3
                funds[v] -= 1
                if v == 32:
                    out.append(248 + d)
                u = D[v][d]
                if u < 38:
                    funds[u] += 1
                    zero += u == 0
                if u == 32:
                    deliveries.append(v)
        out.extend(251 + (v == 25) for v in sorted(deliveries))
        if zero >= 2 and not loaded:
            funds[0] += 240
            loaded = True
        lane ^= 1
    return bytes(out[:168])


def expected(seed, p):
    if seed == 519:
        return (2, 1, 3)
    return (1, 2, 3) if p in ("AB", "BA") else (2, 2, 2)


def check():
    for seed, flip, cold, rows in R["archive"]():
        slots, h, _ = X["initial"](seed, flip, cold)
        payer = 251 + slots[32].index(21)
        seen = Counter()
        for (n, k, p, cut), (_, _, pages, _) in rows:
            if k != 2 or any(cut):
                continue
            off = 12 * (n - 8)
            q = measure(bytes.fromhex(pages["32"])[off : off + 48], payer)
            seen[p, q] += 1
            assert q == expected(seed, p)
            # z^2+z+1=0. The norm of x+y*z is x*x-x*y+y*y.
            x, y = q[0] - q[2], q[1] - q[2]
            assert x * x - x * y + y * y == (
                3 if seed == 519 or p in ("AB", "BA") else 0
            )
        assert sum(seen.values()) == (21 if seed == 1744 else 7)
        print(seed, flip, dict(seen))
    native = {}
    for flip, cold, rows in F["archive"]():
        slots, h, _ = X["initial"](1744, flip, cold)
        transfer = Counter()
        for (p, a, b), (_, _, pages, probe), reports in rows:
            raw = bytes.fromhex(pages["32"])[:168]
            if p and a == b == 240:
                win = (
                    min(
                        sum(x >= 251 for x in bytes.fromhex(probe.get(str(v), "")))
                        for v in (13, 16)
                    )
                    >= 3
                )
                path = X["RUN"](D, slots, h, list(p) + [26])[2][-1]
                assert win == (min(path.count(13), path.count(16)) >= 3)
            if tuple(p) in F["P"]:
                label = "".join("A" if v == 34 else "B" for v in p)
                assert measure(raw[120:], 251 + slots[32].index(21)) == expected(
                    1744, label
                )
            elif len(p) == 1:
                q = F["price"](X["RUN"](D, slots, h, p)[0])
                _, got = F["measuring"](pages, slots, reports)
                assert len(got) in (0, 4)
                if got:
                    assert F["regular"](1, got, 12)
                transfer[q, len(got) // 4] += 1
            if not flip:
                assert native.setdefault(tuple(p), raw) == raw
            assert measure(native[tuple(p)][120:], 251) == measure(
                raw[120:], 251 + slots[32].index(21)
            )
        assert transfer == {
            (0, 1): 11,
            (0, 0): 7,
            (None, 1): 6,
            (1, 1): 6,
            (1, 0): 4,
            (None, 0): 2,
        }
    assert len(native) == 115
    counts = Counter()
    examples = {}
    slots, h, _ = X["initial"](1744, False, F["archive"]()[0][1])
    for p in [(v,) for v in V] + list(product(V, repeat=2)):
        hand, trace, _ = X["RUN"](D, slots, h, p)
        raw = prefix(hand, trace[-1][0])
        if p in native:
            assert raw == native[p]
        path = X["RUN"](D, slots, hand, [26])[2][0]
        win = min(path.count(13), path.count(16)) >= 3
        q = measure(raw[120:], 251)
        key = (win, q in TRIPLE)
        counts[key] += 1
        if p in native:
            counts[("native", *key)] += 1
        examples.setdefault((p in native, *key), (p, q))
    assert counts == {
        (False, False): 1188,
        (False, True): 226,
        (True, False): 45,
        (True, True): 23,
        ("native", False, False): 96,
        ("native", False, True): 6,
        ("native", True, False): 4,
        ("native", True, True): 8,
    }
    print(counts, examples)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
