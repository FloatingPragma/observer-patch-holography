"""Budget tests of the interior entropy derivative on both of 33's clocks."""

import gzip
from hashlib import sha256
from itertools import combinations
import json
import sys
from collections import Counter
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
F = run_path(str(HERE / "forecast.py"))
Q = F["Q"]
U = F["START"]
TRIALS = [((2, 1, 0, 1), 65), ((0, 0, 2, 2), 7), ((2, 2, 1, 2), 65), ((1, 1, 1, 0), 7)]


def plans():
    _, move, routes, states, last = Q["census"]()
    at = U
    prefix = []
    swaps = []
    counts = Counter()
    for start, buyer in TRIALS:
        stops = []
        for order in ((0, 33, buyer), (buyer, 33, 0)):
            steps = F["prefix_to"](at, move, start)
            stops.append(len(prefix) + len(steps))
            for u in steps + list(order):
                counts[at, u] += 1
                prefix.append(u)
                at = move[at][u]
        swaps.append(stops)
    k = max(counts.values()) + 1
    base = F["cycle"](move, states, prefix, [k] * 4)
    assert len(base) == 216 * k
    census, previous, ends = F["analyze"](base, move, routes, last)
    assert set(census.values()) == {k}
    out = [base]
    for stops in swaps:
        for pos in stops:
            trial = base.copy()
            trial[pos], trial[pos + 2] = trial[pos + 2], trial[pos]
            assert F["analyze"](trial, move, routes, last)[2] == ends
            out.append(trial)
    return out, swaps


W = run_path(str(HERE / "work_angle.py"))
DIGEST = "a8a6c980b5719dc81fcd15532c700dc74bcf2e0d088d1ca03e0a9dc602ca5de3"


def acquire():
    from dataclasses import replace

    work = run_path(str(W["REC"] / "work_area/acquire.py"))
    panel, move, routes, states, _ = Q["census"]()
    sites = panel["sites"]
    bare = work["BASE"]["make_opening"](2026, True, panel)
    purchases = {}
    settings = sorted(
        {move[s][u] for s in states for u in sites if routes[s, u][0][-1][0] == 33}
    )
    assert len(settings) == 42
    for closing in settings:
        hand = bare.a.hand.copy()
        hand[sites] = closing
        start = work["LAB"]["Settlement"](replace(bare.a, hand=hand)).advance()
        purchases["".join(map(str, closing))] = [
            [work["purchase"](start, u, n, sites) for u in sites] for n in range(1, 19)
        ]
    bank = run_path(str(HERE / "acquire.py"))["BANK"]
    programs, _ = plans()
    banks = [bank["acquire"]([*bank["F"]["WARM"], *program]) for program in programs]
    return json.dumps(
        [banks, purchases], sort_keys=True, separators=(",", ":")
    ).encode()


def triple(c):
    return [(i, 1 + c, 1 + c, 2 - 2 * c) for i in (0, 2, 1)]


def surveys(panel, purchases):
    prices = {}
    for name, rows in purchases.items():
        s = tuple(map(int, name))
        assert len(rows) == 18
        for n, bids in enumerate(rows, 1):
            lengths = W["ruler"](panel, s, bids, n)
            W["AREA"]["tetrahedron"](lengths, (0, 1))
            prices[s, n] = tuple(int(3 * n * lengths[e]) for e in W["PAIRS"])
            assert all(
                x == 3 * n * lengths[e]
                for e, x in zip(W["PAIRS"], prices[s, n], strict=True)
            )
        assert prices[s, 18] == (30, 30, 30, 36, 36, 36)
    return prices


def area(a):
    x, y, z, t, u, v = a
    return 4 * x * v - (z + t - y - u) ** 2


def registered(panel, banks):
    wallets, swaps = plans()
    assert swaps == [[3, 9], [15, 21], [24, 30], [36, 42]]
    all_marks = []
    for program, book in zip(wallets, banks, strict=True):
        assert len(program) == 648 and Counter(program) == dict.fromkeys(
            panel["sites"], 162
        )
        assert len(book["cuts"]) == book["collector"] == 654
        rows = list(W["G"]["routes"](panel, book))[6:]
        assert [path[0] for path, end, last in rows] == program
        assert tuple((v + 1) % 3 for v in rows[-1][2]) == U
        tickets = Counter(u for path, _, _ in rows for u in path)
        terminals = [end for _, end, _ in rows]
        if not all_marks:
            fixed = tickets, terminals
        assert (tickets, terminals) == fixed
        all_marks.append(
            {
                i: tuple((v + 1) % 3 for v in last)
                for i, (_, end, last) in enumerate(rows)
                if end[0] == 33
            }
        )
    base = all_marks[0]
    hist = [
        Counter(
            ((s[0] - 1) % 3, (s[1] - 1) % 3)
            for i, s in base.items()
            if terminals[i] == (33, h)
        )
        for h in (0, 1)
    ]
    assert hist[0] == hist[1]
    assert [hist[0][a, b] for a in range(3) for b in range(3)] == [
        21,
        21,
        30,
        9,
        9,
        0,
        6,
        6,
        6,
    ]
    weights = {s: hist[0][(s[0] - 1) % 3, (s[1] - 1) % 3] // 3 for s in base.values()}
    for h in (0, 1):
        assert [weights[s] for s in triple(h)] == [2, 3, 7]
    for j, stops in enumerate(swaps):
        h = j // 2
        lo, hi = triple(h)[j % 2 : j % 2 + 2]
        for k, pos in enumerate(stops):
            changed = all_marks[1 + 2 * j + k]
            i = pos + 1
            assert terminals[i] == (33, h)
            assert wallets[0][i] == wallets[1 + 2 * j + k][i] == 33
            assert (base[i], changed[i]) == ((lo, hi) if k == 0 else (hi, lo))
            assert changed == {**base, i: changed[i]}
    return weights


def check():
    raw = gzip.decompress((HERE / "budgets.json.gz").read_bytes())
    assert sha256(raw).hexdigest() == DIGEST
    banks, purchases = json.loads(raw)
    panel = Q["census"]()[0]
    weights = registered(panel, banks)
    prices = surveys(panel, purchases)
    assert len(weights) == 42 and set(prices) == {
        (s, n) for s in weights for n in range(1, 19)
    }

    def value(s, n, k):
        return area(
            tuple(a + k * b for a, b in zip(prices[s, n], prices[s, 18], strict=True))
        )

    for c in (0, 1):
        for n in range(1, 19):
            a, b, d = [prices[s, n] for s in triple(c)]

            # Cyclically permuting the three leaves preserves the volume.
            def rotate(v):
                x, y, z, t, u, w = v
                return z, x, y, u, w, t

            assert b == rotate(a) and d == rotate(b)
            q, r = [tuple(value(s, n, k) for s in triple(c)) for k in range(2)]
            # The two successive differences are affine in the block count.
            assert any(
                y <= x and (v - u) <= y - x for x, y, u, v in zip(q, q[1:], r, r[1:])
            )

    # Even reporting the full quadratic polynomial in the block count for
    # two residues would not identify the price. The leading terms agree.
    data = {
        (s, n): (value(s, n, 0), value(s, n, 1)) for s in weights for n in range(1, 19)
    }
    for a, b in combinations(range(1, 19), 2):
        lookup = {}
        assert any(
            lookup.setdefault((data[s, a], data[s, b]), v) != v
            for s, v in weights.items()
        )
    table = {}
    for s, v in weights.items():
        sig = tuple(value(s, n, 0) for n in (2, 8, 10))
        assert table.setdefault(sig, v) == v
    assert len(table) == 39
    # Two different pairs of recorded marks at the same outlet.
    rows = [(0, 2, 1, 0), (0, 2, 1, 2), (0, 0, 1, 2), (1, 2, 1, 2)]
    assert [weights[s] for s in rows] == [2, 2, 2, 7]
    assert [tuple(value(s, n, 0) for n in (2, 8, 10)) for s in rows] == [
        (64, 831, 1359),
        (47, 896, 1511),
        (47, 831, 1359),
        (64, 896, 1511),
    ]
    t, v, w = triple(0)
    assert [(value(t, n, 0), value(v, n, 0), value(w, n, 0)) for n in (1, 2, 17)] == [
        (15, 15, 8),
        (32, 47, 47),
        (3692, 3944, 3692),
    ]
    print(
        "Nine circuits. 3,024 surveys. Fixed volume on two changes at both clocks for every positive budget."
    )
    print("Three areas recover all prices. Distinct inputs:", len(table))
    first, _, third = triple(0)
    print(
        "First minus third area numerators:",
        [value(first, n, 0) - value(third, n, 0) for n in range(1, 19)],
    )


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--acquire"]):
        raise SystemExit("Enable assertions. Use --acquire to repeat purchases.")
    if sys.argv[1:]:
        assert sha256(acquire()).hexdigest() == DIGEST
    check()
