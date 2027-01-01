"""Certify the memory cost, the least retiming and an outlet that predicts the rule."""

from gzip import decompress
from hashlib import sha256
import json
from itertools import accumulate, combinations
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
BOOK = run_path(str(HERE.parent / "check.py"))
SHORT = BOOK["GAPS"]
LONG = json.loads((HERE.parent / "returns/waits.json").read_bytes())
N, M = BOOK["N"], BOOK["M"]
STEP = BOOK["FIX"]["JUMP"] % M
PEAK = 159327

# Six earlier signs, with a leading zero allowed. Any two codes in this list
# require different waits on at least one of the two live signs.
ORIGINAL = (
    0,
    1,
    2,
    3,
    4,
    5,
    6,
    7,
    8,
    9,
    10,
    11,
    12,
    13,
    16,
    17,
    18,
    20,
    21,
    24,
    31,
    32,
    33,
    34,
    35,
    43,
    45,
    48,
    49,
    51,
    53,
    58,
    62,
    63,
)
# Other than these six sets, keep each six-sign prefix in its own class.
GROUPS = (
    (14, 22, 26, 28, 30, 37, 39, 42, 43, 46, 47, 50),
    (19, 25, 36, 38, 40, 41, 44, 45),
    (15, 23, 27, 29, 31),
    (55, 57, 59, 61, 63),
    (52, 54, 56, 58),
    (60, 62),
)


def choices(ids):
    """One byte per possible phase increment. Orbit order only matters later."""
    low = [[0] * 256 for _ in range(2)]
    high = [[0] * M for _ in range(2)]
    for x in ids:
        low[x % 2][x % 256] += 1
        high[x % 2][x] += 1
    ok = bytearray(M)
    assert len(ids) % 4 == 0
    target = len(ids) // 4
    for p in (0, 1):
        # Under a shift of parity p, entrants of parity p take the low test.
        small = list(accumulate(low[p] + low[p][:64], initial=0))
        large = list(accumulate(high[1 - p] + high[1 - p][: M // 4], initial=0))
        counts = [small[i + 64] - small[i] for i in range(256)]
        for d in range(p, M, 2):
            i = (M // 4 - d) % M
            ok[d] = counts[(64 - d) % 256] + large[i + M // 4] - large[i] == target
    return int.from_bytes(ok, "little")


DELAYED = (
    0,
    1,
    2,
    3,
    4,
    5,
    6,
    7,
    8,
    9,
    10,
    12,
    13,
    15,
    16,
    17,
    18,
    19,
    20,
    23,
    30,
    32,
    33,
    34,
    35,
    38,
    39,
    40,
    41,
    48,
    49,
    50,
    58,
)
POOLS = (
    (11, 14, 21, 25, 27, 29, 31, 42, 44, 46, 52, 54, 56, 58),
    (15, 43, 45, 47, 51, 53, 55, 57, 59, 61, 63),
    (24, 26, 28, 30),
    (50, 60, 62),
    (37, 38),
    (17, 36),
    (4, 22),
)
CHANGE = "010111"
assert int(CHANGE, 2) == 23


def build(gaps, witnesses, shared, minimum, size, peak):
    """Determine all waits for the live sign after each retained six-sign code."""
    rule = {h: g for h, g in gaps.items() if len(h) < 7}
    assert len(rule) == 127 and rule[""] == 0
    assert min(v for k, v in rule.items() if k) >= minimum
    groups = [[] for _ in range(128)]
    for start in range(M):
        s = start
        h = ""
        for _ in range(7):
            s = (s + rule[h] * STEP) % M
            positive = 64 <= s % 256 < 128 if s % 2 == 0 else M // 4 <= s < M // 2
            h += "1" if positive else "0"
        groups[int(h, 2)].append(s)
    for i, row in enumerate(groups):
        assert len(row) == 8 * 3 ** (7 - i.bit_count())
    good = [choices(row) for row in groups]
    assert len(set(witnesses)) == len(witnesses) == size
    for i, j in combinations(witnesses, 2):
        assert any(not (good[2 * i + c] & good[2 * j + c]) for c in (0, 1))
    classes = list(shared) + [
        (i,) for i in range(64) if all(i not in g for g in shared)
    ]
    assert sorted(i for g in classes for i in g) == list(range(64))
    assert len(classes) == size
    order = [(g * STEP) % M for g in range(minimum, M + minimum)]
    for g in classes:
        waits = []
        for c in (0, 1):
            mask = good[2 * g[0] + c]
            for i in g[1:]:
                mask &= good[2 * i + c]
            raw = mask.to_bytes(M, "little")
            wait = next(j for j, d in enumerate(order, minimum) if raw[d])
            waits.append(wait)
            for i in g:
                rule[format(2 * i + c, "07b")] = wait
        if len(g) > 1:
            print(g, waits, flush=True)
    assert (
        max(sum(rule[h[:j]] for j in range(1, 8)) for h in rule if len(h) == 7) == peak
    )
    return rule


def certify():
    assert STEP % 2 and M == 2**17
    first = build(SHORT, ORIGINAL, GROUPS, 1, 34, PEAK)
    large = build(LONG, DELAYED, POOLS, 1233, 33, 122257)
    assert min(N * 3 ** (6 - i.bit_count()) // 4**6 for i in DELAYED) == 1152
    assert 23 in DELAYED and large[CHANGE] == 1263
    small = build(
        {**LONG, CHANGE: 5013},
        tuple(i for i in DELAYED if i != 23),
        POOLS + ((12, 23),),
        1233,
        32,
        122257,
    )
    assert {h for h in large if small[h] != large[h]} == {
        CHANGE,
        CHANGE + "0",
        CHANGE + "1",
    }
    assert all(large[CHANGE + c] == 1335 and small[CHANGE + c] == 8849 for c in "01")
    return first, large, small


def replay(outlet, rule):
    lookup = [0] + [rule[bin(i)[3:]] for i in range(1, 256)]
    counts = [0] * 256
    positive = bytes(int(u.bit_count() % 2 == 0) for u in range(16))
    for start in range(N):
        idx = start
        h = 1
        for _ in range(8):
            idx += lookup[h]
            h = 2 * h + positive[outlet[idx]]
        counts[h - 256] += 1
    assert all(n == 8 * 3 ** (8 - i.bit_count()) for i, n in enumerate(counts))


def control(u, v, large, small):
    offsets = [sum(large[CHANGE[:k]] for k in range(j + 1)) for j in range(6)]
    assert offsets == [0, 1233, 2609, 3848, 5134, 6553]
    both = []
    for r in (large, small):
        seventh = offsets[-1] + r[CHANGE]
        eighth = seventh + r[CHANGE + "0"]
        both.append((seventh, eighth))
    (a, b), (c, d) = both
    assert both == [(7816, 9151), (11566, 20415)]
    straight = switched = selected = negatives = 0
    for start in range(N):
        for j, delta in enumerate(offsets):
            if j != 3 and (u[start + delta].bit_count() % 2 == 0) != int(CHANGE[j]):
                break
        else:
            fourth = start + offsets[3]
            if u[fourth].bit_count() % 2 == 0:
                straight += 1
                assert u[start + a] == u[start + c] and u[start + b] == u[start + d]
                assert (v[start + a] ^ v[start + c]) == 4
                negatives += (v[start + a] >> 2) & 1
            hybrid = (u[fourth] & 11) | (v[fourth] & 4)
            if hybrid.bit_count() % 2 == 0:
                switched += 1
                if all(not (u[start + offsets[j]] & 4) for j in (0, 2, 4)):
                    selected += 1
                    assert u[start + a] & 4 and not (u[start + c] & 4)
    assert (straight, negatives, switched, selected) == (1152, 576, 4048, 280)
    print(
        "Identical U on",
        straight,
        "retimed starts. C distinguishes the controllers on",
        selected,
        flush=True,
    )


def main():
    rules = certify()
    native, _ = run_path(str(BOOK["STREAM"].parent / "read.py"))["archive"]()
    table = BOOK["FIX"]["SOURCE"]["table"](native, 1, 0)
    raw = decompress((HERE.parent / "long.json.gz").read_bytes())
    assert sha256(raw).hexdigest() == BOOK["LONG"]
    rows = json.loads(raw)
    assert len(rows) == 4
    for row in rows:
        phases = BOOK["READER"]["marks"](row, extra=PEAK, deposit=1_760_000)
        assert len(phases) == N + PEAK and len(set(phases[:N])) == N
        words = [(p >> (10 if p & 1 else 1)) & 511 for p in phases]
        u, v = (bytes(table[w][k] for w in words) for k in (0, 1))
        for rule in rules:
            replay(u, rule)
        control(u, v, *rules[1:])


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
