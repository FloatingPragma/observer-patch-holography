"""A late question at B and a single recorded issue at source observer 0."""

from gzip import decompress
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent.parent
DELAY = HERE / "returns/waits.json"
ADAPT = run_path(str(HERE / "check.py"))
READER = ADAPT["READER"]
STREAM = ADAPT["STREAM"]
FIRST, N = READER["FIRST"], READER["N"]
SHORT = ADAPT["GAPS"]
LONG = json.loads(DELAY.read_text())
POS = bytes(int(k.bit_count() % 2 == 0) for k in range(16))
EXPECTED = {
    2: ((48941, 242688, 45284), (228225, 58080, 53398)),
    202: ((49888, 242688, 46236), (229330, 58080, 53448)),
}
# (start, chosen receipt from 7 at 0, last issue at 0, mask on D's U)
EXAMPLES = {
    2: ((818, (1426, 1, 3), (960, 2, 7)), (800, (4748, 0, 7), (4648, 2, 3))),
    202: ((818, (1426, 0, 7), (960, 1, 3)), (800, (4648, 1, 3), (4649, 0, 7))),
}


def first_sign():
    # The first gap that can change uses sign 2. The sign at trial 1
    # cannot affect selection until the fourth or fifth reading.
    for rule, depth in ((SHORT, 2), (LONG, 3)):
        for size in range(1, depth):
            assert len({gap for h, gap in rule.items() if len(h) == size}) == 1
        entries = {h: g for h, g in rule.items() if len(h) == depth}
        assert len(set(entries.values())) > 1
        assert all(g == rule[str(1 - int(h[0])) + h[1:]] for h, g in entries.items())
        assert all(
            g != rule[h[0] + str(1 - int(h[1])) + h[2:]] for h, g in entries.items()
        )
        assert rule["0" * (depth + 1)] != rule["1" + "0" * depth]
    assert SHORT["0"] == 1 and SHORT["00"] == 607 and SHORT["01"] == 141
    assert LONG["0"] == 1233 and LONG["00"] == 1376
    assert [LONG["0" + h] for h in ("00", "01", "10", "11")] == [1339, 1239, 1239, 1240]


def reports(row, deposit, last_mark, table):
    # Reuse the published causal-prefix accounting, only up to last_mark.
    phases = READER["marks"](row, extra=last_mark - FIRST + 1 - N, deposit=deposit)
    assert len(phases) == last_mark - FIRST + 1
    us = bytearray()
    changed = bytearray()
    for s in phases:
        word = (s >> (10 if s & 1 else 1)) & 511
        u, v, _ = table[word]
        us.append(u)
        changed.append((u & 13) | (v & 2))  # B's straight V replaces B's U
    previous = bytearray()
    from_seven = row["order"][0].index(7) + 3
    mark = 0
    door = None
    for entry in bytes.fromhex(row["words"][0]):
        if entry < 3:
            door = entry
        elif entry == from_seven:
            mark += 1
            if mark >= FIRST:
                assert door is not None
                previous.append(door)
            if mark == last_mark:
                break
    assert len(previous) == len(phases)
    return us, changed, previous


def trial(start, data, rule, depth, change):
    us, changed, previous = data
    history = ""
    at = start - FIRST
    for j in range(1, depth + 1):
        at += rule[history]
        u = (changed if j == change else us)[at]
        if j == depth:
            return FIRST + at, previous[at], 7 if u & 8 else 3
        history += str(POS[u])
    raise AssertionError


def witnesses(rows, table, deposit):
    common = [set(range(FIRST, 819)), set(range(FIRST, 801))]
    for row in rows:
        data = reports(
            row, deposit, FIRST + N - 1 + 3948 if deposit == 1_760_000 else 4800, table
        )
        level = row["level"]
        for i, rule in enumerate((SHORT, LONG)):
            depth = i + 3
            changed = set()
            for j in common[i]:
                a, b = (trial(j, data, rule, depth, ch) for ch in (0, 2))
                if a[1] != b[1] and a[2] != b[2]:
                    changed.add(j)
            common[i] &= changed
            j, a, b = EXAMPLES[level][i]
            assert trial(j, data, rule, depth, 0) == a
            assert trial(j, data, rule, depth, 2) == b
        if deposit == 1_760_000:
            census(data, level)
    assert common == [{818}, {800}]


def census(data, level):
    us, changed, previous = data
    # All unaltered first three readings on one U outlet have the same
    # joint law as at fixed offsets 0,1,608.
    local = [[0] * 8 for _ in range(4)]
    fixed = [[0] * 8 for _ in range(4)]
    fourth = [0] * 4
    totals = [[0] * 3 for _ in range(2)]
    fourth_long = 0
    one_changed = [0, 0]
    second_rules = [SHORT["00"], SHORT["01"]]
    third_rules = [LONG["0" + h] for h in ("00", "01", "10", "11")]
    next_short = [SHORT[format(k, "03b")] for k in range(8)]
    for i in range(N):
        a = us[i]
        b = us[i + 1]
        first = i + 1 + second_rules[POS[b]]
        second = i + 1 + second_rules[POS[changed[i + 1]]]
        c = us[first]
        d = us[first + next_short[4 * POS[a] + 2 * POS[b] + POS[c]]]
        for k in range(4):
            pair = ((a >> k & 1) << 2) + ((b >> k & 1) << 1)
            local[k][pair + (c >> k & 1)] += 1
            fixed[k][pair + (us[i + 608] >> k & 1)] += 1
            fourth[k] += d >> k & 1
        current = i + 2609
        last = POS[us[current]]
        early = current + third_rules[2 * POS[us[i + 1233]] + last]
        late = current + third_rules[2 * POS[changed[i + 1233]] + last]
        fourth_long += us[early] >> 1 & 1
        for j, (x, y) in enumerate(((first, second), (early, late))):
            one_changed[j] += x != y
            different = previous[x] != previous[y]
            visible = bool((us[x] ^ us[y]) & 8)
            totals[j][0] += different
            totals[j][1] += visible
            totals[j][2] += different and visible
    assert one_changed == [N // 2, N // 2]
    assert tuple(map(tuple, totals)) == EXPECTED[level]
    assert local == fixed and sum(local[0][j] for j in (0, 2, 5, 7)) == 361472
    assert fourth == [262144, 258560, 261632, 262144] and fourth_long == 270336
    print("Last issue changes, D changes, both", totals, flush=True)


def main():
    first_sign()
    native, _ = run_path(str(STREAM.parent / "read.py"))["archive"]()
    table = ADAPT["FIX"]["SOURCE"]["table"](native, 1, 0)
    for path, digest, deposit in (
        (STREAM / "books.json.gz", READER["DIGEST"], 1_340_000),
        (HERE / "long.json.gz", ADAPT["LONG"], 1_760_000),
    ):
        raw = decompress(path.read_bytes())
        assert sha256(raw).hexdigest() == digest
        rows = json.loads(raw)
        assert [(r["level"], r["reverse_priority"]) for r in rows] == [
            (k, b) for k in (2, 202) for b in (False, True)
        ]
        witnesses(rows, table, deposit)
        print("First common starts 818 and 800. Deposit", deposit, flush=True)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
