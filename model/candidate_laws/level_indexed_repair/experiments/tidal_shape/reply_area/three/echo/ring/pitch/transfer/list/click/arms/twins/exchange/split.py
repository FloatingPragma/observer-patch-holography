"""Two equally priced payment splits and the two arrival clocks."""

from collections import Counter, defaultdict
from itertools import groupby
from gzip import compress, decompress
from pathlib import Path
from hashlib import sha256
from runpy import run_path
from dataclasses import replace
import sys
import json

HERE = Path(__file__).resolve().parent
D = run_path(str(HERE / "panel.py"))
C, P, IDS = (D[k] for k in ("C", "P", "IDS"))
OUT = HERE / "split.json.gz"
SPLIT = ((2, 1), (1, 2))


def trial(key, single, amount, threshold=48):
    pr, pair, hand, first = key
    _, _, relay, other, *_ = D["outside"](pair)
    due = dict(zip((pair[1], other), amount, strict=True))
    doors = list(hand)
    stock = [
        int(u not in pair or u == single) + C["T"]["BUDGET"] * int(u in (19, 40))
        for u in IDS
    ]
    books = [bytearray() for u in IDS]
    slots = P["slots"](pr)
    credit = Counter()
    triggers = defaultdict(list)
    for step in range(2 * C["T"]["TURNS"]):
        pending = defaultdict(list)
        for i, u in enumerate(IDS):
            if (u - step - first) % 2:
                continue
            for _ in range(min(3, stock[i] - 1)):
                v = P["NEAR"][i][doors[i]]
                books[i].append(doors[i])
                stock[i] -= 1
                doors[i] = (doors[i] + 1) % 3
                if v != 42:
                    pending[v].append(u)
        for v, g in pending.items():
            i = IDS.index(v)
            stock[i] += len(g)
            books[i].extend(sorted(3 + slots[v].index(u) for u in g))
            if v in due and credit[v] < threshold <= credit[v] + len(g):
                stock[i] += due[v]
                triggers[step + 1].append((v, due[v], len(books[i])))
            credit[v] += len(g)
    assert sum(map(len, triggers.values())) == 2
    return tuple(map(bytes, books)), triggers


def take(M, base, idx, key, single, trigger, reverse):
    A, N = M["A"], M["N"]
    _, pair, hand, first = key
    h = base.hand.copy()
    s = base.stock.copy()
    for i, u in enumerate(IDS):
        h[idx[u]] = hand[i]
        s[idx[u]] = int(u not in pair)
    b = N["reserve"](N["Settlement"](replace(base, stock=s, hand=h)), [idx[single]])
    A["FUND"](b, [idx[single]], reverse=reverse)
    assert b.settled and not b.debit.any() and not b.credit.any()
    x, y = map(int, (idx[first], idx[59 - first]))
    n = C["T"]["BUDGET"]
    end = 2 * C["T"]["TURNS"]
    budget = {x: n, y: n}
    for g in trigger.values():
        for u, m, pos in g:
            budget[int(idx[u])] = m
    r = N["reserve"](b, budget)
    offset = (first - int(r.progress[0])) % 2
    A["FUND"](r, {x: n}, limit=1 + offset, reverse=reverse)
    assert r.debit[x] == 3 and not r.debit[y]
    at = 1
    paid = {y: n}
    for stop, g in [*trigger.items(), (end, [])]:
        A["FUND"](r, paid, limit=stop - at, reverse=reverse)
        at = stop
        paid = {}
        for u, m, pos in g:
            i = int(idx[u])
            w = r.words(i).tolist()
            assert len(w) == pos and w[-1] >= 3 and 48 <= r.credit[i] <= 49
            paid[i] = m
    for g in trigger.values():
        for u, m, pos in g:
            assert r.funding_log[int(idx[u]), pos] == (m,)
    assert not r.remaining and not r.settled and r.debit[x] == r.debit[y] == 480
    return [
        [r.words(idx[v]).tobytes().hex() for v in IDS],
        [r.front[j, : int(r.credit[idx[v]])].tolist() for j, v in enumerate((40, 19))],
    ]


def acquire():
    M = run_path(str(HERE / "pulse.py"))
    A = M["A"]["R"]
    for key in D["singles"]():
        a, idx = A["SWAP"](A["A"]["apparatus"](key[0]), 40, 19)
        for u in key[1]:
            for amount in SPLIT:
                b, trigger = trial(key, u, amount)
                args = M, a, idx, key, u, trigger
                row = take(*args, False)
                assert take(*args, True) == row and row[0] == [z.hex() for z in b]
                yield [
                    *key,
                    u,
                    amount,
                    sorted(t for g in trigger.values() for t in g),
                    *row,
                ]


SHA = "e646a4bebfa3e964fce62e5e798d0b8a9eb4290a55950d26e30571e79b7457e0"


def decode(key, b, r):
    pr, pair, _, _ = key
    home, _, relay, other, _, sponsor = D["outside"](pair)
    slot = P["slots"](pr)[relay]
    groups = groupby(b[IDS.index(relay)], key=lambda v: v >= 3)
    rows = []
    for flag, entries in groups:
        assert flag
        take = tuple(entries)
        flag, pay = next(groups, (False, ()))
        assert not flag
        assert take.count(3 + slot.index(sponsor)) == 1
        rows.append((take, tuple(pay)))
    assert len(rows) == 160
    sides = [
        tuple(t.count(3 + slot.index(u)) for t, _ in rows) for u in (pair[1], other)
    ]
    h, z = C["stamps"](b, r)
    if home == 40:
        h, z = [[(t, j, i) for t, i, j in side] for side in (z, h)]
    return sides, rows, C["answers"](h, z, 124)[2]


def first_gap(a, b):
    for j in range(1, 161):
        aa, bb = [sorted(row[:j] for row in w) for w in (a, b)]
        if aa != bb:
            return j, all(x != y for x in aa for y in bb)
    return 0, False


def read():
    raw = decompress(OUT.read_bytes())
    assert sha256(raw).hexdigest() == SHA
    data = json.loads(raw)
    table = {}
    for pr, pair, h, start, s, grant, marks, b, r in data:
        key = pr, tuple(pair), tuple(h), start
        words, trigger = trial(key, s, grant)
        assert b == [w.hex() for w in words] and r == C["reports"](pr, words)
        assert marks == sorted(list(t) for g in trigger.values() for t in g)
        label = key, s, tuple(grant)
        assert label not in table
        table[label] = decode(key, words, r)
    assert len(table) == 80
    gaps = Counter()
    for key in D["singles"]():
        branches = [[table[key, s, g] for g in SPLIT] for s in key[1]]
        start = branches[0][0][0][0][24:28].index(1)
        # Second side alone identifies the split, even without knowing the single.
        assert first_gap(
            *[[branch[g][0][1] for branch in branches] for g in range(2)]
        ) == (66 + start, True)
        for arm, group in enumerate(branches):
            for split, (xy, book, times) in enumerate(group):
                slot = []
                for side in xy:
                    assert sum(side[24:28]) == 1 and side[24:28].index(1) == start
                    assert side[24:44] == side[24:28] * 5
                    assert (
                        sum(side[124:128]) == 1 and side[124:144] == side[124:128] * 5
                    )
                    slot.append((side[124:128].index(1) - start) % 4)
                assert slot == [[[1, 2], [3, 0]], [[3, 2], [1, 0]]][arm][split]
                assert times == [[(5, 7), (7, 8)], [(5, 8), (8, 11)]][arm][split]
        for i in range(2):
            a, b = [[z[0][i] for z in side] for side in branches]
            assert sorted(x[69:] for x in a) == sorted(x[69:] for x in b)
            assert sorted(x[124:144] for x in a) == sorted(x[124:144] for x in b)
            assert (a[0][124:144] != b[0][124:144]) == (i == 0)
            assert first_gap(a, b) == (67 + start if i == 0 else 0, False)
        for include_issues in (False, True):
            a, b = [
                [(z[1] if include_issues else [g for g, t in z[1]]) for z in side]
                for side in branches
            ]
            assert first_gap(a, b) == (67 + start, False)
            assert all(x[: 68 + start] != y[: 68 + start] for x in a for y in b)
        gaps[67 + start, 68 + start] += 1
    assert gaps == {(67, 68): 4, (68, 69): 8, (69, 70): 8}
    print(
        "80 records, earliest distribution differences and complete separations", gaps
    )


def native():
    data = json.dumps(list(acquire()), separators=(",", ":")).encode()
    print("native", sha256(data).hexdigest())
    if "--record" in sys.argv:
        with OUT.open("xb") as f:
            f.write(compress(data, mtime=0))
    assert data == decompress(OUT.read_bytes())


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    if "--native" in sys.argv:
        native()
    read()
