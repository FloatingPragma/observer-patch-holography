"""Reconstruct each posting, then read only the book at 4720. See PAID_RETURN.md."""

from collections import Counter, defaultdict
from gzip import decompress
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
B = 4720
DIGEST = "176d0b3feb9b6b888df27a30291919ca7e33f389ebe01edd0a1414f8842e551c"
R = run_path(str(HERE / "relay_pair.py"))
N = run_path(str(HERE / "nested_gaps.py"))


def replay(links, initial, sink, slots, home, when, n, delay=False):
    # Surpluses occupy one side at a time, including after the extra grant.
    active = {home: 1}
    doors = {}
    words = defaultdict(list)
    receipts = 0
    paid = False
    wait = 0
    while active or not paid:
        if not active:
            assert when == 0
            active, paid = {B: n}, True
        incoming = defaultdict(list)
        assert 0 < sum(active.values()) <= 3
        for u, amount in active.items():
            d = doors.get(u, initial[u])
            for _ in range(amount):
                v = links[u][d]
                words[u].append(d)
                d = (d + 1) % 3
                if v != sink:
                    assert v not in active
                    incoming[v].append(u)
            doors[u] = d
        active = {v: len(payers) for v, payers in incoming.items()}
        for v, payers in incoming.items():
            words[v].extend(sorted(3 + slots[v].index(u) for u in payers))
        receipts += active.get(B, 0)
        if wait:
            wait -= 1
            if not wait:
                active[B] = active.get(B, 0) + n
        if when and receipts == when and not paid:
            assert active == {B: 1}
            if delay:
                # B first serves the original unit alone. The grant at
                # that issue can join payments on B's next service.
                wait = 2
            else:
                active[B] += n
            paid = True
    assert wait == 0
    return dict(words)


def check():
    sink, links, hand, book = N["read"]()
    initial = {u: (hand[u] + sum(book[u][:3])) % 3 for u in links}
    paths = R["selection"](links, hand, book, sink)
    matched = N["filtered"](paths)
    assert len(paths) == 43 and len(matched) == 28
    original = decompress((HERE / "relay_pair.json.gz").read_bytes())
    assert sha256(original).hexdigest() == R["DIGEST"]
    raw = decompress((HERE / "paid_return.json.gz").read_bytes())
    assert sha256(raw).hexdigest() == DIGEST
    records = json.loads(raw)
    assert [r for r, _ in records] == [False, True]
    expect = {(h, j, 1) for h in paths for j in (0, 2, 3, 4, 5)}
    expect.update((h, j, 2) for h in (4505, 4716) for j in (0, 2))
    expect.update((h, j, 1) for h in (3142, 5873) for j in (1, 6))
    for (rev, trials), unpaid in zip(records, json.loads(original), strict=True):
        slots = {
            u: sorted((v for v in links[u] if v != sink), reverse=rev) for u in links
        }
        old = {h: {u: (bytes.fromhex(w), a) for u, w, a in row} for h, row in unpaid}
        assert old.keys() == paths.keys()
        yes = {
            h for h, p in paths.items() if 3502 in p or 5162 in N["pay"](p, 4937)[:2]
        }
        assert len(yes) == 16
        assert len(trials) == len(expect) == 223
        assert {(h, j, n) for h, j, n, _, _ in trials} == expect
        tape, counts = {}, {}
        for h, j, n, cut, suffix in trials:
            assert cut == (2 * j - 1 if j else 2 * paths[h].count(B))
            words = {u: bytes.fromhex(w) for u, w in suffix}
            assert list(words) == sorted(words) and len(words) == len(suffix)
            assert all(k // 8 == 31 for w in words.values() for k in w)
            directions = {u: [k % 8 for k in w] for u, w in words.items()}
            assert replay(links, initial, sink, slots, h, j, n) == directions, (h, j, n)
            totals = {
                u: (Counter(w), tuple(x for x in w if x < 3))
                for u, w in directions.items()
            }
            assert counts.setdefault((h, n), totals) == totals
            before = old[h][B][0]
            w = words[B]
            assert w[:cut] == before[:cut]
            assert sum(k % 8 < 3 for k in w[cut : cut + n + bool(j)]) == n + bool(j)
            tape[h, j, n] = w
        readout(tape, old, paths, matched, slots[B], yes, rev)
        for j, panel, q in ((2, paths, 4), (4, matched, 5)):
            changes = []
            diff = []
            shift = Counter()
            for h in panel:
                n = 2 if j == 2 and N["pay"](paths[h], B)[0] == 4505 else 1
                initial_book = [k % 8 for k in tape[h, j, n]]
                later = replay(links, initial, sink, slots, h, j, n, delay=True)[B]
                a, b = [
                    tuple(slots[B][k - 3] for k in w if k >= 3)[q - 1]
                    for w in (initial_book, later)
                ]
                # The first issue and all earlier entries are untouched.
                assert initial_book[: 2 * j] == later[: 2 * j]
                if j == 2:
                    for w in (initial_book, later):
                        first, _, _, fourth = tuple(
                            slots[B][k - 3] for k in w if k >= 3
                        )[:4]
                        adjacent = first == 4505 and min(w[6], w[7]) >= 3
                        assert (fourth == 4505 or adjacent) == (h in yes)
                if initial_book != later:
                    diff.append(h)
                if a != b:
                    changes.append(h)
                shift[a, b] += 1
            if j == 2:
                assert sorted(diff) == [4298, 4513, 4716, 4941, 4947, 5162, 5393]
                assert sorted(changes) == ([4298, 4513] if rev else [4716, 4947])
            else:
                assert diff == [4501] and not changes
            print("Delayed admission", j, shift, changes, len(diff))
        print("Reverse priority", rev, "paid histories", len(tape))


def readout(tape, old, paths, matched, slots, yes, rev):
    def pay(w):
        return tuple(slots[k % 8 - 3] for k in w if k % 8 >= 3)

    def overlap(u, v, j, n=1):
        a, b = tape[u, j, n], tape[v, j, n]
        limit = min(len(a), len(b))
        return a[:limit] == b[:limit]

    # The first two reporter marks can already identify nine Y cases
    # before the grant. On the other 19 even complete deliveries agree.
    marks = Counter(
        (tuple(old[h][B][1][0][2:4]), N["order"](paths[h])) for h in matched
    )
    assert marks == {
        ((2192, 1874), N["Y"]): 4,
        ((2187, 1868), N["Y"]): 5,
        ((2196, 1876), N["X"]): 5,
        ((2196, 1876), N["Y"]): 14,
    }
    assert all(
        old[h][u] == old[3142][u]
        for h in matched
        if old[h][B][1][0][2:4] == [2196, 1876]
        for u in (N["A"], B)
    )
    fourth = Counter()
    for h in paths:
        first = pay(tape[h, 2, 1])[0]
        assert first in (4505, 4509)
        assert (first == 4505) == (h in (4505, 4716))
        n = 2 if first == 4505 else 1
        w = tape[h, 2, n]
        assert w[:3] == tape[h, 2, 1][:3]
        v = pay(w)[3]
        assert (v == 4505) == (h in yes)
        fourth[first, v] += 1
        # A different budget if a reader can inspect packets before discard.
        unit = pay(tape[h, 2, 1])
        if first == 4505:
            mark = old[h][B][1][0][2]
            assert mark in (2187, 2192)
            assert (mark == 2192) == (h in yes)
        else:
            assert (unit[3] == 4505) == (h in yes)
    assert fourth == {
        (4509, 4509): 16 + rev,
        (4509, 4505): 15,
        (4509, 4941): 10 - rev,
        (4505, 4941): 1,
        (4505, 4505): 1,
    }
    assert old[4716][B][0] == old[4505][B][0] and len(old[4716][B][0]) == 12
    assert tape[3142, 2, 1][:7] == tape[5873, 2, 1][:7]
    assert tape[3142, 2, 1][7] != tape[5873, 2, 1][7]
    assert {tape[h, 4, 1][:9] for h in matched} == {tape[3142, 4, 1][:9]}
    print("First and fourth", fourth)
    assert 4716 in yes and 4505 not in yes
    assert overlap(4505, 4716, 2)
    assert 3142 in yes and 3323 not in yes and 5873 not in yes
    assert overlap(3142, 3323, 3)
    assert old[3142][B] == old[3323][B] == old[5873][B]
    for j in (0, 5, 6):
        assert overlap(3142, 5873, j)
    order = Counter()
    for h, p in matched.items():
        label = N["order"](p)
        v = pay(tape[h, 4, 1])[4]
        assert v == (4941 if label == N["X"] else 4505)
        order[label] += 1
    assert order == {N["X"]: 5, N["Y"]: 23}
    # All four combinations occur with identical unperturbed endpoint inputs.
    assert [
        (h in yes, N["order"](paths[h]) == N["X"]) for h in (3142, 3323, 6114, 5873)
    ] == [(True, False), (False, False), (True, True), (False, True)]
    for h in (3323, 6114, 5873):
        for u in (N["A"], B):
            assert old[h][u] == old[3142][u]
    print("Fifth payer, merged order", order)
    assert pay(tape[3142, 4, 1])[4:6] == (4505, 4941)
    assert pay(tape[5873, 4, 1])[4:6] == (4941, 4505)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    check()
