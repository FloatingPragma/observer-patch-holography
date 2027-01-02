"""What the work prices can depend on when both reserves still pay in full."""

from collections import Counter
from gzip import decompress
from hashlib import sha256
from itertools import combinations_with_replacement, product
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
T = run_path(str(HERE / "read.py"))
D, V, X = T["D"], T["V"], T["X"]
PREPS = ((), (34,), (37,), (34, 37))
BUDGETS = (
    (68, 7),
    (74, 1),
    (70, 5),
    (0, 0),
    (46, 1),
    (68, 1),
    (45, 2),
    (67, 2),
    (85, 2),
    (44, 3),
    (78, 3),
)


def release(h, u):
    h = h.copy()
    while u != 38:
        v = D[u][h[u]]
        h[u] = (h[u] + 1) % 3
        u = v
    return h


def prepare(h, program):
    for u in program:
        h = release(h, u)
    return h


def wins(h):
    h = h.copy()
    left = right = 0
    v = 26
    while v != 38:
        u = D[v][h[v]]
        h[v] = (h[v] + 1) % 3
        v = u
        left += v == 13
        right += v == 16
    return min(left, right) >= 3


def bid(h, limit=2):
    for n in range(limit + 1):
        for p in combinations_with_replacement(V, n):
            if wins(prepare(h, p)):
                return p
    return None


def bounded(h):
    first = [release(h, v) for v in V]
    if wins(h):
        return 0
    if any(wins(g) for g in first):
        return 1
    if any(wins(release(g, v)) for u, g in enumerate(first) for v in range(u, 38)):
        return 2
    return 3  # more than two, no upper bound in this search


def gate(h):
    return all(D[v][h[v]] == u for v, u in ((34, 38), (37, 38), (18, 11)))


def orbit(h0):
    reps = {}
    h = h0
    for b in range(6):
        for a in range(162):
            reps[a, b] = h
            h = release(h, 0)
        assert h == reps[0, b]
        h = release(h, 1)
    assert len(set(tuple(x) for x in reps.values())) == 972
    # Verify the quotient and each of its two transitions directly.
    for (a, b), g in reps.items():
        assert release(g, 0) == reps[(a + 1) % 162, b]
        assert release(g, 1) == reps[(a - 6 * ((b + 1) // 6)) % 162, (b + 1) % 6]
    return reps


def controls(reps):
    selected = []
    for pair, h in reps.items():
        for v in range(2, 38):
            g = release(h, v)
            if not gate(g) or bounded(g) != 2 or bounded(release(g, 34)) != 1:
                continue
            B = release(g, 37)
            selected.append((pair, v, bounded(B), bounded(release(B, 34))))
    return selected


def survey(reps):
    rate = {}
    for key, h in reps.items():
        rate[key] = [bounded(prepare(h, p)) for p in PREPS]
    assert [
        sum(row[:k] == [2, 1, 1, 0][:k] for row in rate.values()) for k in range(1, 5)
    ] == [357, 107, 41, 33]
    assert [sum(row[i] == 0 for row in rate.values()) for i in range(4)] == [
        43,
        34,
        55,
        51,
    ]
    assert Counter(r[-1] for r in rate.values() if r[:3] == [2, 1, 1]) == {
        0: 33,
        1: 2,
        3: 6,
    }
    filtered = [
        q
        for q, h in reps.items()
        if rate[q][:2] == [2, 1] and h[34] == 1 and h[37] == 1
    ]
    assert set(filtered) == set(BUDGETS[3:])
    for q in filtered:
        assert tuple(rate[q][2:]) == ((1, 0) if gate(reps[q]) else (2, 1))
    assert sum(gate(reps[q]) for q in filtered) == 5
    return rate


def native(reps, rate):
    raw = decompress((HERE / "balance.json.gz").read_bytes())
    assert (
        sha256(raw).hexdigest()
        == "098d430268c4c795524d1831334dceed0d7aa11d57572c0e1ed70439a185e037"
    )
    common = {}
    prices = {}
    for (m, n, flag, cold, panel), (flip, (x, y)) in zip(
        json.loads(raw), product((False, True), BUDGETS), strict=True
    ):
        assert (flag, m, n) == (flip, x, y)
        slots, h0, lane = X["initial"](1744, flag, cold)
        key = (m - 6 * (n // 6)) % 162, n % 6
        assert reps[key] == prepare(h0, [0] * m + [1] * n)
        for (prep, (setup, prefix, finish), bids, win_page), p in zip(
            panel, PREPS, strict=True
        ):
            assert tuple(prep) == p
            h, steps, _ = X["RUN"](D, slots, h0, prep)
            assert setup == [q for _, q in steps]
            before, after = T["window"](
                h, slots, steps[-1][0] if steps else lane, True, (m, n)
            )
            assert json.loads(json.dumps([before, after])) == [prefix, finish]
            assert common.setdefault((flag, p), prefix) == prefix
            assert T["outcome"](T["read"](before, slots)) == (
                (int(34 in p), int(37 in p)),
                True,
                True,
            )
            last, tail, probe = finish
            # Read the end of the last paid turn from recorded contacts.
            doors = []
            for v in V:
                written = bytes.fromhex(last[str(v)] + tail.get(str(v), ""))
                prev = next(z for z in reversed(written) if z < 251)
                doors.append((prev - 248 + 1) % 3)
            assert doors == prepare(reps[key], p)
            assert tuple(bids) == bid(doors, len(bids))
            assert X["RUN"](D, slots, doors, bids + [26])[1][-1][1] == win_page
            assert min(T["T"]["count"](win_page)) >= 3
            if (m, n) in BUDGETS[:2] and len(p) < 2:
                assert X["RUN"](D, slots, doors, [26])[2][0] == [26, 25, 32, 38]
            if len(p) == 2 and (m, n) in BUDGETS[:3]:
                assert (
                    T["T"]["count"](probe)
                    == {(68, 7): (3, 1), (74, 1): (3, 3), (70, 5): (3, 2)}[m, n]
                )
            assert prices.setdefault(((m, n), p), len(bids)) == len(bids)
            assert min(3, len(bids)) == rate[key][PREPS.index(p)]
    assert [prices[q, PREPS[3]] for q in BUDGETS[:3]] == [4, 0, 1]
    print("Prices", [[prices[q, p] for p in PREPS] for q in BUDGETS])


def strong(h):
    # Independent evidence available on blank and A only. Each listener
    # must independently rule out one bid on blank, and zero on A.
    def count(hand, v):
        r = [0, 0]
        h = hand.copy()
        while v != 38:
            u = D[v][h[v]]
            h[v] = (h[v] + 1) % 3
            v = u
            r[0] += v == 13
            r[1] += v == 16
        return r

    if max(count(release(h, 34), 26)) >= 3:
        return 0
    weak = True
    for u in V:
        trial = count(release(h, u), 26)
        if max(trial) >= 3:
            return 0
        if max(x + y for x, y in zip(count(h, u), trial)) >= 3:
            weak = False
    return 1 if not weak else 2


def delayed():
    raw = decompress((HERE / "late.json.gz").read_bytes())
    assert (
        sha256(raw).hexdigest()
        == "61596c67568d4a8f2102dfef6b7b3b3f30fd940f16c2fa0d783f6a43a04bfef5"
    )
    base = T["L"]["archive"]()
    histories = {}
    first74 = {}
    for record, (flip, m) in zip(
        json.loads(raw), product((False, True), (68, 70, 73, 74)), strict=True
    ):
        flag, n, funds, last, first, second, content = record
        assert flag == flip and m == n
        assert (
            len(funds) == 74
            and len(last) == 1
            and sorted(funds + last) == [0] * m + [1] * (75 - m)
        )
        setup, prefix, pages, restore, post = content
        assert histories.setdefault(flag, content[:4]) == content[:4]
        if m >= 73:
            assert first74.setdefault(flag, (funds, post[0])) == (funds, post[0])
        slots, h, lane = X["initial"](1744, flag, base[flag][1])
        ready, steps, _ = X["RUN"](D, slots, h, [34, 37])
        assert setup == [z for _, z in steps]
        r, after = T["window"](
            ready,
            slots,
            steps[-1][0],
            True,
            follow=[funds, last] + [[v] for v in first + [26] + second + [26]],
        )
        assert json.loads(json.dumps([r, after[0], after[1]])) == [
            prefix,
            pages,
            restore,
        ]
        assert T["outcome"](T["read"](r, slots)) == ((1, 1), True, True)
        assert after[2] == post
        g = prepare(ready, funds + last)
        assert (len(first), len(second)) == {
            68: (4, 3),
            70: (1, 2),
            73: (4, 2),
            74: (0, 3),
        }[m]
        for bids in (first, second):
            assert tuple(bids) == bid(g, len(bids))
            g = prepare(g, bids)
            assert wins(g)
            g = release(g, 26)
        print("Delayed", flag, m, first, second)


def check():
    h0 = next(row[2] for row in T["cases"]() if row[0] == 1744)
    reps = orbit(h0)
    rate = survey(reps)
    native(reps, rate)
    rows = controls(reps)
    assert len(rows) == 179 and sum((x, y) == (1, 0) for _, _, x, y in rows) == 159
    robust = [
        (key, u, x, y) for key, u, x, y in rows if strong(release(reps[key], u)) == 2
    ]
    assert len(robust) == 70 and sum((x, y) == (1, 0) for _, _, x, y in robust) == 59
    assert ((68, 0), 25, 3, 3) in robust
    assert {q for q in BUDGETS[3:] if strong(reps[q]) == 2} == {
        (0, 0),
        (67, 2),
        (68, 1),
    }
    delayed()


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
