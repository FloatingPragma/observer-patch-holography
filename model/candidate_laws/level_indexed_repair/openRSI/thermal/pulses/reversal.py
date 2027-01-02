"""Mixed pulse archive and a separate two-donor deduction, all order tests only."""

from itertools import product
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
R = run_path(str(HERE.parent / "rate_transfer.py"))
S, D = R["S"], R["D"]
H = (2, 0, 2, 0, 2, 0, 0, 2)
A, B = (3, 10, 10), (10, 10, 3)
TAIL = (3,) * 19 + (10,) * 18
METERS = (21, 38)


def signs(words, reverse):
    # Only signed order and the contact match. No admission number or service date.
    return R["ticks"]([w.hex() for w in words.values()], reverse, METERS)


def work(u, word, reverse):
    assert len(word) % 2 == 0
    t = [0]
    for a, b in zip(word[::2], word[1::2], strict=True):
        assert a >= 3 and b < 3
        v = S["SLOTS"][reverse, u][a - 3]
        t.append(t[-1] + (4 if v in METERS else 1))
    return t


def archive():
    data = R["read"](
        HERE / "records.json.gz",
        "196386d8e023be701743cd8c8db9069e82018f66969e969b2826a74fbf356363",
    )
    checked = []
    for key, *cases in data:
        if key[3] != 1:
            continue
        rev = key[0]
        program, grouped, _, raw = cases[0]
        assert program == [3, 10, 10, 10, 10] and not grouped
        words = dict(zip(D, map(bytes.fromhex, raw), strict=True))
        left, right = signs(words, rev)
        assert (18, 23) in left and (99, 125) in right
        for u, i, j, a, b in ((21, 18, 99, 39, 222), (38, 23, 125, 41, 224)):
            w = words[u]
            t = work(u, w, rev)
            assert (t[i], t[j]) == (a, b)
            # Include the next posted door, fixed before the receipt.
            assert w[2 * i - 30 : 2 * i] == w[2 * j - 30 : 2 * j]
        checked.append(rev)
    assert sorted(checked) == [False, True]
    print("Archive: repeated 15-payer suffixes, opposite orders, both priorities")


def books(start, grants, rev=False):
    hand = dict(zip(D, start, strict=True))
    words = {u: bytearray() for u in D}
    for v in grants:
        for u, w in S["pay"](hand, v, rev).items():
            words[u].extend(w)
    return tuple(hand.values()), words


def minimal():
    # At two equal-budget singles with the same donor counts only a swap matters.
    n = equal = both = 0
    for h in product(range(3), repeat=8):
        if not S["cleared"](h):
            continue
        n += 1
        a, b = (books(h, g)[1] for g in ((3, 10), (10, 3)))
        if any(a[u] != b[u] for u in METERS):
            continue
        equal += 1
        if not all(a[u] for u in METERS):
            continue
        both += 1
        la, ra = signs(a, False)
        lb, rb = signs(b, False)
        for earlier, later in ((la, rb), (lb, ra)):
            # Include earlier sources and later destinations by local order.
            assert not any(i >= k and j <= m for i, j in earlier for k, m in later)
    assert (n, equal, both) == (2080, 2035, 441)
    print("Two-purchase starts, identical meter books, both active:", n, equal, both)


def carry(start, grants, known):
    """Follow the unique surplus. Keep only 40's component of the delivered marks."""
    hand = dict(zip(D, start, strict=True))
    mark = known.copy()
    events, at21 = [], []
    for u in grants:
        while u:
            v = D[u][hand[u]]
            hand[u] = (hand[u] + 1) % 3
            if v == 40:
                mark[v] += 1
            elif v:
                mark[v] = max(mark[v], mark[u])
            if v in METERS:
                events.append(v)
                if v == 21:
                    at21.append(mark[v])
            u = v
    return tuple(hand.values()), mark, events, at21


def dates(events, x, y, bit, e):
    # Four times the dates, e in quarter units. Only the first reading uses the bit.
    at = {u: 0 for u in METERS}
    result = [0]
    for u in events:
        at[u] += 1
        i = at[u]
        if u == 21:
            extra = int(i == 1 and bit) - int(i in (5, 7))
            result.append(4 * x[i] - 2 + extra * e)
        else:
            extra = int(i in (4, 6)) - int(i == 1)
            result.append(4 * y[i] + extra * e)
    assert at == {21: 9, 38: 9} and result[-1] == 72
    return result


def correction():
    for c, start in enumerate(S["START"]):
        prefix = (3,) * (20 - c) + (10,) * (6 + c)
        assert books(start, prefix)[0] == H
        for old in (-1, 0):
            init = {u: old if u != 40 else 0 for u in D}
            state, base, _, history = carry(start, prefix, init)
            assert state == H and history[-1] == 1
            assert base == {u: 3 if u == 40 else 1 for u in D}

    # Induction at a block boundary in units relative to 21's latest 40 count.
    for arm in (A, B):
        for old in (-3, 0):
            init = dict.fromkeys(D, 0)
            init[40], init[19] = 2, old
            state, end, events, marks = carry(H, arm + TAIL, init)
            assert state == H
            assert tuple(end.values()) == (3, 6, 6, 6, 6, 6, 6, 8)
            assert marks == [0 if arm == A else 3] + [3] * 6 + [6] * 2
            bit = marks[0] > init[21]
            _, w = books(H, arm + TAIL)
            x, y = (work(u, w[u], False) for u in METERS)
            assert (x[7], y[6]) == (13, 12)
            assert (7, 6) in signs(w, False)[0]
            # Strict on the open interval since all gaps are affine.
            lo, hi = (dates(events, x, y, bit, e) for e in (1, 2))
            assert all(
                a <= b and c <= d and (a < b or c < d)
                for a, b, c, d in zip(lo, lo[1:], hi, hi[1:])
            )
            wrong = [dates(events, x, y, not bit, e) for e in (1, 2)]
            assert sum(t[1] - t[2] for t in wrong) > 0  # midpoint e = 3/8
    print("One carried bit: strict serial order for 1/4 < e < 1/2")


def native_marks():
    runs = R["read"](
        HERE / "reversal.json.gz",
        "b6e957035266c4fadc84b29f4048e29e30dfedf5ba6e42f9615439e24c734d2f",
    )
    assert [k for k, *_ in runs] == [
        [rev, 0, 0, c, 113, 118] for rev in (False, True) for c in (0, 1)
    ]
    for key, first, second in runs:
        c = key[3]
        start = S["START"][c]
        prefix = (3,) * (20 - c) + (10,) * (6 + c)
        for arms, (observed, marks) in zip(
            ((A, B, A), (B, A, B)), (first, second), strict=True
        ):
            program = prefix + sum((arm + TAIL for arm in arms), ())
            final, words = books(start, program, key[0])
            assert final == H and [b.hex() for b in words.values()] == observed
            assert len(marks) == len(words[21]) // 2
            assert marks[-28] == 1
            for i, arm in enumerate(arms):
                m = 1 + 6 * i
                got = marks[len(marks) - 27 + 9 * i : len(marks) - 18 + 9 * i]
                assert got == [m if arm == A else m + 3] + [m + 3] * 6 + [m + 6] * 2
        for u, x, y in zip(D, first[0], second[0], strict=True):
            if u not in (3, 10):
                assert x == y
    print("Native first-update bits and all 216 marks on the three blocks checked")


def check():
    native_marks()
    if not __debug__:
        raise SystemExit("Enable assertions")
    archive()
    minimal()
    for rev in (False, True):
        for first, second, size in (
            (A, B, 3),
            (A + TAIL, B + TAIL, 40),
            (A + TAIL + B + TAIL + A + TAIL, B + TAIL + A + TAIL + B + TAIL, 120),
        ):
            assert len(first) == len(second) == size
            a, p = books(H, first, rev)
            b, q = books(H, second, rev)
            assert a == b and (size == 3 or a == H)
            assert {u for u in D if p[u] != q[u]} == {3, 10}
            for i, w in enumerate((p, q)):
                tests = signs(w, rev)
                for j in range(3 if size == 120 else 1):
                    assert (1 + 9 * j,) * 2 in tests[(i + j) % 2]
                if size == 3 and not rev:
                    assert (w[21].hex(), w[38].hex()) == ("03020400", "04000401")
    print("First-receipt reversal, closed blocks and alternating orders checked")
    correction()


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    check()
