"""Pair two local contacts after the first reading at 23 on the 1486 ring."""

from collections import Counter
from fractions import Fraction
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
ORDER = run_path(str(HERE / "order.py"))
SIX, PANEL = ORDER["SIX"], ORDER["PANEL"]
T, C, U = (SIX[key] for key in ("T", "C", "U"))
IDS, RING = SIX["IDS"], ORDER["RING"]
INF = 10**9


def contacts(row, plan):
    books = tuple(map(bytes.fromhex, row[7]))
    recv, sent = PANEL(row, plan)
    pairs = C["G"]["ROUTES"](row[0], books)
    dates, events, partner = [], [], {}
    for i, w in enumerate(books):
        dates.append([])
        rx, tx = iter(recv[i]), iter(sent[i])
        for j, op in enumerate(w):
            d = next(rx) if op >= 3 else next(tx)
            events.append((d, i, j))
            dates[-1].append(d)
        assert dates[-1] == sorted(dates[-1])
    for i, line in enumerate(pairs):
        for j, a, b in line:
            assert books[i][j] >= 3 and books[a][b] < 3
            assert (i, j) not in partner and (a, b) not in partner
            partner[i, j] = (a, b)
            partner[a, b] = (i, j)
            assert dates[i][j] == dates[a][b] + 1
    return books, dates, partner, sorted(events)


def boundaries(books, events, partner, shift):
    # Dates only sort the DAG. Propagate just book order and matched contacts.
    first = [INF] * len(books)
    first[4] = [j for j, op in enumerate(books[4]) if op >= 3][116 + 6 * shift] + 4
    latest = [INF] * len(books)
    due = {}
    number = {}
    for _, i, j in events:
        if i == 0 and books[i][j] >= 3:
            number[j] = len(number) + 1
        if j >= first[i] and books[i][j] < 3 and (i, j) in partner:
            a, b = partner[i, j]
            first[a] = min(first[a], b)
    assert all(x < INF for x in first)
    for _, i, j in reversed(events):
        if i == 0 and j in number:
            latest[i] = number[j]
        if books[i][j] < 3 and (i, j) in partner:
            latest[i] = min(latest[i], due[partner[i, j]])
        due[i, j] = latest[i]
    assert due[4, first[4]] == 41 + 2 * shift
    return first, due


def pairs(row, books, dates, partner, i):
    own = IDS[i]
    # Lower case means outgoing, capitals incoming. a is the preceding
    # neighbour on the oriented ring, b the next one.
    near = ((i - 2) % 6 + 1, i % 6 + 1)
    paid = {pos for who, pos, _ in row[6] if own == who}
    t = dates[i]
    for j in range(1, len(t) - 2):
        if t[j - 1] >= t[j] or t[j + 1] >= t[j + 2]:
            continue
        if paid.intersection((j, j + 1, j + 2)):
            continue
        marks = (partner.get((i, j)), partner.get((i, j + 1)))
        if None in marks or {a for a, _ in marks} != set(near):
            continue
        word = "".join(
            ("AB" if books[i][k] >= 3 else "ab")[near.index(a)]
            for k, (a, _) in enumerate(marks, j)
        )
        yield j, word, ((i, j), (i, j + 1), *marks)


def score(row, plan):
    z = SIX["measure"](row)[0]
    s = row[1]
    books, dates, partner, events = contacts(row, plan)
    first, due = boundaries(books, events, partner, s)
    k = 42 + 2 * s
    out = []
    later = []
    for i in RING:
        trials = list(pairs(row, books, dates, partner, i))
        assert trials
        after = [
            (max(due[e] for e in ends) - k, j, word)
            for j, word, ends in trials
            if all(p > first[a] for a, p in ends)
        ]
        strict = [
            (max(due[e] for e in ends) - k, j, word)
            for j, word, ends in trials
            if all(dates[a][p] > dates[a][first[a]] for a, p in ends)
        ]
        out.append(min(after, default=(INF, -1, "")))
        later.append(min(strict, default=(INF, -1, "")))
    assert max(w[0] for w in later) == max(w[0] for w in out)
    mid = 124 + 6 * s + 1 - (row[2] ^ row[3])
    assert later[0] == (1, 246 + 12 * s, "ba")
    assert later[1] == later[2] == (1, 125 + 6 * s, "Ab")
    assert later[4] == (1, mid, "AB" if row[0] else "BA")
    assert later[5] == (1, mid, "Ba")
    # Changing priority can move a receipt within its batch. Counting just
    # earlier book entries admits an extra candidate for 10.
    assert (later != out) == bool(z and not row[0])
    if later != out:
        assert out[4] == (0, 123 + 6 * s, "Ab")
        assert out[:4] + out[5:] == later[:4] + later[5:]
    for i, (_, j, _) in zip(RING, later, strict=True):
        if j >= 0:
            assert (dates[i][j] == dates[i][j + 1]) == (i in (1, 4, 5))
    # Link the four measurements involving the two payments by 8.
    send = 246 + 12 * s
    arm = 125 + 6 * s
    assert partner[1, send] == (2, arm)
    assert partner[1, send + 1] == (6, mid)
    assert partner[2, arm + 1] == (3, arm)
    assert partner[6, mid + 1] == (5, mid + int(row[0]))
    return z, later


def delay(n, bits):
    if bits[0] == "1":
        return 1
    if n == 1:  # staggered
        return 10
    if "1" not in bits:
        return INF
    if n == 0:  # uneven
        return 5 if bits[1] == "1" else 17
    return 2 * n * bits.index("1") + 1


def three_traces():
    """R00, R03 and R33 in the receiver frame, with units c=1."""
    for a, b, c in (
        (1, 0, 0),
        (0, 1, 0),
        (0, 0, 1),
        (1, -1, 1),  # plane along +z
        (2, 0, 0),  # two unit transverse streams
        (-1, 0, 1),  # metric
    ):
        plus = Fraction(25 * a + 40 * b + 16 * c, 9)
        minus = Fraction(25 * a - 40 * b + 16 * c, 9)
        assert 9 * (9 * plus + minus - 10 * a) / 160 == a + 2 * b + c
        if b == -1:
            assert 9 * plus == a and minus == 9 * a


def check():
    three_traces()
    counts = Counter()
    groups = Counter()
    for rows, plan in (
        (T["records"]() + C["records"](), T["plan"]),
        (U["records"](T), U["H"]["orders"]),
    ):
        for r in rows:
            z, windows = score(r, plan)
            h, j, w = windows[3]
            assert h == delay(r[4], r[5]) == max(x[0] for x in windows)
            if h == INF:
                assert (j, w) == (-1, "")
            else:
                assert w == "ba"
                if h == 1:
                    assert j == 242 + 12 * r[1]
            counts[h, z] += 1
            groups[int(r[5][0]), z] += 1
    assert groups == {(1, 1): 176, (1, 0): 176, (0, 0): 352}
    assert counts == {
        (1, 1): 176,
        (1, 0): 176,
        (INF, 0): 64,
        (5, 0): 64,
        (10, 0): 64,
        (9, 0): 48,
        (13, 0): 32,
        (7, 0): 32,
        (17, 0): 32,
        (11, 0): 16,
    }
    print("First choice, excess", dict(groups))
    print("Deadline beyond K, excess (unavailable = %s)" % INF, dict(counts))
    return counts


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    check()
