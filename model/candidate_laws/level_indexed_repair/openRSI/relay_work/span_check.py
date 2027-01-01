"""Two local spans, with no clock fit. Check all six intake orders at 23."""

from collections import Counter
from fractions import Fraction
from gzip import decompress
from hashlib import sha256
from itertools import permutations, product
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
T = run_path(str(HERE / "three.py"))
V, P, IDS = (T[k] for k in ("V", "P", "IDS"))
SHA = "715d50bb3dbef4fab939534f05ced11b2773e15c67a2ce220f37c8c7cbeb8334"
PLANS = tuple(permutations((10, 38, 40)))
SHIFTS = (0, 2, 17, 100)


def passive():
    # No intervention before 38 reaches seven. Compare the same next lane.
    state = initial()
    receipts, sent = Counter(), Counter()
    for step in range(24):
        state, out, due = V["half"](state, 40+step, False)
        for u, pay, got in zip(IDS, out, due, strict=True):
            receipts[u] += len(got)
            sent[u] += len(pay)
        if step == 15:
            start, base, issues = state, receipts.copy(), sent.copy()
    assert start == state
    assert (base[38], base[23], base[40]) == (4, 11, 4)
    assert (receipts[38], receipts[23], receipts[40]) == (7, 17, 6)
    assert tuple((receipts-base)[u] for u in IDS) == (2, 6, 3, 3, 6, 3, 3, 2)
    assert tuple((sent-issues)[u] for u in IDS) == (12, 6, 3, 3, 6, 3, 3, 12)


def initial():
    return tuple(int(u not in (19, 38, 40)) for u in IDS), tuple(map(int, "00020001"))


def spread(reach, count, n, a, test3, test7):
    # For each receipt at F, find the adjacent comparable L receipts.
    # Offsets below are from three times the F index.
    p, q = {}, {}
    for j in range(1, count[40]+1):
        p[j] = reach[40, j][0] - 3*j
        for i in range(1, count[23]+1):
            if reach[23, i][1] >= j:
                q[j] = i - 3*j
                break
    t = 6+2*n
    assert all(x <= -1 or (j == t and a >= 2) for j, x in p.items())
    assert min(q.values()) == -1 and q[4] == -1
    if a >= 2:
        assert p[t] == 0
        assert max(j for j in q if j < t and q[j] == -1) == (t-1 if test7 else 4)
        assert min((j for j in q if j > t and q[j] == -1), default=None) == (
            t+2 if test3 else None)
    # The first two additional receipts in a repeat are F5 and F6.
    if n >= 1:
        assert p[5] == -2 and p[6] == -1
        assert q[5] == -int(test7) and q[6] == 0
    # Directly maximize the two enclosure ratios on the archived books.
    rf, rl = Fraction(0), Fraction(0)
    for j, low in p.items():
        for i, high in q.items():
            if i < j:
                num, den = 3*(j-i)+low-high, j-i
                if num * rf.denominator > rf.numerator * den:
                    rf = Fraction(num, den)
            elif i > j:
                num, den = i-j, 3*(i-j)+high-low
                assert den > 0
                if num * rl.denominator > rl.numerator * den:
                    rl = Fraction(num, den)
    assert rf == 3 + (Fraction(1, 1 if test7 else t-4) if a >= 2 else 0)
    assert rl == (Fraction(2, 5) if a >= 2 and test3 else Fraction(1, 3))

def check_one(plan, n, a, cuts, raw):
    priority = P["slots"](True)
    priority[23] = plan
    state = initial()
    paid, received = Counter(), Counter()
    books = {u: bytearray() for u in IDS}
    # The three coordinates track paths, without requiring a registration.
    seen = {u: [0]*3 for u in IDS}
    reach, issued, sender = {}, {}, {}
    ids = (23, 40, 38)
    stage = 0
    for step in range(2*(22+4*n)):
        state, out, due = V["half"](state, 40+step, False)
        for u, row in zip(IDS, out, strict=True):
            paid[u] += len(row)
            books[u].extend(row)
        for u, row in zip(IDS, due, strict=True):
            for v in sorted(row, key=priority[u].index):
                assert (u-v) % 2
                seen[u] = list(map(max, seen[u], seen[v]))
                received[u] += 1
                books[u].append(3+priority[u].index(v))
                if u in ids:
                    key = u, received[u]
                    reach[key] = tuple(seen[u])
                    issued[key] = paid[u]
                    sender[key] = v
                    seen[u][ids.index(u)] = received[u]
        if stage < 2 and received[38] >= 7+3*n+stage:
            assert received[38] == 7+3*n+stage
            assert len(books[38]) == cuts[stage]
            s = list(state[0])
            s[IDS.index(38)] += (a, 6-a)[stage]
            state = tuple(s), state[1]
            stage += 1
    assert stage == 2
    assert raw == [books[u].hex() for u in IDS]

    def before(x, y):
        return reach[y][ids.index(x[0])] >= x[1]

    # The short witness and the longer first span.
    assert before((40, 1), (23, 2))
    assert before((40, 2), (23, 5))
    assert before((23, 8), (40, 3))
    assert before((40, 4), (23, 11))
    assert before((23, 11), (38, 7+3*n))
    for last_l, last_f in ((10, 4), (11, 3)):
        for i, j in product(range(1, last_l+1), range(1, last_f+1)):
            l, f = (23, i), (40, j)
            if before(l, f):
                assert 8*i < 26*j-13
            if before(f, l):
                assert 26*j-13 < 8*i

    def compare(x, y):
        return int(before(x, y)) - int(before(y, x))

    def spans(k):
        i, j = 23+6*k, 8+2*k
        return compare((23, i), (40, j)), compare((23, i+3), (40, j+1))

    def gap(u, i):
        return issued[u, i]-issued[u, i-1]

    early = ((40, 7+2*n), (23, 18+6*n), (38, 8+3*n))
    for mark in (*early, (23, 3), (23, 7)):
        assert all(before(mark, start) for start in ((23, 23+6*n), (40, 8+2*n)))
    assert issued[early[2]] == 6+3*n+min(a, 2)
    pair = gap(*early[0]), gap(*early[1])
    assert pair == ((6, 2) if a < 2 else (3, 0))
    test3, test7 = (sender[23, j] == 40 for j in (3, 7))
    assert test3 == (plan.index(40) < plan.index(10))
    assert test7 == (plan.index(40) < plan.index(38))
    spread(reach, received, n, a, test3, test7)
    low, high = (1, -int(test7)), (-int(test3), 1)
    assert spans(n) == (low if pair == (6, 2) else high)
    if n >= 2:
        assert spans(n-2) == low
    # Compare the other seven books exactly. At 23 compare all issue
    # counts and the multiset of payers at each issue count.
    return (tuple(page for u, page in books.items() if u != 23),
            tuple(sorted((issued[23, j], sender[23, j]) for j in range(1, received[23]+1))))


def check():
    passive()
    remaining = set(product(PLANS, SHIFTS, range(7)))
    collapsed = {}
    buf = decompress((HERE / "spans.json.gz").read_bytes())
    assert sha256(buf).hexdigest() == SHA
    for plan, n, a, cuts, raw in json.loads(buf):
        plan = tuple(plan)
        remaining.remove((plan, n, a))
        short = check_one(plan, n, a, cuts, raw)
        assert collapsed.setdefault((n, a), short) == short
    assert not remaining and len(collapsed) == 28
    print("168 histories, six orders, both predictors and the four-turn repeat verified")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
