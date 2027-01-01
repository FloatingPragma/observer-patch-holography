"""Check the serial transmitter and intake bounds in SERIAL.md."""

from collections import Counter
from gzip import decompress
from hashlib import sha256
from itertools import permutations, product
import json
from pathlib import Path
from runpy import run_path


HERE = Path(__file__).resolve().parent
REPLIES = run_path(str(HERE / "replies.py"))
RING = (38, 23, 10, 3, 8, 21)
EDGES = tuple(zip(RING, RING[1:] + RING[:1], strict=True))
U = 10**6  # millionths of the fine timing unit


def signs():
    """Bound the signed lengths without assuming a small intake at 38."""
    for s in product((-1, 1), repeat=6):
        # The four edges away from 38 have lengths strictly between
        # 39997 and 40001. The other two differ by between 8 and 12.
        inner = s[1:5]
        if sum(inner) == 0:
            # Twice the coefficients on t at the five inner vertices.
            coeff = [inner[0], *(a + b for a, b in zip(inner, inner[1:])), inner[-1]]
            assert sum(coeff) == 0 and sum(max(0, c) for c in coeff) <= 3
            # A range of width < 4 gives absolute signed length < 6.
            continue
        plus = inner.count(1)
        lower = plus * 39997 - (4 - plus) * 40001
        upper = plus * 40001 - (4 - plus) * 39997
        assert upper < -12 or lower > 12
        if s[0] != s[-1] or s[0] < 0:
            continue  # opposite signs impossible, or reverse all signs
        if upper < -80012 or lower > 0:
            continue  # no cancellation against the positive pair at 38
        assert plus == 1
        coeff = [(s[j - 1] + s[j]) // 2 for j in range(6)]
        assert coeff[0] == 1 and sum(coeff) == 0
        p, n = coeff[1:].count(1), coeff[1:].count(-1)
        assert p <= 1 and n == p + 1
        # Bounds on u = b_38 - 2 h_38. Only the second pair is strict.
        assert 10 - 1 - 2*p >= 7 and 10 + 2*n <= 14
        assert 10 - 1 - 3*p - n >= 4 and 10 + p + 3*n <= 17


def minimum_gap(dates):
    return min(t - s for s, t in zip(dates, dates[1:]))


def capacities(books, dates):
    """Serial capacities are determined by each separate list."""
    for home in RING:
        issues, receipts, working = [], [], []
        for code, time in zip(books[home], dates[home], strict=True):
            if code >= 3:
                receipts.append(time)
            else:
                issues.append(time)
                if REPLIES["NEAR"][home][code] != 42:
                    working.append(time)
        assert minimum_gap(issues) == 1
        assert minimum_gap(receipts) == (200000 if home == 38 else 1)
        if home in (10, 23):
            assert dates[home][7] - dates[home][6] == 1
            assert dates[home][6] in working and dates[home][7] in working
        if home == 10:
            assert dates[home][5] - dates[home][4] == 1
            assert dates[home][4] in receipts and dates[home][5] in receipts
        if home == 3:
            assert minimum_gap(working) >= 80003
    assert REPLIES["NEAR"][38][books[38][8]] == 42
    assert books[38][9] >= 3 and dates[38][9] - dates[38][8] == 1
    assert sum(code >= 3 for code in books[38][:10]) == 6


def model(k, p, h38):
    """A line for an arbitrary allowed u and relative offset at 38."""
    assert 0 <= k <= U and abs(2*h38) < U
    u = 7*U + 7*k - 6*p
    if p == 0 and h38 == 0:
        assert 7*U <= u <= 14*U
    else:
        assert p == U//2 - k and 0 < k < U and 4*U < u < 17*U
    h = Counter({38: h38, 23: -p, 3: p, 8: p})
    dispatch = Counter({38: U-k, 23: U-k, 3: k, 8: k, 40: U, 19: U})
    if 2*k == U:
        dispatch[3], dispatch[8] = U//4, 3*U//4
    intake = dispatch.copy()
    intake[38] = u + 2*h38

    r = k - p
    pos = {38: 0, 23: 40005*U - 2*r, 10: 80004*U - r,
           3: 40004*U, 8: 4*U + 2*r, 21: -39996*U + 3*r}
    if 2*k == U:
        pos[3] -= U//4
        pos[8] -= U//4
    pos[40], pos[19] = pos[10] - U, pos[21] + U
    assert tuple(1 if pos[j] > pos[i] else -1 for i, j in EDGES) == (1, 1, -1, -1, -1, 1)
    return dispatch, intake, h, pos, False


def separate_collector():
    """Counterexample when payments to 42 bypass the transmitter."""
    dispatch = Counter({3: 10*U, 40: U, 19: U})
    intake = Counter({40: U, 19: U})
    pos = {38: 0, 23: 40010, 10: 10, 3: 40005, 8: 80000, 21: 40000,
           40: 80009, 19: 40001}
    return dispatch, intake, Counter(), {i: x*U for i, x in pos.items()}, True


def test_line(books, payer, dates, line):
    dispatch, intake, h, pos, bypass = line
    assert len(set(pos.values())) == len(books) == 8
    local = {}
    for home, word in books.items():
        # The translation changes no interval. The two opposite shifts
        # leave every issue gap and every receipt gap unchanged.
        a, b = dispatch[home], intake[home]
        assert a >= 0 and b >= 0 and (b-a) % 2 == 0
        origin = (b-a)//2
        row, issues, receipts = [], [], []
        for code, stamp in zip(word, dates[home], strict=True):
            if code >= 3:
                time = stamp*U + origin + h[home]
                receipts.append(time)
            else:
                time = stamp*U + origin - h[home]
                if not bypass or REPLIES["NEAR"][home][code] != 42:
                    issues.append(time)
            row.append(time)
        assert minimum_gap(row) > 0
        assert minimum_gap(issues) >= a and minimum_gap(receipts) >= b
        local[home] = row

    # How long before entry 9 did intake for entry 10 start?
    # These are book entries, counted from one.
    lead = local[38][8] - (local[38][9] - intake[38])
    if bypass:
        assert intake[38] == 0 and lead == -U
    elif any(h.values()):
        assert 3*U < lead < 16*U and 3*U < intake[38] < 18*U
    else:
        assert 6*U <= lead <= 13*U and 7*U <= intake[38] <= 14*U
    for (v, j), (w, i) in payer.items():
        elapsed = local[v][j-1] - local[w][i-1]
        assert elapsed == dispatch[w] + abs(pos[w] - pos[v]) + intake[v]
    return len(payer)


def check():
    signs()
    lines = [model(k, 0, 0) for k in (0, U//2, U)]
    # Approach both open boundaries, and vary h_38 independently.
    for k in (1, U//4, 3*U//4, U-1):
        p = U//2 - k
        lines.append(model(k, p, -p))
    lines.extend([model(1, U//2 - 1, U//2 - 1),
                  model(U-1, 1 - U//2, 1 - U//2), separate_collector()])
    raw = decompress((HERE / "spans.json.gz").read_bytes())
    assert sha256(raw).hexdigest() == REPLIES["C"]["SHA"]
    missing = set(product(permutations((10, 38, 40)), (0, 2, 17, 100), range(7)))
    distinct, counts = set(), Counter()
    for row, n, first, _, words in json.loads(raw):
        row = tuple(row)
        missing.remove((row, n, first))
        distinct.add((row, tuple(words)))
        books, receipts, payer = REPLIES["parse"](row, words)
        dates = REPLIES["verify"](books, receipts[38], payer, row.index(40) < row.index(38))
        capacities(books, dates)
        for i, line in enumerate(lines):
            counts[i] += test_line(books, payer, dates, line)
    assert not missing and len(distinct) == 72
    assert len(counts) == len(lines) and set(counts.values()) == {166152}
    print("168 settings, 72 distinct sets of eight signed books")
    print(f"{len(lines)} lines, {counts[0]} matched transfers per line")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
