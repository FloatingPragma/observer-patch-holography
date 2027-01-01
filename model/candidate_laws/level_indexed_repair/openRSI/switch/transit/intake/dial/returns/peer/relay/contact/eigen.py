"""Short-wait identities at 170, spectral controls at 96 and a sampling ambiguity."""

from fractions import Fraction as F
from itertools import combinations
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
R = run_path(str(HERE / "reports.py"))
H = run_path(str(HERE / "hand.py"))
W = H["W"]
Z = W["Z"]
KEYS = {"base", "33", "54", "75"}
STOPS = {170: (20, 21, 23, 35), 96: (53, 55, 58, 79)}
LOWER = ((27, 28, 6), (45, 46, 1))
UPPER = ((20, 21, 11), (30, 31, 31), (44, 45, 25))
D = 65536
WIND = D + 1
STEP = 256


def hands(w, r, u):
    # At 170 retain exactly the scope of hand.py, starting after calibration.
    # At 96 the final issue in the opening calibrates the first prediction.
    if u == 170:
        return H["hands"](w, r)
    ports = {int(i): v for i, v in r["roster"].items()}
    raw = R["T"]["PEER"]["RAW"]["opening"]["A"]["96"]
    before = R["N"]["S"]["answer"](u, bytes.fromhex(raw), ports)
    assert before[-1] == (0, 131) and ports[u][0] == [71, 69, 131]
    cycle = {131: 71, 71: 69, 69: 131}
    paid = {}
    n, prev = r["start"]["96"][0], 131
    assert n == 41
    for j, (inc, v) in enumerate(w[u]):
        if inc:
            n += 1
        else:
            assert v == cycle[prev]
            if j and w[u][j - 1][0]:
                paid[n] = v
            prev = v
    for v in cycle:
        assert w[u].count((0, v)) == w[v].count((1, u))
    return paid


def gap(u, i, j):
    return W["equation"]((u, i), (u, j))


def check_intervals(k, basis, hands_at):
    reduced = {}
    for u, (a, middle, b, c) in STOPS.items():
        marks = hands_at[u]
        assert marks[a] != marks[middle] != marks[b]
        first = W["reduce"](gap(u, a, b), basis)
        second = W["reduce"](gap(u, b, c), basis)
        reduced[u] = first, second
        if k == "75":
            continue
        # Count consecutive lags of unlike hands in units of half the first gap.
        dates = {j: W["reduce"]({(u, j): 1}, basis) for j in marks}
        limit = {170: 30, 96: 43}[u]
        targets = {
            tuple(sorted((i, x * F(n, 2)) for i, x in first.items())): n
            for n in range(1, limit + 1)
        }
        seen = set()
        for i, j in combinations(marks, 2):
            if marks[i] != marks[j]:
                lag = W["plus"](dates[j], dates[i], -1)
                seen.add(targets.get(tuple(sorted(lag.items()))))
        assert set(range(1, limit + 1)) <= seen
    assert reduced[96] == reduced[170]
    g, h = reduced[170]
    excess = W["plus"](h, g, -F(13, 2))
    assert bool(excess) == (k == "75")
    if k == "75":
        for table, factor in ((LOWER, 1), (UPPER, -9)):
            total = {}
            for i, j, weight in table:
                assert hands_at[170][i] != hands_at[170][j]
                lag = W["reduce"](gap(170, i, j), basis)
                total = W["plus"](total, W["plus"](lag, g, -F(1, 2)), weight)
            assert total == {x: factor * n for x, n in excess.items()}


def shift(k, dates, basis, short):
    if k != "75":
        return dict.fromkeys(dates, 0)
    # Set one free coordinate after fixing G. Subtract a local origin on each book.
    basis = basis.copy()
    W["pivot"](gap(170, 20, 23), basis)
    free = (46, 110)
    assert free not in basis
    x = dict.fromkeys(dates, 0)
    x[free] = 1
    for p in sorted(basis):
        v = -sum(t * x[j] for j, t in basis[p].items() if j != p)
        assert v == int(v)
        x[p] = int(v)
    for u in W["READERS"]:
        same = [v for i, v in x.items() if i[0] == u]
        origin = (min(same) + max(same)) // 2
        for i in x:
            if i[0] == u:
                x[i] -= origin
    labels = {}
    for edge in short:
        a, b, _, _ = edge
        d = x[b] - x[a]
        assert labels.setdefault(W["kind"](edge), d) == d
    assert max(map(abs, x.values())) == 12 and 2 * STEP * 24 < WIND
    for u, (a, _, b, c) in STOPS.items():
        assert x[u, a] == x[u, b] == x[u, c] + 2
    return x


def check(k, w, r, slots, purchase):
    edges = W["arrows"](w, r, W["READERS"])
    short = [e for e in edges if len(e[-1]) <= 1]
    assert len(short) == (524 if k == "75" else 526)
    basis = W["build"](short)
    days = Z["existence"](w, r, [e[:2] for e in edges], "168", W["READERS"])
    paid = {u: hands(w, r, u) for u in STOPS}
    check_intervals(k, basis, paid)
    x = shift(k, days, basis, short)
    for side, (u, (a, _, b, c)) in enumerate(STOPS.items()):
        assert len(paid[u]) == (40 if u == 170 else 59)
        offset = 4096 + 8192 * (2 * purchase + side)
        values = []
        for speed in (1, WIND):
            scale = 0 if speed == 1 else F(2 * STEP, WIND)
            time = {i: days[u, i] + 1 + scale * x[u, i] for i in paid[u]}
            for i, payee in paid[u].items():
                t = time[i]
                advance = F(t * speed, 2)
                assert advance.denominator == 1
                slot = (offset + int(advance)) % D
                assert abs(slot - offset) < 4096
                assert slots.setdefault(slot, payee) == payee
            assert time[b] - time[a] == 4
            values.append(F(time[c] - time[b], 4))
        expected = F(13, 2)
        assert values == [expected, expected - (F(STEP, WIND) if k == "75" else 0)]
        print(k, u, len(paid[u]), "marks, ratios", *values, flush=True)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    slots = {}
    seen = set()
    for index, (key, words, row, _) in enumerate(R["books"](False, KEYS)):
        check(key, words, row, slots, index)
        seen.add(key)
    assert seen == KEYS and WIND % D == 1
