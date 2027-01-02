"""Clock tests on the existing deliveries. See RELAY_DATES.md."""

from fractions import Fraction as Q
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
PATHS = run_path(str(HERE / "two_returns.py"))
LIMITS = run_path(str(HERE / "rate_limits.py"))
S = PATHS["S"]
N = 10**8
# Row, date at 19, date at 40, signed weight in units 1/N.
FIRST = (
    (1, 27, 22, 101734506),
    (1, 20393, 15451, -1734506),
    (4, 169, 130, 35975542),
    (4, 20563, 14962, 660088),
    (4, 77, 43, -36635630),
    (6, 20563, 14962, 5019934),
    (6, 77, 43, -5019934),
    (7, 168, 130, 3323807),
    (7, 20471, 14875, -3323807),
)
LAST = (
    (1, 27, 22, 2659093),
    (1, 20421, 15472, 97340907),
    (4, 20562, 14962, 648411),
    (4, 77, 43, -648411),
    (6, 20563, 14962, 4934487),
    (6, 77, 43, -4934487),
    (7, 168, 130, 38626513),
    (7, 77, 43, -35359596),
    (7, 20471, 14875, -3266917),
)


COMMON = (
    (1, 27, 22, 523958528),
    (1, 191, 148, -117997063),
    (1, 197, 151, -399905214),
    (1, 20585, 15598, -6056251),
)
PREMIUM_1 = COMMON + (
    (4, 20562, 14962, 12808041),
    (4, 65, 37, -12808041),
    (6, 168, 130, 252379283),
    (6, 20562, 14962, 15624960),
    (6, 65, 37, -268004243),
    (7, 168, 130, 19644750),
    (7, 20459, 14869, -19644750),
)
PREMIUM_2 = COMMON + (
    (4, 20562, 14962, 3295453),
    (4, 65, 37, -3295453),
    (6, 20562, 14962, 15624960),
    (6, 65, 37, -15624960),
    (7, 170, 130, 281536622),
    (7, 65, 37, -271404460),
    (7, 20459, 14869, -10132162),
)


def seventh(records, runs):
    # The signed books at both ends agree. Exactly one carried reading
    # per purchase changes at 40. Neither endpoint gets a grant.
    assert records[4][0] == records[7][0]
    for (w1, _), (w2, _) in zip(runs[3][0][2:], runs[6][0][2:], strict=True):
        for u in (19, 40):
            assert S["event"](w1, u) == S["event"](w2, u)
    x, y = records[4][1], records[7][1]
    assert [
        (i, b - a) for i, (a, b) in enumerate(zip(x, y, strict=True)) if a != b
    ] == [(144 * k + 7, 3) for k in range(104)]
    for k in range(104):
        i = 144 * k + 6
        assert x[i : i + 3] == [198 * k + 2, 198 * k + 2, 198 * k + 5]
        assert y[i : i + 3] == [198 * k + 2, 198 * k + 5, 198 * k + 5]
    # Four times each jump premium minus the full bracket on row 7.
    for terms, target in (
        (PREMIUM_1, (0, 0, -4, 3, -1, 0)),
        (PREMIUM_2, (0, 0, 0, -1, -5, 4)),
    ):
        certificate(records, terms, target=target)


def certificate(records, terms, *, k=None, target=None):
    # Subtract weighted delays from a window bound or a price contrast.
    factor = 173 if k is not None else 4
    assert (target is None) == (k is not None)
    a = b = c = (0,) * 6
    gap = LIMITS["gap_vector"]
    for n in (1, 4, 6, 7):
        f, g = records[n]
        left, right = [], []
        for row, i, j, w in terms:
            if row == n:
                assert f[i] >= j if w > 0 else g[j] >= i
                left.append((i, factor * w))
                right.append((j, factor * w))
        if n == 1 and k is not None:
            left.extend([(198, N), (396, -N), (198 * k - 1, -173 * N)])
            right.append((150 * k + 1, -173 * N))
        a = LIMITS["add"](a, gap(f, left, -1))
        if n == 1:
            b = gap(g, right, 1)
        else:
            c = LIMITS["add"](c, gap(g, right, 1))
    if target is not None:
        b = LIMITS["add"](b, tuple(10**9 * x for x in target))
    assert min(a) > 0 and min(c) > 0
    assert all(50000 * x + 51031 * y > 0 for x, y in zip(b, c, strict=True))
    assert Q(51031, 50000) ** 2 < Q(25, 24)


def relays(words, rev):
    book, marks = PATHS["past"](words, rev)
    for u, number, ends, positions in (
        (8, 497, 339, (1083, 1086, 1088)),
        (23, 427, 309, (874, 876)),
    ):
        w = book[u]
        receipts = [i for i, x in enumerate(w, 1) if x > 0]
        done = [i for i in receipts if i == len(w) or w[i] <= 0]
        assert (len(receipts), len(done)) == (number, ends)
        for clock in (receipts, done):
            i = clock.index(positions[0])
            assert tuple(clock[i : i + len(positions)]) == positions
        for pos in positions:
            assert marks[u, pos] == [197, 148]
    assert book[8][:1083].count(19) == 66
    assert marks[8, 1079] == [194, 148] and marks[23, 872] == [194, 148]
    assert book[8][1088] == -21 and book[23][873] == 38


def check():
    data = S["S"]["T"]["READ"](HERE / "seven.json.gz", S["DIGEST"])
    for rev, (key, *runs) in zip((False, True), data, strict=True):
        assert key == [rev, 0, 0, 0, 113, 118] and len(runs) == 7
        records = {}
        for n in (1, 4, 6, 7):
            (grants, start, *laps), _ = runs[n - 1]
            r = S["allocations"]()[tuple(grants)]
            assert r == (150 if n == 1 else 144)
            assert start == [121, 122] and len(laps) == 104
            assert all(tuple(map(len, w)) == (198, r) for _, w in laps)
            f, g = records[n] = [
                [0] + [v - start[1 - i] for _, w in laps for v in w[i]] for i in (0, 1)
            ]
            if n == 1:
                # Checks the complete causal path, equal signed words, periodic
                # local price keys and the lower comparisons at all 103 cuts.
                LIMITS["repeat"](S, laps, rev, f, g)
                relays(laps[0][0], rev)
        certificate(records, FIRST, k=1)
        certificate(records, LAST, k=103)
        seventh(records, runs)
        print("Reversed", rev, "103 paths through 8 and 23, each inside P/173.")
    factor = 173 - Q(1, 102)
    assert Q(2, 339) * factor > Q(102, 100)
    assert (Q(2, 339) + Q(1, 309)) * factor > Q(158, 100)
    assert (Q(2, 497) + Q(1, 427)) * factor > Q(110, 100)
    return True


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    check()
