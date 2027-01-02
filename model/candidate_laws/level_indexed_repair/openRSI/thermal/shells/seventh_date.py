"""Transfer a bracket from 23 to 40. See SEVENTH_DATE.md."""

from fractions import Fraction as Q
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
CLOCK = run_path(str(HERE / "six_bits.py"))
PATHS = run_path(str(HERE / "two_returns.py"))
S = CLOCK["S"]
A = CLOCK["A"]
SIX = Q(44025827, 10**9)
SEVEN = SIX + A
LEFT_NINE = Q(3, 66) - A
Z_LO, Z_HI = CLOCK["ROOTS"][2]
LIMIT = Z_HI * LEFT_NINE - SEVEN


def projection(laps, rev):
    words = laps[0][0]
    assert all(w == words for w, _ in laps)
    book, marks = PATHS["past"](words, rev)
    targets = {}
    for side, u in enumerate((19, 40)):
        # Maximum opposite receipt reaching each date by any signed path
        # inside one purchase. Clearances order everything between purchases.
        latest = [marks[u, j][1 - side] for j, x in enumerate(book[u], 1) if x > 0]
        for k, (_, pair) in enumerate(laps):
            start = (122, 121)[side] + k * len(pair[1 - side])
            assert latest == [max(0, x - start) for x in pair[side]]
        targets[u] = latest
    return book, targets


def retime(row, n, rev):
    (grants, _, *laps), _ = row
    book, targets = projection(laps, rev)
    # Includes exact endpoint period and clearance checks and repetition
    # of the clock words over all 104 purchases.
    word = CLOCK["check_trial"](row, n)

    def hits(phase, window):
        return [
            i
            for i, (p, m, _) in enumerate(word, 2)
            if p == phase and window(m) == "00010"
        ]

    assert hits(1, lambda m: m[-5:]) == [7]
    assert hits(2, lambda m: m[:5]) == [8]
    assert tuple(k for _, _, k in word[:6]) == (11, 2, 4, 8, 1, 6)
    price = CLOCK["COEFF"]
    early = [price[k] for _, _, k in word[:5]]
    assert tuple(map(sum, zip(*early, strict=True))) == (SIX, 0, 0)
    assert price[6] == (A, 0, 0)
    # The first left event requiring the shifted date. The opposite marks
    # of date 7 at 40 itself never reach beyond 19's receipt 5.
    after = next(i for i, x in enumerate(targets[19], 1) if x >= 7)
    assert after == (9, 9, 9, 10, 10, 9, 10)[n - 1]
    assert targets[40][6] == (5 if n == 7 else 2)
    left = CLOCK["LEFT"]
    assert sum(left[i % 3] for i in range(2, 6)) < SIX
    assert sum(left[i % 3] for i in range(2, 10)) == LEFT_NINE
    assert sum(left[i % 3] for i in range(2, after + 1)) >= LEFT_NINE
    next_gap = price[word[6][2]]
    assert next_gap == (Q(4981718 if n == 7 else 9577651, 10**9), 0, 0)
    assert next_gap[0] > LIMIT
    if n in (4, 7):
        relay(book, n, rev, grants, next_gap[0], laps[0][0])


def relay(book, n, rev, grants, gap, words):
    b = book[23]
    launches = [j for j, v in enumerate(b, 1) if v == -40][5:8]
    assert launches == ([27, 32, 37] if n == 4 else [28, 35, 41])
    assert [j for j, v in enumerate(book[40], 1) if v == 23][5:8] == [11, 13, 15]
    # Replay the payout and intake boundaries under the registered service.
    # Dates are never assigned by the number of half-services.
    opening = ([121, 122], [[0, 0]] * 8, S["C"]["HAND"], 1, [i % 2 for i in S["D"]])
    run = S["W"]["Replay"](opening, rev, 3, 0, 10, 0)
    run.stock.update(dict(zip(S["SITES"], grants, strict=True)))
    payouts = []
    intake = []
    previous = 0
    for _ in range(100):
        run.step()
        j = len(run.words[23])
        if j == previous:
            continue
        if b[j - 1] > 0:
            intake.append(j)
        else:
            payouts.append(j)
        previous = j
        if j >= launches[-1]:
            break
    assert bytes(run.words[23]) == S["event"](words, 23)[:previous]
    ends = [next(q for q in payouts if q >= p) for p in launches]
    assert ends == ([29, 33, 37] if n == 4 else [28, 36, 42])
    x, y, z = ends
    before = [i for i in intake if x < i < y]
    after = [i for i in intake if y < i < z]
    assert (before, after) == (([31], [35]) if n == 4 else ([30, 34], [39]))
    counts = [sum(v > 0 for v in b[x:y]), sum(v > 0 for v in b[y:z])]
    assert counts == ([2, 2] if n == 4 else [4, 3])
    m = len(before)
    lower = ((5554, 4823), (2755, 4649)) if n == 4 else ((5777, 6332), (2819, 6004))
    for delta, (k, d) in zip((0, LIMIT), lower, strict=True):
        f = (A + delta) / (A + gap)
        assert m * (1 - f) / f > Q(k, 100)
        assert Q(m, m + 1) - f > Q(d, 10000)


def check():
    data = S["S"]["T"]["READ"](HERE / "seven.json.gz", S["DIGEST"])
    assert (
        Q(168956116, 10**12) < Z_LO * LEFT_NINE - SEVEN < LIMIT < Q(168956117, 10**12)
    )
    assert -A < -Q(16, 10**5) < Q(16, 10**5) < Z_LO * LEFT_NINE - SEVEN
    for rev, (key, *rows) in zip((False, True), data, strict=True):
        assert key == [rev, 0, 0, 0, 113, 118] and len(rows) == 7
        for n, row in enumerate(rows, 1):
            retime(row, n, rev)
        print("Reversed", rev, "seven retimings, 23 intake counts 1+1 and 2+1.")
    return True


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    check()
