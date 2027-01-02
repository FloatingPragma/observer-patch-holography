"""A three-way comparison on seven grant vectors. See SEVEN.md."""

from collections import Counter
from fractions import Fraction as F
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
S = run_path(str(HERE / "wide.py"))
C, W, D = S["C"], S["W"], S["D"]
SITES = (3, 10, 8, 21, 38, 23)
DIGEST = "31b0d14ed05cb0bab051b933bf201244edfa2ca9f176263858deb1c32b4781ca"
TRIGGERS = {144: (23, 31), 147: (25, 31), 150: (25, 30)}
DECODE = {(True, False): 144, (False, False): 147, (False, True): 150}


def allocations():
    allowed = {}
    # Given 3's own grant, the total, L and Z.
    for g in range(521):
        middle, rem = divmod((436 - g) * 10, 3)
        rest = 520 - g - middle
        if rem or min(rest, middle) < 0:
            continue
        for a in range(middle + 1):
            b, res = divmod(
                130 * 198 - 27 * 520 - 12 * g - 9 * middle - 12 * rest - 60 * a, 15
            )
            if not res and 0 <= b <= rest:
                grants = (520, g, a, b, rest - b, middle - a)
                assert sum(grants) == 1040
                allowed[grants] = 550 - g
    assert Counter(allowed.values()) == {144: 4, 147: 2, 150: 1}
    return allowed


def event(words, u):
    return bytes.fromhex(words[list(D).index(u)])


def received(book, rev, u, v):
    return book.count(3 + W["SLOTS"][rev, u].index(v))


def next_opening(run):
    return (
        [n + len(a) for n, a in zip(run.start, run.raw, strict=True)],
        run.known.values(),
        run.hand.values(),
        run.lane,
        run.sides.values(),
    )


def one(trial, rev, answers):
    (grants, start, *laps), (cuts, signal, marks) = trial
    assert len(laps) == 104 and start == [121, 122]
    opening = (start, [[0, 0]] * 8, C["HAND"], 1, [u % 2 for u in D])
    local = []
    report = 0
    for t, (words, raw) in enumerate(laps):
        run = W["Replay"](opening, rev, 3, 0, 10, 0)
        run.stock.update(dict(zip(SITES, grants, strict=True)))
        run.finish()
        assert tuple(run.hand.values()) == C["HAND"]
        assert run.report()[0] == words
        assert run.local() == W["F"]["clip"](raw, opening[0])
        if t:
            assert raw == run.raw
        opening = next_opening(run)
        b = event(words, 3)
        local.append(b)
        assert (
            len(b) == 1508
            and received(b, rev, 3, 8) == 198
            and received(b, rev, 3, 10) == 296
        )
        assert len(b) - 2 * 494 == 520 == grants[0]
        report += received(event(words, 10), rev, 10, 23)
    rate, rem = divmod(report, 104)
    assert not rem
    run = W["Replay"](opening, rev, 3, 0, 10, 18)
    dates = []
    for target, funds in zip(TRIGGERS[rate], (4, 1), strict=True):

        def spent():
            return sum(x < 3 for x in run.words[10])

        while spent() < target:
            assert any(run.stock.values())
            run.step()
        assert spent() == target
        dates.append(len(run.words[10]))
        run.stock[10] += funds
    assert dates == cuts and run.finish().report() == (signal, marks)
    book = event(signal, 3)
    assert len(book) == 26
    # Neither trigger dates nor the 10 book enter the decoding.
    decoded = DECODE[book[17] >= 3, book[23] >= 3]
    assert decoded == rate == answers[tuple(grants)]
    assert all(tuple(map(len, raw)) == (198, decoded) for _, raw in laps)
    return tuple(local), book, decoded


def check():
    answers = allocations()
    panels = S["T"]["READ"](HERE / "seven.json.gz", DIGEST)
    assert len(panels) == 2 and {row[0][0] for row in panels} == {False, True}
    for key, *trials in panels:
        rev = key[0]
        assert key == [rev, 0, 0, 0, 113, 118]
        assert Counter(tuple(t[0][0]) for t in trials) == Counter(answers.keys())
        results = [one(t, rev, answers) for t in trials]
        histories, signals, rates = zip(*results, strict=True)
        assert len(set(histories)) == 1
        assert sum(map(len, histories[0])) == 156832
        assert len(set(signals)) == 3
        assert all(Counter(b) == Counter(signals[0]) for b in signals)
        assert set(rates) == {144, 147, 150}
        print(
            "Reversed priority", rev, "one signed history and seven allocations:", rates
        )
    # Squared times in the original units at 3 under the three-clock hypothesis.
    dates = [F(7, 8) * 198 + F(55, 24) * r for r in (144, 147, 150)]
    assert dates == [F(2013, 4), F(4081, 8), F(517)]
    assert dates[2] / dates[0] == F(188, 183)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Use assertions.")
    check()
