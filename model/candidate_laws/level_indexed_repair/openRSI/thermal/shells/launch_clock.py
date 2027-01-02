"""Read the payments from 23 to 40 in local counts. Run python3 -IBS launch_clock.py."""

from itertools import groupby, product
from pathlib import Path
from runpy import run_path
from typing import NamedTuple

P = run_path(str(Path(__file__).with_name("local_past.py")))
A = P["A"]
D = A["D"]


class Launches(NamedTuple):
    credits: tuple
    following: str
    sizes: str

    @property
    def bits(self):
        return "".join("0" if d == "0" else "1" for d in self.following)


def launches(words, rev, pending=0):
    """Read 23's book. Match its j-th payment to 40 to receipt j there."""
    books = A["P"]["decode"](words, rev)
    credits, following, sizes = [], [], []
    paid = heard = 0
    for incoming, group in groupby(books[23], key=lambda v: v > 0):
        run = list(group)
        assert 1 <= len(run) <= 3
        if incoming:
            assert paid == heard
            heard += len(run)
            continue
        for offset, peer in enumerate(run, 1):
            assert peer == -D[23][paid % 3]
            paid += 1
            if peer == -40:
                j = len(credits) + 1
                assert paid == 3 * j - 2
                assert heard - paid == len(run) - offset
                credits.append(heard)
                following.append(str(heard - paid))
                sizes.append(str(len(run)))
        assert paid == heard
    assert heard - paid == pending
    assert [v for v in books[40] if v > 0] == [23] * len(credits)
    return Launches(tuple(credits), "".join(following), "".join(sizes))


def period(word):
    """Least positive shift agreeing on the overlap, without a wraparound."""
    return next(p for p in range(1, len(word) + 1) if word[p:] == word[:-p])


def first(left, right):
    return next(
        i for i, (a, b) in enumerate(zip(left, right, strict=True), 1) if a != b
    )


def balanced(plain, extra, r):
    assert plain.following == plain.bits == "001000" + "101000" * (r - 1)
    assert plain.sizes == "112111" + "222111" * (r - 1)
    assert extra.following == extra.bits == "0" * (6 * r)
    assert extra.sizes == "112131" * r
    assert first(plain.bits, extra.bits) == first(plain.credits, extra.credits) == 3
    assert first(plain.sizes, extra.sizes) == 5
    assert period(plain.bits) == period(plain.sizes) == 6 * r - 2
    assert period(extra.bits) == 1 and period(extra.sizes) == (5 if r == 1 else 6)


def periods():
    """Check the periodic tails and possible overlaps analytically by residue."""
    for head, tail, skip in (("001000", "101000", 1), ("112111", "222111", 2)):
        # Starting just after skip, the word coincides with the repeated tail.
        assert head[skip:] == tail[skip:] and head[skip - 1] != tail[skip - 1]
        assert period(tail * 2) == 6
        # A proper overlap of length >=3 must reproduce the first triple.
        # Try starts 2..6 in the head and all six phases of the repeated tail.
        word = head + tail * 2
        assert [j for j in range(1, 12) if word[j : j + 3] == head[:3]] == [4, 10]
        # Each such start has at least five symbols left at every whole block end.
        assert all(word[j : j + 5] != head[:5] for j in (4, 10))
        assert head[:2] == head[-2:] == tail[-2:]
    assert period("112131" * 2) == 6


def insertion(opening, rev):
    """Check both sides of the 13/39 cut, including the split between groups."""
    A["cycle"](opening, rev)
    prefixes = []
    for extra in (0, 1):
        short = A["start"](opening, rev, 13, extra).run(13)
        long = A["start"](opening, rev, 33, extra).run(39)
        # The 26 additional service steps leave one receipt awaiting payout,
        # just as at the shorter cut. No payout in the suffix is split.
        for a, k in ((short, 0), (long, 1)):
            book = a.words[23]
            assert book[-2] < 3 <= book[-1]
            assert (sum(x >= 3 for x in book), sum(x < 3 for x in book)) == (
                9 + 18 * k,
                8 + 18 * k,
            )
        x = launches(short.report()[0], rev, 1)
        y = launches(long.report()[0], rev, 1)
        assert x.following == ("000" if extra else "001") and x.sizes == "112"
        assert y.following == x.following + ("000000" if extra else "000101")
        assert y.sizes == x.sizes + ("131112" if extra else "111222")
        prefixes.append((A["endpoints"](short), A["endpoints"](long)))
    assert prefixes[0] == prefixes[1]


def families():
    for key, opening, *rows in A["read"]():
        rev = key[0]
        assert key[1:] == [0, 0, 1, 113, 118]
        assert D[23] == (40, 10, 38) and opening[2][list(D).index(23)] == 0
        assert [row[0] for row in rows] == [
            [21, n, 38, n, 10, e] for n, e in product((40, 60, 80, 100, 120), (0, 1))
        ]
        insertion(opening, rev)
        for n in (20, 40, 60, 80, 100, 120):
            # 20 is the induction base. The other five amounts are native.
            pair = [A["start"](opening, rev, n, e).finish() for e in (0, 1)]
            assert A["endpoints"](pair[0]) == A["endpoints"](pair[1])
            for e, run in enumerate(pair):
                if n > 20:
                    assert [[21, n, 38, n, 10, e], *run.report()] in rows
            balanced(*(launches(run.report()[0], rev) for run in pair), n // 20)


def comparison(arm, n, s):
    """Range of s_j - r*j. Two midpoint contrasts cancel any affine change."""
    observed = s.following[3:10]
    assert (
        observed
        == {
            "O": "0001010",
            "L": "0001010",
            "E": "0000010",
            "M": "0002010",
            "X": "0000000",
        }[arm]
    )
    assert len(s.credits) == 3 * n // 10 + int(arm in "EML")
    optimum = 0 if arm == "X" else 2 if arm == "M" else 1
    residual = [t - 3 * j for j, t in enumerate(s.credits, 1)]
    assert max(residual) - min(residual) == optimum
    assert max(residual[3:10]) - min(residual[3:10]) == optimum
    j = 9 if arm == "E" else 7
    assert 2 * residual[j - 1] - residual[j - 2] - residual[j] == 2 * optimum
    assert s.bits[6] == "1" if arm == "M" else "2" not in s.following
    # Ternary harmonics with a free, constant phase offset on receipts 4..10.
    locked = {
        (a, b)
        for a, b in product(range(3), repeat=2)
        if len({(a * s.credits[j - 1] - b * j) % 3 for j in range(4, 11)}) == 1
    }
    assert locked == ({(0, 0), (1, 0), (2, 0)} if arm == "X" else {(0, 0)})


def enclosures(rev, arm, words, s):
    """Separate launch order on 23 from any hypothesis on transfer to 40."""
    book = A["P"]["decode"](words, rev)[23]
    sends = [i for i, x in enumerate(book, 1) if x == -40]
    ends = [0] + [
        i
        for i in range(1, len(book) + 1)
        if i == len(book) or (book[i - 1] > 0) != (book[i] > 0)
    ]
    assert s.credits[3:6] == (10, 13, 16) and sends[3:6] == [20, 26, 32]
    assert [sum(x > 0 for x in book[:i]) for i in ends[21:25]] == [15, 15, 16, 16]
    for j, a, b in ((5, 21, 24), (5, 18, 24) if arm == "X" else (8, 32, 37)):
        assert sends[j - 1] <= ends[a] < ends[b] <= sends[j]
        assert len({tuple(book[i - 2 : i]) for i in ends[a : b + 1]}) == b - a + 1


def check():
    periods()
    families()
    count = 0
    for rev, n, arm, _, words, _ in P["trials"]():
        s = launches(words, rev)
        comparison(arm, n, s)
        enclosures(rev, arm, words, s)
        count += 1
    assert count == 28
    print("20 native balanced trials and the insertion checks agree.")
    print(
        "28 matched launch histories. Least spreads in O, E, M, L, X are 1, 1, 2, 1, 0."
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
