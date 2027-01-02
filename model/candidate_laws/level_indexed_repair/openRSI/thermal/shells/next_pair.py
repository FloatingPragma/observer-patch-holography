"""Can the stopped detector at 23 also answer on the next two postings?"""

from fractions import Fraction as Q
from itertools import combinations
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
T = run_path(str(HERE / "triads.py"))
W = T["W"]
P = run_path(str(HERE.parent / "past_93.py"))


def lift(counts, rev, order, edges, frontier):
    """A nondecreasing addition to the dates, with zero width on every link."""
    assert all(i >= 78 for s, i in frontier if s == 23)
    offset = int(rev)
    jumps = [4 - offset, 22 - offset, 39, 58 - offset]
    for k in range(78, counts[23] + 2, 36):
        jumps.extend((k - offset, k + 16 - offset))
    c = {}
    for s, count in counts.items():
        for i in range(1, count + 1):
            c[s, i] = (
                sum(j <= i for j in jumps) if s == 23 else (i + 1) // 3 + int(s == 40)
            )
    for s, count in counts.items():
        assert all(c[s, i] <= c[s, i + 1] for i in range(1, count))
    assert all(c[u, j] >= c[s, i] for (s, u), d in order.items() for i, j in d.items())
    assert all(
        c[u, j] - c[s, i] == int(u == 40)
        for (s, u), d in edges.items()
        for i, j in d.items()
    )
    assert all(c[s, i + (72 if s == 23 else 12)] == c[s, i] + 4 for s, i in frontier)
    assert [c[23, i] - c[23, 33] for i in range(33, 41)] == [0] * 6 + [1, 1]


def spectra(slots, p):
    # The first six give all p-1 consecutive lags. The next two at
    # single steps give all p+1 consecutive lags.
    for readings, count in ((slots[:6], p), (slots, p + 2)):
        assert {b - a for a, b in combinations(readings, 2)} == set(range(1, count))
    assert Q((p - 1) * (p + 1), p + 2) > Q((p - 1) ** 2, p)
    # At the unattained infimum the last two would need two new
    # orthogonal answers in at most one unused Fourier direction.
    unused = set(range(p)) - set(slots[:6])
    assert unused == (set() if p == 6 else {5})
    if p == 7:
        assert (5 + 2) % p == 0 and slots[5] == slots[4] + 2
    # With more waiting, a single slow pair of levels separates
    # the coincident Fourier residues. The odd multiples give zero.
    for k in (1, 2, 7, 80):
        later = slots[:6] + [p * (1 + k), p * (1 + k) + 1]
        for a, b in combinations(later, 2):
            assert (b - a) % p or (b - a) % (2 * p * (1 + k)) == p * (1 + k)


def compare(o, rev, n):
    key = rev, 21, 38
    r = T["Replay"](o, rev, 21, n, 38, n).finish()
    edges, known = T["advances"](r)
    _, pairs = T["paths"](r, edges, key, n)
    pos = T["posts"](r)
    counts = {19: known[19][19], 23: len(r.words[23]), 40: known[40][40]}
    moved = {
        (s, u): {
            (pos[i] if s == 23 else i): (pos[j] if u == 23 else j)
            for i, j in items.items()
        }
        for (s, u), items in edges.items()
    }
    order, _ = T["advances"](r, True)
    frontier = T["seam"](o, key, n, True) if n >= 100 else set()
    lift(counts, rev, order, moved, frontier)
    for mode, gaps in [("SIGNED", [1] * 7), ("TIGHT", [1, 1, 1, 1, 2, 1, 1])]:
        width = sum(gaps[:5])
        slots = [sum(gaps[:i]) for i in range(8)]
        spectra(slots, width + 1)
        for signature, pair in zip(T[mode][key], pairs, strict=True):
            dates = T["dates"](
                moved,
                counts,
                frontier,
                signature,
                pair,
                width,
                order=order,
                window=(33, gaps, pos[1:], max(gaps)),
            )
            assert [dates[23, i] - dates[23, 33] for i in range(33, 41)] == slots
    book = P["decode"](r.report()[0], rev)[23]
    return r.report(), [tuple(book[i - 2 : i]) for i in range(33, 41)]


def check():
    data = W["R"]["read"](HERE / "warning.json.gz", W["DIGEST"])
    assert [k for k, *_ in data] == [[rev, 0, 0, 1, 113, 118] for rev in (False, True)]
    labels = {}
    for cfg, o, *rows in data:
        native = {
            n: (w, raw)
            for (a, n, b, m), w, raw in rows
            if (a, b) == (21, 38) and m == n
        }
        rev = cfg[0]
        for n in (40, 60, 80, 100, 120):
            books, answers = compare(o, rev, n)
            if n <= 80:
                assert books == native[n]
            assert len(set(answers)) == 8 and answers == labels.setdefault(rev, answers)
    assert labels[False][:4] == labels[True][:4]
    assert set(labels[False]) & set(labels[True]) == set(
        labels[False][:4] + [(-40, -10)]
    )
    for rev in (False, True):
        assert set(labels[rev][4:6]).isdisjoint(labels[not rev][:6])
    assert labels[False][6:] == [(38, -40), (-40, -10)]
    assert labels[True][6:] == [(10, -40), (-40, -10)]
    print(
        "At 23 both subsequent answers are new. Both priorities, 60 date assignments and the arbitrary wait construction verified."
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
