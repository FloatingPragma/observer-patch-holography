"""Compare the two longest paths with the observed payments between 106 and 77."""

from collections import Counter
from itertools import pairwise
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
R = run_path(str(HERE / "read.py"))
P = R["P"]
PATHS = R["PATHS"]
COUNTS = R["COUNTS"]
CHAIN = R["T"]["CHAIN"]


def timing(w, r, marks, half):
    # Check existence, then necessity, with separate arguments.
    tape = CHAIN["count"](w, r["sink"])[0]
    CHAIN["closes"](w, r, tape)
    P["prove"](w, r, marks, half)


def contact(w, r, delivered):
    # Ask 106 for its count through the last signed entry at each named credit.
    n = r["start"]["106"][0]
    assert n == 25
    totals = {}
    paid = 0
    for inc, v in w[106]:
        n += inc
        paid += v == 77
        totals[n] = paid
    return tuple(totals[q] for q in delivered)


def check(size):
    sums = Counter()
    turns = {}
    distinct = 0
    examples = {}
    one = "0-14-27-29-31-44-46-50"
    two = "0-14-27-29-31-44-46-71"
    for (mode, tag, k), w, r, p in R["trials"](size):
        marks, a, b, m, q = R["sample"](w, r, p)
        assert r["start"]["131"][0] == 23 and r["start"]["170"][0] == 16
        assert marks[2][0] > 32 and marks[2][1] > 44
        assert sum(x for x, _ in w[170][:31]) == 16 and w[170][30][0]
        payers = [i for i, x in enumerate(w[170]) if x == (0, 131)]
        src = P["marked"](w, r, 170, 135)
        assert all(payers[i - 1] == src[j - 1][1] + 1 for j, i in P["TEST"])
        u, v = PATHS["lengths"](w)
        assert u == v
        first, later, both = u
        assert first == 6 and later in (24, 26) and both == first + later
        short = later == 24
        early, late = PATHS["flags"](w[170])
        assert short == (early or late)
        cuts_b, cuts_a = COUNTS["frontiers"](w)

        def read(cuts, peer):
            return tuple(
                r["start"][str(peer)][0] + sum(x for x, _ in w[peer][: stop[peer] + 1])
                for stop in cuts
            )

        assert a == read(cuts_a, 106) == read(cuts_b, 106)
        assert b == read(cuts_b, 77) == read(cuts_a, 77)
        total = R["totals"](w, cuts_a, cuts_b)
        assert contact(w, r, a) == total
        if mode in ("plain", "turn"):
            assert not early
            assert short == ({44, 50, 71} <= set(map(int, k.split("-"))))
            assert a == (27, 31, 45 if short else 46)
            assert short == (b == (53, 59, 78)) == (m == 39) == (q == (22, 25, 32))
            assert total == (3, 6, 18 if short else 19)
            saved = marks, a, b, m, q, u, total
            if mode == "plain":
                turns[tag, k] = saved, w[106]
            else:
                before, word = turns[tag, k]
                assert saved == before
                distinct += word != w[106]
        else:
            assert short
        if tag == "A" and k in (one, two) and mode.startswith("load"):
            # Only the two signed prefixes through the final matched receipts
            # and their reports of each other. Compare outside readings separately.
            panel = []
            for reader, partner, ordinal in ((131, 170, 6), (170, 135, 8)):
                n, j, _ = P["marked"](w, r, reader, partner)[ordinal - 1]
                count = n - r["start"][str(reader)][0]
                panel.append((w[reader][: j + 1], p["170-131"][str(reader)][:count]))
            examples[mode, k] = panel, total, a, b
        timing(w, r, marks, later // 2)
        sums[mode, total, early, late] += 1
    assert distinct == 24
    if size == 8:
        x, y, z = (
            examples["load77", one],
            examples["load106", one],
            examples["load106", two],
        )
        assert x[0] == y[0] == z[0]
        assert x[1:] == ((4, 6, 18), (28, 30, 45), (53, 59, 79))
        assert y[1:] == ((5, 8, 18), (29, 32, 45), (54, 60, 78))
        assert z[1:] == ((5, 8, 17), (29, 32, 44), (54, 59, 77))
    assert (
        sum(
            n
            for (m, t, e, last), n in sums.items()
            if m.startswith("load") and not last
        )
        == {8: 10, 9: 12}[size]
    )
    for mode in R["SET"]["MODES"]:
        counts = Counter()
        for (which, t, earlier, final), n in sums.items():
            if mode == which:
                counts[t] += n
        assert sum(counts.values()) == 24
        if mode == "load106":
            assert counts == {
                (5, 8, 17): 9 if size == 8 else 6,
                (5, 8, 18): 3 if size == 8 else 6,
                (5, 8, 20): 12,
            }
        else:
            first = 4 if mode == "load77" else 3
            assert counts == {(first, 6, 18): 6, (first, 6, 19): 18}
        diffs = Counter()
        for t, n in counts.items():
            z = tuple(j - i for i, j in pairwise(t))
            diffs[z] += n
        print(size, mode, counts, diffs, flush=True)
    print(
        size,
        "different books at 106",
        distinct,
        "load misses",
        sum(
            n
            for (m, t, earlier, final), n in sums.items()
            if m.startswith("load") and not final
        ),
        flush=True,
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check(9)
    check(8)
