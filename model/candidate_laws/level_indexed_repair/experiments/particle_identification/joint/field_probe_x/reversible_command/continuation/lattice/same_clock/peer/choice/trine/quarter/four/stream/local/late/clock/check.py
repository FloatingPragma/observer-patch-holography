"""Compare first round trips on four archived copies and test the sharp bound."""

from gzip import decompress
from hashlib import sha256
from itertools import accumulate
import json
from pathlib import Path


def word(row, trial, u):
    i = row["ids"].index(u)
    return tuple(
        ("-", row["near"][i][op]) if op < 3 else ("+", row["order"][i][op - 3])
        for op in bytes.fromhex(trial["words"][i])
    )


def compare(books, dates):
    # Book order: reference, detour test, direct test. The references coincide.
    trips, gaps = [], []
    for w, t in zip(books, dates, strict=True):
        assert len(t) == len(w) and all(x <= y for x, y in zip(t, t[1:]))
        a, b = (t[w.index(("-", i))] for i in (3, 5))
        c, d = (t[w.index(("+", i))] for i in (3, 5))
        trips.append((c - a, d - b))
        gaps.append((b - a, c - d))
    assert gaps[1][0] == gaps[2][0]
    changes = tuple(x - y for p in trips[1:] for x, y in zip(p, trips[0]))
    a, b, c, d = changes
    assert a - b - c + d == gaps[1][1] - gaps[2][1]
    assert 4 * max(map(abs, changes)) >= abs(a - b - c + d)
    return changes, gaps[1][1], gaps[2][1]


def audit(row):
    key, rev = row["key"], row["reverse"]
    n = row["before"]["receipts"]
    assert n == {"B": 43857, "C": 43860}[key]
    references, tests = [], {}
    for choice in row["choices"]:
        detour = choice["site"] == (8 if key == "B" else 10)
        ref, test = choice["trials"]
        references.append((ref["words"][0], ref["marks"], ref["report"]))
        tests[detour] = test
        assert word(row, choice, 0) == word(row, choice, 5) == ()
        assert ref["words"][1:] == test["words"][1:]
        branch = (
            (("+", 0), ("-", 10), ("+", 10), ("-", 0))
            if detour
            else (("+", 0), ("-", 0))
        )
        assert word(row, test, 3)[: len(branch)] == branch
        assert word(row, test, 5) == (("+", 0), ("-", 0))
        for j, trial in enumerate((ref, test)):
            w = word(row, trial, 0)
            assert w[:2] == (("-", 7), ("-", 3))
            assert w[2] == (("-", 5) if j else ("+", 3))
            # The mark sent on the only issue to 5 returns in the direct frame.
            mark = n + sum(sign == "+" for sign, _ in w[: w.index(("-", 5))])
            assert mark == n + 1 - j
            sent = trial["report"]["direct"]
            assert sent[0] == sent[2] == mark
    assert references[0] == references[1]
    assert tests[True]["report"]["grants"] == tests[False]["report"]["grants"]
    books = [word(row, trial, 0) for trial in (ref, tests[True], tests[False])]
    assert books[0][2:5] == (("+", 3), ("-", 5), ("+", 5))
    assert books[1][3:6] == (("+", 5), ("-", 7), ("+", 3))
    pair = (("+", 3), ("+", 5))
    assert books[2][3:6] == (pair[::-1] if rev else pair) + (("-", 7),)

    credits = [list(accumulate(int(sign == "+") for sign, _ in w)) for w in books]
    result = compare(books, credits)
    assert result == (((1, 0, 1, 0), 1, 1) if rev else ((1, 0, 0, 1), 1, -1))
    print(key, "reversed" if rev else "ordinary", "credit changes and gaps", result)

    # Constructed local dates only. First show sharpness with a same-intake tie.
    reference = [0, 1, 14, 15, 25, 26, 27]
    dates = [reference, [0, 1, 2, 11, 13, 15, 16], [0, 1, 2, 13, 13, 14, 15]]
    if not rev:
        assert compare(books, dates) == ((1, -1, -1, 1), 4, 0)
    else:
        # Identical prefixes up to and including the first return from 5.
        assert books[1][:4] == books[2][:4]
        assert tests[True]["marks"][0] == tests[False]["marks"][0]
        dates = [reference, [0, 1, 2, 12, 14, 16, 17], [0, 1, 2, 12, 12, 13, 14]]
        assert dates[1][:4] == dates[2][:4]
        assert compare(books, dates) == ((2, 0, -2, 0), 4, 0)
        # Giving the direct intake a two-unit spread can hide the detour.
        dates = [reference, [0, 1, 2, 12, 13, 14, 15], [0, 1, 2, 12, 14, 15, 16]]
        assert compare(books, dates) == ((0, 0, 0, 0), 2, 2)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    raw = decompress(
        (Path(__file__).resolve().parents[1] / "late.json.gz").read_bytes()
    )
    assert sha256(raw).hexdigest() == (
        "07a5fc6f9485fe8a7658000d4e0df3296810c8b6ea74d7592d074b73ad163ce7"
    )
    rows = [r for r in json.loads(raw) if r["key"] in ("B", "C")]
    assert {(r["key"], r["reverse"]) for r in rows} == {
        (k, rev) for k in ("B", "C") for rev in (False, True)
    }
    for row in rows:
        audit(row)
