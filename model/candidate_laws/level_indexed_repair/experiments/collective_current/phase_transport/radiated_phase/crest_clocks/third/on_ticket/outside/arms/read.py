"""Check the frozen forecasts against the other panel and the source's local counter."""

import gzip
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
LAB = run_path(str(HERE / "predict.py"))
F, P, R = (LAB[k] for k in ("F", "P", "R"))
decode = LAB["decode"]


def audit(row):
    # The two groups share only release identifiers. Check each contact
    # inside the archive against the complete unmarked book at its far end.
    p, r = map(set, row["arms"])
    assert len(p) == len(r) == 25 and p.isdisjoint(r) and P in p and R in r
    panel = {int(u): decode(row, int(u)) for u in row["books"]}
    assert F not in p | r and set(panel) == p | r | {F}
    for group, small in zip((p, r), row["small"], strict=True):
        assert len(small) == 19 and set(small) < group
    for u, (near, order, w) in panel.items():
        assert w and max(w) < 6 and len(set(near)) == 3 and set(near) == set(order)
        for k, v in enumerate(near):
            if v in panel:
                _, other, tape = panel[v]
                assert w.count(k) == tape.count(3+other.index(u))


def test(row, predictions):
    marks = LAB["release"](row)
    actual = LAB["reader"](row, 1, marks)
    assert actual and actual[0, 1] == (4, True)
    near, _, word = decode(row, F)
    issues = [i for i, t in enumerate(word) if t == near.index(R)]

    def segment(a, b):
        return word[issues[a-1]:issues[b-1]+1]

    assert marks[:2] == [(1, 1), (2, 2)]
    fixed = raw_wrong = fixed_wrong = 0
    repeats = []
    for (i, j), v in predictions.items():
        if (i, j) == (0, 1):
            continue
        length, forced = actual[i, j]
        assert length == 4*v
        a, b = marks[i][1], marks[j][1]
        fixed += forced
        if b-a != v:
            raw_wrong += 1
            if forced:
                fixed_wrong += 1
                if segment(a, b) == segment(1, 2):
                    assert b == a+1 and v == 2
                    repeats.append(a)
    return len(marks), len(predictions)-1, fixed, raw_wrong, fixed_wrong, tuple(repeats)


def double(row):
    marks = LAB["release"](row)
    assert marks[marks.index((198, 198))+1] == (199, 199)
    a = marks.index((198, 198))
    for k in (0, 1):
        narrow = LAB["reader"](row, k, marks, "small")
        assert narrow is not None
        assert narrow[a, a+1] == (8, k == 0)

    for u, expected in ((F, (2, 2)), (P, (2, 3)), (R, (2, 2))):
        near, order, w = decode(row, u)
        mark = near.index(R) if u == F else 3+order.index(F)
        at = [i for i, t in enumerate(w) if t == mark]
        intakes = []
        for n in (1, 198):
            left, right = at[n-1], at[n]
            assert right-left == 6 and sum(t >= 3 for t in w[left+1:right+1]) == 3
            intakes.append(sum(w[i-1] < 3 <= w[i] for i in range(left+1, right+1)))
            if u == F:
                assert w[left:right+1] == bytes((1, 3, 2, 4, 5, 0, 1))
        assert tuple(intakes) == expected

    # Same last 15 entries at the starting mark and the same six new
    # entries. An additive clock with only that memory sees one duration.
    near, order, w = decode(row, F)
    at = [i for i, t in enumerate(w) if t == near.index(R)]
    left, right = at[65], at[198]
    assert w[left-14:left+7] == w[right-14:right+7]
    assert w[left-15] != w[right-15]
    for k in (0, 1):
        times = LAB["reader"](row, k, marks)
        for n, length in ((66, 4), (199, 8)):
            j = marks.index((n, n))
            assert marks[j+1] == (n+1, n+1)
            assert times[j, j+1] == (length, True)

    # These are the original station records, enlarged to two new panels.
    old = json.loads(gzip.decompress((HERE.parent / "pair.json.gz").read_bytes()))
    books = old["64/1/6/blank"]["books"]
    for u in books.keys() & row["books"].keys():
        assert row["books"][u] == books[u]


def check():
    rows = LAB["load"]()
    forecasts = {k: LAB["predict"](row) for k, row in rows.items() if k != "64/1"}
    assert LAB["commitment"](forecasts) == LAB["TRANSFER"]
    for row in rows.values():
        audit(row)
    results = {key: test(rows[key], forecast) for key, forecast in forecasts.items()}
    for key, line in results.items():
        print(key, line)
    assert results == {
        "46/0": (19, 71, 51, 14, 0, ()),
        "46/1": (22, 90, 51, 33, 0, ()),
        "54/0": (29, 148, 100, 65, 17, ()),
        "54/1": (32, 163, 83, 80, 0, ()),
        "62/0": (43, 251, 143, 143, 49, ()),
        "62/1": (45, 217, 127, 109, 33, (193,)),
        "66/0": (56, 304, 176, 183, 72, (198,)),
        "66/1": (53, 302, 174, 181, 70, (201,)),
    }
    original = rows["64/1"]
    assert test(original, LAB["predict"](original)) == (53, 306, 178, 185, 74, (198, 199))
    double(original)
    print("1546 matching counts. Both groups fix 905 ratios, 241 disagree with raw spacing.")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
