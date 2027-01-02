"""Compare first arrivals through both branches, including ties and late paths."""

from collections import Counter
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
J = run_path(str(HERE / "forty.py"))
P = J["P"]
B, W, T = P["B"], P["W"], P["T"]
OUT = (19, 8, 21, 38, 23, 40)
OTHER = (19, 8, 3, 10, 23, 40)


def project(w):
    branches = {
        frozenset(edge) for path in (OUT, OTHER) for edge in zip(path, path[1:])
    }
    assert {frozenset((u, v)) for u, row in w.items() for v in row if v > 0} <= branches
    return J["project"](w)[0]


def arrive(w, path, i):
    # Each leaf alternates a receipt and an issue, including collecting issues.
    for u, v in ((19, 8), (40, 23)):
        assert set(w[u][::2]) == {v} and max(w[u][1::2]) <= 0
    try:
        entry = T["after"](w, path, 2 * i - 1)
    except ValueError:  # No further issue in this direction in the book.
        return None
    assert entry % 2
    return (entry + 1) // 2


def fresh(w, marks, i, k, increments, rival):
    j = i + 2
    assert arrive(w, OUT, i) == j and arrive(w, OUT[::-1], j) == k
    assert (arrive(w, OTHER, i), arrive(w, OTHER[::-1], j)) == rival
    assert marks[40].index(i) + 1 == j
    assert marks[19].index(j) + 1 == k
    assert marks[19][i - 1] == 1
    segment = marks[19][i - 1 : k]
    assert Counter(b - a for a, b in zip(segment, segment[1:])) == increments


def measured(rev, words, raw, start):
    w = B["P"]["decode"](words, rev)
    marks = project(w)
    assert [marks[19], marks[40]] == B["F"]["clip"](raw, start)
    return w, marks


def compare(rev, words, raw, start, u, v, small=False):
    w, m = measured(rev, words, raw, start)
    if (u, v) == (21, 10):
        fresh(w, m, 2, 6, {0: 3, 3: 1}, (4, None if small else 7))
        if not small:
            fresh(w, m, 5, 9, {0: 2, 3: 2}, (7, 9))
    elif (u, v) == (21, 38):
        fresh(w, m, 2, 5, {0: 2, 3: 1}, (6, 6))
    else:
        assert (u, v) == (3, 38)
        if small:
            assert arrive(w, OUT, 2) == arrive(w, OTHER, 2) == 4
            assert arrive(w, OUT[::-1], 4) is None
            assert arrive(w, OTHER[::-1], 4) == m[19].index(4) + 1 == 6
        else:
            fresh(w, m, 5, 8, {0: 1, 3: 2}, (7, 8))


def panels():
    seen = Counter()
    for key, opening, *cases in W["R"]["read"](HERE / "warning.json.gz", W["DIGEST"]):
        for (u, x, v, y), words, raw in cases:
            if x != y or (u, v) == (3, 10):
                continue
            assert key[3] == 1 and x == y
            compare(key[0], words, raw, opening[0], u, v, small=x == 20)
            seen[x, key[0], u, v] += 1
    for size, (name, digest) in B["PANELS"].items():
        for key, *cases in W["R"]["read"](HERE / (name + ".json.gz"), digest):
            for (u, x, v, y), start, (words, raw) in cases:
                if x != y or (u, v) == (3, 10):
                    continue
                assert key[3] == 1 and x == size
                compare(key[0], words, raw, start, u, v)
                seen[x, key[0], u, v] += 1
    assert seen == Counter(
        (n, rev, u, v)
        for n in (20, 40, 60, 80, 1820, 3120)
        for rev in (False, True)
        for u, v in ((21, 10), (21, 38), (3, 38))
    )
    shifts = 0
    for key, *rows in B["F"]["read"]():
        if key[3] == 1:
            for grants, start, (words, raw) in rows[11:]:
                u, x, v, y = grants
                assert (u, x, y) == (21, 936, 104)
                compare(key[0], words, raw, start, u, v)
                shifts += 1
    assert shifts == 4
    print(len(seen), "balanced and", shifts, "shifted comparisons")


def contrast():
    panel = T["load"](T["EX"] / "two_readings.json.gz", T["PANEL"])
    drives = T["load"](P["E"]["SKY"] / "drives.json.gz", T["DRIVES"])
    counts = Counter()
    for record, q in zip(panel, drives, strict=True):
        if record[2] != record[3]:
            continue
        w = T["decode"](record, q[3])
        m = project(w)
        for i, j, k, back in ((2, 8, 6, 10), (5, 15, 9, 16)):
            assert (arrive(w, OUT, i), arrive(w, OUT[::-1], j)) == (j, k)
            assert (arrive(w, OTHER, i), arrive(w, OTHER[::-1], j)) == (j - 1, k - 1)
            assert m[40].index(i) + 1 == j - 1 and m[40][j - 1] == i
            assert m[19].index(back) + 1 == k - 1 and m[19][k - 1] == back
            segment = m[19][i - 1 : k]
            assert Counter(b - a for a, b in zip(segment, segment[1:])) == {0: 2, 3: 2}
        counts[record[0]] += 1
    assert counts == {False: 72, True: 72}
    print("104 contrast by priority", dict(counts))


def check():
    contrast()
    panels()


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    check()
