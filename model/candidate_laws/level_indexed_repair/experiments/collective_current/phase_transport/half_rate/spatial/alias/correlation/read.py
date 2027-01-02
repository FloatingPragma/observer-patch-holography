"""Two neighbouring signs on one local clock and their lag contrast."""

from collections import Counter
from itertools import accumulate, groupby, product
from pathlib import Path
from runpy import run_path

LAB = run_path(str(Path(__file__).resolve().parents[3] / "independent_time/read.py"))
FO = tuple(map("".join, product("fo", repeat=3)))


def groups(words):
    return [bytes(g) for b, g in groupby(words, lambda x: x % 8 >= 3) if b]


def variation(q, k):
    return sum((len(x) - len(y)) ** 2 for x, y in zip(q, q[k:]))


def census(pages):
    """Every available intake and arbitrary decoding of the one count."""
    assert len(pages["fff"]) == 52
    found = []
    for w in sorted(pages["fff"]):
        columns = [accumulate(map(len, groups(pages[t][w]))) for t in FO]
        for n, vector in enumerate(zip(*columns), 1):
            if len(set(vector)) == 1:
                continue
            for a, b in ((0, 1), (1, 2), (0, 2)):
                yes = {v for t, v in zip(FO, vector, strict=True) if t[a] == t[b]}
                no = {v for t, v in zip(FO, vector, strict=True) if t[a] != t[b]}
                if yes.isdisjoint(no):
                    found.append((w, n, a, b))
    assert found == [(65165, 42, 1, 2), (65255, 34, 0, 1)]


def quarter(panel):
    seen = {}
    for t in FO:
        left, middle, right = (1 if a == "o" else -1 for a in t)
        a, b = (
            sum(panel[t, j][1][:n]) - base for j, n, base in ((0, 34, 50), (1, 42, 62))
        )
        assert (a, b) == ((middle - left) // 2, (right - middle) // 2)
        assert left * middle * right == middle * (-1) ** (a * a + b * b)
        seen.setdefault((a, b), []).append(t)
    assert len(seen) == 7 and seen[0, 0] == ["fff", "ooo"]


def test(data, level, scan):
    _, readers, circuits, chart, _ = LAB["LAB"]["layout"](level)
    workers = tuple(r[3] for r in circuits[:2])
    assert workers == ((65255, 65165) if level == 202 else (1623, 1995))
    panel, errors = {}, Counter()
    full = {}
    for name, row in data[f"{level}/{scan}"].items():
        books, _ = LAB["validate_release"](chart, circuits, name, row)
        if name in FO:
            full[name] = books
        early = []
        for (u, c, p, s), mode in zip(readers, name, strict=True):
            a, b = groups(books[u])[:2]
            pair = [{chart[u][1][j % 8 - 3] for j in z} for z in (a, b)]
            assert p in pair[0] and s in pair[1]
            early.append(tuple(int(c in g) for g in pair))
            assert early[-1] == tuple(map(int, LAB["EXPECTED"][mode][:2]))
        for i, w in enumerate(workers):
            n = (34, 42)[i]
            y = groups(books[w])
            count = list(map(len, y))
            d = early[i + 1][1] - early[i][0]
            ok = sum(count[:n]) == (50, 62)[i] + d
            if name not in FO:
                errors[i, ok] += 1
                continue
            panel[name, i] = y, count, d
            if level == 202:
                assert ok and count[n - 1] - count[n - 8] == d
    for i, w in enumerate(workers):
        n = (34, 42)[i]
        possible = [
            k
            for k in range(1, min(len(panel[t, i][0]) for t in FO) + 1)
            if len({sum(panel[t, i][1][:k]) - panel[t, i][2] for t in FO}) == 1
        ]
        assert possible == ([n] if level == 202 else [])
        print(level, scan, w, "possible intakes", possible)
        if level == 5:
            continue
        names = {t[i : i + 2]: t for t in FO if t[2 - 2 * i] == "f"}
        assert len(names) == 4
        for t in FO:
            assert panel[t, i] == panel[names[t[i : i + 2]], i]
        pages = [panel[names[key], i][0] for key in ("ff", "fo", "of", "oo")]
        for k, (x, y, z, v) in enumerate(zip(*pages, strict=True), 1):
            if k <= n - 7:
                assert x == y and z == v and x != z
            elif k in (n, n + 1):
                assert x == z and y == v and x != y
            else:
                assert x == y == z == v
        mixed = []
        for k in range(1, 10):
            vals = [variation(p, k) for p in pages]
            mixed.append(vals[0] + vals[3] - vals[1] - vals[2])
            if k == 7:
                assert [v - vals[0] for v in vals] == [0, -2, 3, -1]
                assert vals[0] == ((78, 126), (112, 116))[scan][i]
                print("lag seven", vals)
            if k == 8:
                for p, r in zip(pages, vals, strict=True):
                    assert r * (len(p) - 7) < variation(p, 7) * (len(p) - 8)
        assert mixed == [0] * 6 + [-2, 4, 0]
    if level == 202:
        census(full)
        quarter(panel)
        print("P/S extension to other settings", errors)
        assert errors == {(0, True): 36, (0, False): 20, (1, True): 30, (1, False): 26}


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    archive = LAB["load"]()
    for level, scan in product((202, 5), (0, 1)):
        test(archive, level, scan)
