"""Integer-check the W dipoles and enclose all four face areas and their volume."""

from collections import deque
from fractions import Fraction as F
from itertools import combinations
from math import isqrt
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
SURVEY = run_path(str(HERE.parents[1] / "read.py"))
load, det = SURVEY["load"], SURVEY["det"]
SCALE = 10**16


def check(width, cert, book, show_exact=False):
    names, doors = cert["names"], cert["doors"]
    n = len(names)
    pos = {h: i for i, h in enumerate(names)}
    assert len(pos) == len(doors) == {"3": 160, "5": 250}[width]
    assert all(len(out) == 3 and all(0 <= j <= n for j in out) for out in doors)
    assert all(
        doors[j].count(i) == out.count(j)
        for i, out in enumerate(doors)
        for j in out
        if j != n
    )
    # The finite Dirichlet energy is positive definite as all working components reach ground.
    seen = {i for i, adj in enumerate(doors) if n in adj}
    assert len(seen) == {"3": 40, "5": 50}[width]
    q = deque(seen)
    while q:
        for j in doors[q.popleft()]:
            if j != n and j not in seen:
                q.append(j)
                seen.add(j)
    assert len(seen) == n
    for h, r in book["roster"].items():
        i = pos[int(h)]
        assert [names[j] if j < n else None for j in doors[i]] == r["doors"]
    w, *others = cert["landmarks"]
    assert book["landmarks"][:4] == [w, *others] and len({w, *others}) == 4
    solutions = {}
    for h in others:
        col = cert["dipoles"][str(h)]
        d = col["den"]
        num = col["num"]
        assert d > 0 and len(num) == n
        v = num + [0]
        for i, row in enumerate(doors):
            assert 3 * v[i] - sum(v[j] for j in row) == d * (
                int(names[i] == h) - int(names[i] == w)
            )
        solutions[h] = {u: F(num[pos[u]] - num[pos[w]], d) for u in others}
    # BᵀL⁻¹B, with B's columns e_j−e_W.
    gram = [[solutions[v][u] for v in others] for u in others]
    assert all(gram[i][j] == gram[j][i] for i in range(3) for j in range(3))
    assert all(det([r[:k] for r in gram[:k]]) > 0 for k in range(1, 4))
    labels = [w, *others]
    squared = {
        (u, v): (
            (solutions[u][u] if u != w else 0)
            + (solutions[v][v] if v != w else 0)
            - (2 * solutions[u][v] if w not in (u, v) else 0)
        )
        for u in labels
        for v in labels
    }

    def triangle(i, j, k):
        x, y, z = squared[i, j], squared[i, k], squared[j, k]
        area2 = (4 * x * y - (x + y - z) ** 2) / 16
        assert area2 > 0
        return area2

    faces = [triangle(*trio) for trio in combinations(labels, 3)]
    volume2 = det(gram) / 36
    if show_exact:
        print("Exact area = " + " + ".join(f"sqrt({v})" for v in faces))
        print(f"Exact volume = sqrt({volume2})")

    def enclose(val):
        t = isqrt(val.numerator * SCALE * SCALE // val.denominator)
        assert (
            t * t * val.denominator
            <= val.numerator * SCALE * SCALE
            < (t + 1) ** 2 * val.denominator
        )
        return t, t + 1

    area = tuple(map(sum, zip(*(enclose(v) for v in faces))))
    volume = enclose(volume2)

    def show(pair):
        return "–".join(f"{t // SCALE}.{t % SCALE:016d}" for t in pair)

    print(
        f"Collar {width}, squared work distances: "
        + ", ".join(f"{float(squared[i, j]):.9f}" for i, j in combinations(labels, 2))
    )
    print(f"  Area {show(area)}, volume {show(volume)}")
    print("  Face areas " + ", ".join(show(enclose(v)) for v in faces))


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--exact"]):
        raise SystemExit("Enable assertions; --exact also prints the exact radicals.")
    exact = load(HERE / "dipoles.json.gz")
    native = load(HERE.parent / "books.json.gz")
    assert set(exact) == set(native) == {"3", "5"}
    for w, x in exact.items():
        check(w, x, native[w], bool(sys.argv[1:]))
