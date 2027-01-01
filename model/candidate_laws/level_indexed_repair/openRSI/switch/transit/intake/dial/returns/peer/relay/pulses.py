"""Compare two observers' local pulse periods on three matched payments."""

from collections import Counter
from fractions import Fraction
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
T = run_path(str(HERE / "trials.py"))
TEST = ((2, 1), (3, 2), (8, 6))


def marked(w, r, u, v):
    """Lifetime receipt, position in the signed book and whether it closes."""
    n = r["start"][str(u)][0]
    rows = []
    for i, (inc, peer) in enumerate(w[u]):
        n += inc
        if inc and peer == v:
            rows.append((n, i, i + 1 == len(w[u]) or not w[u][i + 1][0]))
    return rows


def read(w, r):
    a = marked(w, r, 131, 170)
    b = marked(w, r, 170, 135)
    sends = [i for i, event in enumerate(w[170]) if event == (0, 131)]
    assert len(a) == len(sends)
    # Match the two books directly, then check the general close matcher.
    start = {u: r["start"][str(u)][0] for u in (131, 170)}
    graph = T["F"]["D"]["boundary"](w, start, {})[0]
    marks = []
    for j, i in TEST:
        t, _, end = a[i - 1]
        s, k, launch = b[j - 1]
        assert end and launch
        issue = sends[i - 1]
        assert 1 <= issue - k <= 3
        assert all(not inc for inc, _ in w[170][k + 1 : issue + 1])
        assert (131, t) in graph[170, s]
        marks.append((s, t))
    return tuple(marks)


def check_bound():
    # Normalize the first period of 170 to one. Each row gives a feasible
    # boundary case for just these three arrows. The reference delay is 1.
    assert tuple(5 * TEST[1][k] - 4 * TEST[0][k] - TEST[2][k] for k in (0, 1)) == (
        -1,
        0,
    )
    for h in (Fraction(0), Fraction(1, 20), Fraction(1, 9)):
        delta = (1 - 9 * h) / (5 + 4 * h)
        x = 1 + delta
        a = (1, 1 + x, 1 + x + 4 * x * (1 + h))
        b = (0, 1, 1 + 5 * (1 - h))
        assert tuple(t - s for t, s in zip(a, b)) == (1, 1 + delta, 1)


def prove(w, r, marks, later):
    """Use the same 36 resident books to eliminate all directed delays."""
    area = T["neighbourhood"](r, 4)
    assert len(area) == 36
    start = {u: r["start"][str(u)][0] for u in area}
    graph = T["F"]["D"]["boundary"](w, start, {})[0]
    edges = [(s, t) for s, targets in graph.items() for t in sorted(targets)]
    p = T["P"]
    basis = {}
    paths, roots = p["CLOSE"]["forest"](edges, basis)
    unit = {(131, 170): 1, (170, 131): 1}

    def check(u, i, j, count):
        x, y = (u, i), (u, j)
        assert roots[x] == roots[y]
        interval = p["add"](paths[y], paths[x], -1)
        assert not p["reduce_row"](p["add"](interval, unit, -count), basis)

    check(131, 28, 29, 1)
    for u, values in zip((170, 131), zip(*marks)):
        x, y, z = values
        check(u, x, y, 3)
        check(u, y, z, later)


def main():
    check_bound()
    base = {}
    for size, turn in ((2, False), (3, False), (4, False), (5, False), (5, True)):
        results = Counter()
        stops = Counter()
        for key, w, r, _ in T["trials"](size, turn):
            extras = set(map(int, key.split("/")[1].split("-")))
            later = 12 if {44, 50, 71} <= extras else 13
            marks = read(w, r)
            if not turn:
                prove(w, r, marks, later)
            else:
                # check.py verifies exact equality of the two close graphs.
                assert base[key] == marks
            if size == 5 and not turn:
                base[key] = marks
            results[later] += 1
            stops[marks] += 1
        assert sum(results.values()) == {2: 198, 3: 660, 4: 1485, 5: 321}[size]
        assert results[12] == {2: 0, 3: 3, 4: 27, 5: 30}[size]
        print(size, turn, results, len(stops), flush=True)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
