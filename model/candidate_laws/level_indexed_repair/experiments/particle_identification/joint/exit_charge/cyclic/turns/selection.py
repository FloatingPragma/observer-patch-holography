"""Reproduce the apparatus selection from the older isolated launches alone."""

from itertools import combinations, permutations
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
PARENT = run_path(str(HERE.parent / "read.py"))


def orbit(h, a, b):
    points = [h]
    for x in points:
        for image in (a[x], b[x]):
            if image not in points:
                points.append(image)
    return points


def action(points, a, b):
    generators = [tuple(points.index(c[h]) for h in points) for c in (a, b)]
    result = [tuple(range(len(points)))]
    for p in result:
        for g in generators:
            q = tuple(g[i] for i in p)
            if q not in result:
                result.append(q)
    return len(result)


def verify():
    data = PARENT["load"](PARENT["PARTICLES"] / "charge/buried_target/books.json.gz")
    doors, recurrent, advance, exit_at = PARENT["calibration"](data)
    sites = range(6)

    def reports(h, i):
        return doors[i][h[i]-1] == i+6

    def answers(h, order):
        x = h
        row = []
        for i in order:
            row.append(exit_at[x, i])
            x = advance[x, i]
        assert x == h and sorted(row) == list(sites)
        return row

    def stop(domain, i):
        result = {}
        for h in domain:
            x = h
            for _ in recurrent:
                x = advance[x, i]
                if x in domain:
                    result[h] = x
                    break
        assert set(result.values()) == domain
        return result

    start, = (h for h in recurrent if all(reports(h, i) for i in sites))
    for h in recurrent:
        answers(h, sites)
    selected = []
    for crew in combinations(sites, 3):
        points = {h for h in recurrent if all(reports(h, i) for i in crew)}
        moves = [stop(points, i) for i in sites]
        for i, j in combinations(sites, 2):
            x = orbit(start, moves[i], moves[j])
            if len(x) == 5 and action(x, moves[i], moves[j]) == 60:
                selected.append((crew, i, j))
    assert len(selected) == 12 and ((0, 1, 3), 2, 5) in selected
    assert all(j == i+3 for _, i, j in selected)
    points = {h for h in recurrent if all(reports(h, i) for i in (0, 1, 3))}
    a, b = [stop(points, i) for i in (2, 5)]
    five = orbit(start, a, b)
    sizes = []
    while points:
        part = orbit(min(points), a, b)
        sizes.append(len(part))
        points.difference_update(part)
    assert sorted(sizes) == [2, 2, 2, 3, 4, 5, 6]
    for i, cmd in ((2, a), (5, b)):
        assert sum(advance[h, i] == cmd[h] for h in five) == 2

    enlarged = list(dict.fromkeys(five + [advance[h, j] for h in five for j in (2, 5)]))
    assert len(enlarged) == 10
    for i, h in enumerate(five):
        for j in (2, 5):
            assert (advance[h, j] in five) == (advance[h, j] == (a if j == 2 else b)[h])
    single = run_path(str(HERE / "single.py"))
    for j, c in ((2, "A"), (5, "B")):
        assert tuple(enlarged.index(advance[h, j]) for h in five) == single["SINGLE"][c]
    for k, h in enumerate(enlarged):
        for order, key in ((sites, "FIRST"), ((1, 2, 3, 4, 5, 0), "SHIFTED")):
            row = answers(h, order)
            assert "".join(str(row.index(i)+1) for i in single["CATCHERS"]) == single[key][k]
        assert single["EXITS"][k] == f"{exit_at[h, 3]}{exit_at[advance[h, 3], 5]}"

    # One original pair can never certify membership by reordering a survey.
    for order in permutations(sites):
        first, other = (answers(enlarged[k], order) for k in (0, 8))
        assert all(first.index(i) == other.index(i) for i in (0, 1))
    print("12 of 300 choices. Two orders and crossed pairs cover ten openings.")
    return five, answers, {k: tuple(five.index(m[h]) for h in five)
                           for k, m in (("A", a), ("B", b))}


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    verify()
