"""Check three-way clock comparisons with exact arithmetic, using signed payments only."""

from fractions import Fraction
from itertools import combinations, permutations
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
LAB = run_path(str(HERE.parent / "books.py"))
TRIO = (97, 101, LAB["C"])
OTHER = (27, 101, LAB["W"])


def orders(panel, key, trio, tail=None):
    """Receipt precedence through every relay. Ignore credits before the batch."""
    events = LAB["join"](panel.batch(key, 2, 27), panel.ports)
    sites = [panel.index[x] for x in trio]
    skip = [0]*3
    if tail:
        for i, site in enumerate(sites):
            skip[i] = sum(x < 0 and y == site for x, y in events) - tail[i]
            assert skip[i] >= 0
    edges = {}
    for a, b in permutations(range(3), 2):
        _, reports = LAB["carry"](events, bytes(len(panel.names)), sites[a], sites[b])
        reports = [max(0, n-skip[a]) for n in reports[skip[b]:]]
        edges[a, b] = [(n, j) for j, n in enumerate(reports, 1)
                       if n and (j == 1 or n > reports[j-2])]
    return edges


def dates(rates, extra=None):
    """Tentative label at home a, receipt i, before translating the origin."""
    def value(a, i):
        d = rates[a]*i
        if extra and a == extra[0] and i >= extra[1]:
            d += extra[2]
        return d

    return value


def fit(edges, value, homes=(0, 1, 2)):
    """Find origins with a positive margin. Integer steps, origins in thirds."""
    constraints = [(a, b, 3*(value(a, i) - value(b, j))+1)
                   for a, b in permutations(homes, 2) for i, j in edges[a, b]]
    start = [0]*3
    for _ in range(len(homes)-1):
        for a, b, cost in constraints:
            start[b] = max(start[b], start[a]+cost)
    return all(start[a]+cost <= start[b] for a, b, cost in constraints)


def histories(panel, key, trio):
    original = panel.source["cases"][key]
    return tuple(
        b"".join(bytes.fromhex(original[t].get(str(u), "")) for t in ("formation", "pulse"))
        + b"".join(bytes.fromhex(dict(panel.batch(key, a, b)).get(panel.index[u], ""))
                   for a, b in ((0, 1), (1, 2), (2, 27)))
        for u in trio
    )


def matched(panel):
    first, second = "0", "donor 1 plus "
    target = histories(panel, first, TRIO)
    assert {k for k in panel.runs if histories(panel, k, TRIO) == target} == {first, second, "1"}
    split = {k: tuple(dict(panel.batch(k, 2, 27))[panel.index[x]] for x in TRIO)
             for k in (first, second, "1")}
    assert split[first] == split[second] != split["1"]
    assert panel.bills[first] == panel.bills[second] == panel.bills["1"] == 5
    a, b = [orders(panel, k, TRIO) for k in (first, second)]
    assert {edge for edge in a if a[edge] != b[edge]} == {(2, 0)}
    assert a[2, 0] == [(1, 6), (5, 9)] and b[2, 0] == [(1, 6), (2, 9)]
    assert (1, 6) in a[1, 0] and (7, 3) in a[0, 1] and (4, 3) in a[1, 2]
    uniform = dates((7, 4, 6))
    for edges in (a, b):
        assert all(fit(edges, uniform, homes) for homes in combinations(range(3), 2))
    assert not fit(a, uniform) and fit(b, uniform)
    for k, expected in ((first, a), (second, b)):
        assert orders(panel, k, TRIO, (9, 4, 5)) == expected
    assert fit(orders(panel, "1", TRIO, (9, 4, 5)), uniform)
    assert histories(panel, first, (*TRIO, 8)) == histories(panel, "1", (*TRIO, 8))
    for rates, extra in (((7, 4, 6), (0, 8, 3)), ((5, 3, 4), (1, 4, -2)),
                         ((7, 4, 6), (2, 4, -3))):
        assert rates[extra[0]] + extra[2] > 0
        assert fit(a, dates(rates, extra))

    def threshold(h, i):
        return (i-6, Fraction(i-1, 2), Fraction(3*(i-1), 4))[h]

    for (u, v), links in a.items():
        assert all(threshold(u, i) <= threshold(v, j) for i, j in links)


# All pairs fit with rates (x, 1, 2). For eight preparations a and d
# identify the witness X_a < W_d. Others admit a common choice of origins.
CASES = {
    "0": (2,), "02": (3,), "12": (4,), "2": (1,), "blank": (1,),
    "donor 1 plus ": (1,), "donor 1 plus 2": (2,),
    "01": (4, 1, 15), "1": (4, 1, 15), "donor 1 plus 0": (4, 1, 15),
    "donor 2 plus ": (4, 1, 15), "donor 2 plus 2": (4, 1, 15),
    "donor 1 plus 0,2": (4, 1, 14), "012": (6, 2, 13), "paid": (6, 2, 13),
}


def sharp(edges, a, d):
    assert (a, d) in edges[0, 2] and (5, 23) in edges[0, 2]
    assert (1, 3) in edges[1, 0] and (4, 5) in edges[1, 0]
    assert (21, 2) in edges[2, 1]
    n, h = 21-d, 3-a

    def polynomial(r):
        return h*r**3 + (2*h+2)*r**2 - 2*n

    lower = Fraction({15: 1195, 14: 1279, 13: 1678}[d], 1000)
    upper = lower + Fraction(1, 1000)
    assert polynomial(lower) < 0 < polynomial(upper)

    def label(home, i, r):
        if home == 2:
            return i-d if i <= 21 else n+(i-21)*r
        if home == 1:
            return n-r*r if i == 1 else n+(i-2)*r
        if i <= 3:
            return Fraction(i-a, h)*(n-r*r)
        return n-r*r + Fraction(i-3, 2)*(2*r+r*r)

    # Every slack is quadratic or lower. Nonnegative Bernstein coefficients
    # suffice throughout the rational interval containing the root.
    for (u, v), pairs in edges.items():
        for i, j in pairs:
            left, middle, right = [label(v, j, r)-label(u, i, r)
                                   for r in (lower, (lower+upper)/2, upper)]
            assert min(left, 4*middle-left-right, right) >= 0


def check():
    panel = LAB["Panel"]()
    matched(panel)
    assert CASES.keys() == panel.runs.keys()
    for key, (x, *witness) in CASES.items():
        edges = orders(panel, key, OTHER)
        value = dates((x, 1, 2))
        assert all(fit(edges, value, homes) for homes in combinations(range(3), 2))
        assert fit(edges, value) == (not witness)
        if witness:
            sharp(edges, *witness)
    return sum(len(case) == 3 for case in CASES.values())


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    print(check())
