"""What can an independent phase measurement tell 233 without counting turns?"""

from fractions import Fraction as F
from hashlib import sha256
from itertools import pairwise
from math import gcd
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
FLIGHT = run_path(str(HERE.parent / "flight" / "check.py"))
EDGE = FLIGHT["EDGE"]
LINK = FLIGHT["SIDES"]
read_csv = FLIGHT["read_csv"]


def certificates():
    limits = {"A": {}, "B": {}}
    for arm, u, v, c in read_csv(
        "../phase/limits.csv", "purchase sender receiver delay"
    ):
        d = int(u), int(v)
        assert d not in limits[arm] and int(c) >= 0
        limits[arm][d] = int(c)
    centres = {"A": {}, "B": {}}
    for arm, *vals in read_csv(
        "ring.csv", "trial divisor middle z s unit sender receiver delay"
    ):
        d, mid, _, _, scale, u, v, c = map(int, vals)
        if (d, mid) == (7, 50):
            assert scale == 70560 and (u, v) not in centres[arm] and c > 0
            centres[arm][u, v] = c
    return limits, centres


def books(panel, limit, centre):
    pred, _, rc, edges, _ = EDGE["expanded"](panel)
    event = rc[233, 4]
    assert {e for e in edges if event in e} == {
        (rc[280, 3], event),
        (event, rc[186, 11]),
    }
    ring = [
        (x, y) for y in pred for x in pred[y] if tuple(sorted((x[0], y[0]))) in LINK
    ]
    assert len(ring) == 71
    contacts = {(x[0], y[0]) for x, y in edges}
    assert limit.keys() <= contacts and centre.keys() <= contacts

    def terms(table, unit, flight):
        return [(x, y, table.get((x[0], y[0]), unit)) for x, y in edges] + [
            (x, y, flight) for x, y in ring
        ]

    # Make two copies of the middle stop and share all other dates. The second
    # stop is 12 date units (six rounds) later in the weak construction.
    twin = (233, -1)
    extra = {e: set(prior) for e, prior in pred.items()}
    assert twin not in extra
    extra[twin] = extra[event].copy()
    for y in pred:
        if event in pred[y]:
            extra[y].add(twin)
    weak = FLIGHT["dates"](extra, terms(limit, 1, 0) + [(event, twin, 12)], 0)
    early = {e: weak[e] for e in pred}
    late = dict(early)
    late[event] = weak[twin]
    last = limit.copy()
    last[280, 233] = limit.get((280, 233), 1) + 12
    last[233, 186] = limit.get((233, 186), 1) - 12
    assert min(last.values()) >= 0
    strict = FLIGHT["dates"](pred, terms(centre, 70560, 2205), 1)

    def reading(times, unit):
        def t(j):
            return times[rc[233, j]]

        assert F(times[rc[110, 22]] - times[rc[110, 21]], unit) == 1
        return tuple(F(t(j) - t(i), unit * 10) for i, j in pairwise(range(2, 7)))

    for times, changes in [(early, limit), (late, last)]:
        assert all(times[y] >= times[x] for y in pred for x in pred[y])
        assert all(times[y] - times[x] == c for x, y, c in terms(changes, 1, 0))
    assert [e for e in pred if early[e] != late[e]] == [event]
    a, b, c = reading(early, 2), reading(late, 2), reading(strict, 141120)
    assert a == tuple(F(n, 5) for n in (12, 1, 4, 46))
    assert b == tuple(F(n, 5) for n in (12, 4, 1, 46))
    assert c == tuple(F(n, 7) for n in (17, 5, 2, 65))
    return a, b, c


def phases():
    # Endpoint phase 1/18 modulo one, accumulated at constant rate.
    # Enumerate every independent pair of possible windings modulo the two
    # denominators. Turns differ by 1/2 after multiplying by 91.
    left = {F(5, 7) * (n + F(1, 18)) % 1 for n in range(7)}
    right = {F(8, 13) * (n + F(1, 18)) % 1 for n in range(13)}
    assert len(left) == 7 and len(right) == 13
    assert {(x - y) % 1 for x in left for y in right} == {
        F(2 * i + 1, 182) for i in range(91)
    }
    assert {91 * x % 1 for x in left} == {F(11, 18)}
    assert {91 * y % 1 for y in right} == {F(1, 9)}


def grid(vertices, j):
    early, late, centre = vertices
    m, n = 15 * j + 7, 3 * j + 1
    assert n == (m - 1) // 5 and m % 3 == 1
    first = 3 * j + 5
    top = first + 3 * (n - 1)
    assert gcd(top, m) == 1 and 5 * (m - top) - m == 3
    assert gcd(9 * j, m) <= 7
    for r in range(n):
        # These nonnegative numerators give the weights after division by m.
        weights = (15 * j - 5 * r, 5 * r, 7)
        assert min(weights) >= 0 and sum(weights) == m
        gaps = [
            sum(t * g for t, g in zip(weights, col, strict=True))
            for col in zip(early, late, centre, strict=True)
        ]
        i = first + 3 * r
        assert gaps == [36 * j + 17, i, m - i, 138 * j + 65]
        assert all(g > 0 and g % 3 == 2 for g in gaps)
        # Distance from the strict lower bound in the enumeration.
        assert (i - (gaps[3] - 9 * m)) == 3 * (r + 1)
        # At endpoint fraction 1/(3n), modes 0,m,...,(n-1)m have
        # successive relative phases r/n after a fixed offset is removed.
        assert F(i - first, 3 * n) == F(r, n)
        assert all(F(i, m) * m * w % 1 == 0 for w in (0, 1, 2, 7))
    if j == 1:
        assert (m, n) == (22, 4)
        assert [(first + 3 * r) for r in range(n)] == [8, 11, 14, 17]


def main():
    source = EDGE["TEST"]["R"]["LOOPS"]
    for name, digest in (
        ("source", "f37d7960d754e936199e81bd438d424fe2cd96d0bf601ba61ddf11486b86752b"),
        (
            "listener",
            "bc07894a9859948aa952ee97e005210f9cc8ecfc1738e63f0a5214dfaa78dd9c",
        ),
    ):
        assert sha256((source / (name + ".json.gz")).read_bytes()).hexdigest() == digest
    phases()
    print("Two fractions, 91 possible phase differences. All become half a turn.")
    panels = list(EDGE["TEST"]["R"]["H"]["panels"]())
    assert len(panels) == 8
    limits, centres = certificates()
    for i in (2, 3, 6, 7):
        key = "AB"[i % 2]
        v = books(panels[i], limits[key], centres[key])
        for j in (0, 1, 2, 3, 4, 7, 13, 19, 37, 101):
            grid(v, j)
        print(key, "both limits, strict centre and phase checks passed.")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
