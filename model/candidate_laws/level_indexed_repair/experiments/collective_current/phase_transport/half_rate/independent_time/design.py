"""Choose a repeating preparation that leaves both clocks accessible from outside."""
from itertools import product
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
LAB = run_path(str(HERE / "paths.py"))
RIG = LAB["SITE"]["RIG"]
ROUTES = run_path(str(HERE.parents[1] / "routes.py"))
ORBIT = RIG["ORBIT"]
TABLE = (((0, 1), (0, 2), (1, 1), (0, 2), (0, 1), (0, 2)),
         ((2, 2), (1, 1), (0, 1), (0, 2), (2, 2), (1, 1)))
LOOP = ((63104, 63111), (63111, 63106), (63106, 63111), (63111, 63104))
LEVELS = {202: 7, 5: 5}
LONG = {202: 12, 5: 5}


def sides(row):
    return {(row[0]+j) % 3 for j in range(row[1])}


def allowed(width, y, even, odd):
    # A keeps its first primary issue. P must issue two jobs including
    # the payment to A. S must do the same on its complementary visit.
    if y == 0 and (even != (0, 1) or odd[1] != 2 or 0 not in sides(odd)):
        return False
    if y == width-1 and (odd[1] != 1 or 2 in sides(odd)):
        return False
    # The current row alone determines each outgoing step.
    table = ((even,)*width, (odd,)*width)
    return all(ROUTES["walk"](table, 1, t, z) == ORBIT[(t+1) % 8]
               for t, z in enumerate(ORBIT) if z[1] % width == y)


def compatible(lower, here, upper):
    # Check what actually reaches each lane from the three incident sides.
    (a, b), (c, d), (e, f) = lower, here, upper
    to_odd = (0 in sides(c)) + (1 in sides(a)) + (2 in sides(e))
    to_even = (0 in sides(d)) + (1 in sides(f)) + (2 in sides(b))
    return to_odd == d[1] and to_even == 3-c[1]


def designs(width):
    options = list(product(range(3), (1, 2)))
    rows = [[pair for pair in product(options, repeat=2) if allowed(width, y, *pair)]
            for y in range(width)]

    def extend(part):
        i = len(part)
        if i == width:
            if (compatible(part[-2], part[-1], part[0]) and
                    compatible(part[-1], part[0], part[1])):
                yield tuple(zip(*part))
            return
        for pair in rows[i]:
            if i < 2 or compatible(part[-2], part[-1], pair):
                yield from extend(part+[pair])

    yield from extend([])


def layout(level):
    _, readers, circuits, original, _ = LAB["layout"](level)
    disc, xy, _ = LAB["SITE"]["LAB"]["chart"](level, 0)
    ref, points, _ = LAB["SITE"]["LAB"]["chart"](202, 0)
    at = {z: h for h, z in xy.items()}
    codes = {ref.sparse(h): disc.sparse(at[z]) for h, z in points.items() if z in at}
    loop = tuple((codes[u], codes[v]) for u, v in LOOP)
    chart, sites = {}, {}
    for h, z in xy.items():
        if disc.distance[h] > 10:
            continue
        u = disc.sparse(h)
        sites[u] = z
        neighbours = LAB["NEAR"](h)
        chart[u] = (tuple(map(disc.sparse, neighbours)),
                    tuple(map(disc.sparse, sorted(neighbours, reverse=True))))
    assert all(chart[u] == original[u] for u in original)
    return loop, readers, circuits, chart, sites


def check():
    assert not any(list(designs(w)) for w in range(1, 6))
    result = list(designs(6))
    assert len(result) == 7 and result[0] == TABLE
    stationary = [i for i, t in enumerate(result)
                  if all(ROUTES["cycles"](t, s)[1] == {(0, 0)} for s in (-1, 1))]
    assert stationary == [1, 2, 4]
    assert [i for i in stationary if all(result[i][j][:4] == TABLE[j][:4]
                                         for j in (0, 1))] == [1, 2]
    # Independent check on all the surviving openings.
    for even, odd in result:
        assert ROUTES["deliver"](even, 0) == tuple(n for _, n in odd)
        assert ROUTES["deliver"](odd, 1) == tuple(3-n for _, n in even)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
