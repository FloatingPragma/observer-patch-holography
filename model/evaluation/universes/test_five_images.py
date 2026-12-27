"""Two supplied spacetime charts for the same seventeen-event order.

The light speed is one. No repair record or clock calibration is assumed.
"""

from itertools import combinations, product


TAGS = "ABCDE"
PAIRS = tuple(a + b for a, b in combinations(TAGS, 2))
TIME = {"start": -110, "A": -65, "B": -65, "C": -50, "D": -50, "E": -50,
        **dict.fromkeys(PAIRS, -35), "end": 0}


def charts():
    # Multiply all lengths and times of the side-16 example by five.
    torus = dict.fromkeys(("start", "end"), (0, 0))
    for label, (x, y) in zip((*TAGS, *PAIRS), (
        (8, 0), (0, 8), (-2, -2), (2, -1), (-1, 2),
        (4, 4), (-4, -2), (4, 0), (-3, 2), (-2, -4),
        (2, -3), (0, 4), (0, -1), (-1, 0), (1, 1),
    ), strict=True):
        torus[label] = (5*x, 5*y)

    space = dict.fromkeys(("start", "end"), (0, 0, 5))
    space.update(A=(0, 0, 29), B=(0, 0, -29), C=(17, 0, 0),
                 D=(-9, 14, 0), E=(-9, -14, 0), AB=(0, 0, 0))
    for pole, z in (("A", 10), ("B", -10)):
        for label in "CDE":
            space[pole + label] = (*space[label][:2], z)
    space.update(CD=(4, 7, 0), CE=(4, -7, 0), DE=(-9, 0, 0))
    return torus, space


def paths(a, b, side):
    """All possible ray displacements up to the deadline, plus longer controls."""
    delta = tuple(y-x for x, y in zip(a, b, strict=True))
    if not side:
        yield delta
        return
    centered = tuple((x + side//2) % side - side//2 for x in delta)
    # Any omitted shift has one coordinate at least 3/2 sides long.
    assert 3*side > 2*(TIME["end"] - TIME["start"])
    for shift in product((-side, 0, side), repeat=len(centered)):
        yield tuple(x+y for x, y in zip(centered, shift, strict=True))


def norm2(vector):
    return sum(x*x for x in vector)


def test_full_order():
    wanted = {("start", v) for v in TIME if v != "start"}
    wanted.update((u, "end") for u in TIME if u != "end")
    wanted.update((label, pair) for pair in PAIRS for label in pair)
    assert len(wanted) == 51
    for chart, side, margins in zip(charts(), (80, 0), ((100, -25), (7, -6)), strict=True):
        assert chart.keys() == TIME.keys()
        slack = {(u, v): (TIME[v]-TIME[u])**2 - min(map(norm2, paths(chart[u], chart[v], side)))
                 for u, v in combinations(TIME, 2)}
        assert len(slack) == 136 and 0 not in slack.values()
        assert {(u, v) for (u, v), s in slack.items() if s > 0 and TIME[u] < TIME[v]} == wanted
        assert (min(s for s in slack.values() if s > 0),
                max(s for s in slack.values() if s < 0)) == margins


def test_direct_images_and_self_returns():
    # Each nonzero lift gives one straight null flight to stationary Ada.
    # Equal flight times can still give different incoming bearings.
    for chart, side in zip(charts(), (80, 0), strict=True):
        arrivals = {}
        for label in ("start", *TAGS):
            budget = TIME["end"] - TIME[label]
            arrivals[label] = {d for d in paths(chart[label], chart["end"], side)
                               if 0 < norm2(d) <= budget**2}
        if side:
            assert arrivals["start"] == {(80, 0), (-80, 0), (0, 80), (0, -80)}
            assert arrivals["A"] == {(40, 0), (-40, 0)}
            assert arrivals["B"] == {(0, 40), (0, -40)}
            assert [len(arrivals[h]) for h in TAGS] == [2, 2, 1, 1, 1]
        else:
            assert not arrivals["start"]
            assert all(len(arrivals[h]) == 1 for h in TAGS)


def test_joint_catalogues():
    # Pivot E. In one symplectic coordinate pair the remaining six cycles
    # have four possible values apiece. Distinct nonzero values intersect.
    disjoint = [(a, b) for a, b in combinations(PAIRS, 2) if set(a).isdisjoint(b)]
    free = [e for e in PAIRS if "E" not in e]
    counts = set()
    for values in product(range(4), repeat=6):
        cycles = dict.fromkeys(PAIRS, 0)
        cycles.update(zip(free, values, strict=True))
        if sum(len({0, cycles[a], cycles[b]}) == 3 for a, b in disjoint) % 2 == 0:
            continue

        def triangle(labels):
            x, y, z = sorted(labels)
            return cycles[x+y] ^ cycles[x+z] ^ cycles[y+z]

        null = {e for e in PAIRS if not triangle(set(TAGS) - set(e))}
        assert all(sum(h in e for e in null) <= 2 for h in TAGS)
        assert not any({x+y, x+z, y+z} <= null for x, y, z in combinations(TAGS, 3))
        # With seven images, each repeated tag has at most two path classes
        # to the three single-image tags, compared via a fixed one of them.
        eligible = set()
        for e in null:
            x, y, z = sorted(set(TAGS) - set(e))
            if all(len({0, triangle(h+x+y), triangle(h+x+z)}) <= 2 for h in e):
                eligible.update(e)
        assert len(eligible) <= 4
        counts.add(len(null))
    assert counts == {0, 1, 2, 3, 4}
