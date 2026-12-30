"""Two payments through a common inlet. Contact layout only."""

from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
FAN = run_path(str(HERE / "fan.py"))
L = FAN["base"]
near = L["around"]
GATE, INLET = (-2, 0), (-4, 0)

SHORT = {
    9: [(-4, 0), (-5, 1), (-7, 1), (-8, 2), (-10, 2), (-11, 3), (-13, 3),
        (-14, 2), (-16, 2), (-17, 1)],
    11: [(-4, 0), (-5, 1), (-7, 1), (-8, 2), (-7, 3), (-8, 4), (-10, 4),
         (-11, 3), (-13, 3), (-14, 2), (-16, 2), (-17, 1)],
}
STEM = [
    (-4, 0), (-5, -1), (-7, -1), (-8, -2), (-7, -3), (-5, -3), (-4, -4),
    (-5, -5), (-4, -6), (-5, -7), (-4, -8), (-5, -9), (-4, -10), (-5, -11),
    (-7, -11), (-8, -10), (-7, -9), (-8, -8), (-7, -7), (-8, -6), (-7, -5),
    (-8, -4), (-10, -4), (-11, -5), (-13, -5), (-14, -4), (-13, -3),
]
LONG = {
    30: STEM + [(-14, -2), (-13, -1), (-14, 0), (-16, 0)],
    32: STEM + [(-11, -3), (-10, -2), (-11, -1), (-13, -1), (-14, 0), (-16, 0)],
}


def branches(u, parent):
    row = near(u)
    i = row.index(parent)
    return row[i-2], row[i-1]


def head(delays):
    hands = {GATE: INLET}
    donors = branches(GATE, INLET)
    for u, k in zip(donors, delays):
        row = near(u)
        hands[u] = row[row.index(GATE)-k]
        for a in branches(u, GATE):
            hands[a] = u
            for b in branches(a, u):
                # The shared leaf points to (1,1). Its other neighbour
                # (1,-1) is never chosen for an early excursion.
                hands.setdefault(b, a)
    return hands, donors


def layout(n, delays, lower, upper):
    hands, donors = head(delays)
    hands[INLET] = LONG[lower][1]
    assert branches(INLET, GATE) == (hands[INLET], SHORT[upper][1])
    paths = [LONG[lower], SHORT[upper]]
    detectors = []
    for j in range(n):
        x = -18 - 12*j
        ring = L["shift"](L["HEX"], x)
        for i, p in enumerate(ring):
            row = near(p)
            assert p not in hands
            hands[p] = row[(row.index(ring[i-1]) + (0, 1, 1, 2, 0, 0)[i]) % 3]
        detectors.append(ring[3])
        if j+1 < n:
            paths.extend(L["shift"](table[9], x) for table in (FAN["LOW"], FAN["HIGH"]))
    for path in paths:
        assert all(q in near(p) for p, q in zip(path, path[1:]))
        for p, q in zip(path[1:-1], path[2:]):
            assert p not in hands
            hands[p] = q
    ends = L["shift"]([(-4, 0), (-2, 2)], x)
    assert set(ends).isdisjoint(hands)
    return hands, donors, detectors, ends


def mount(n, contacts, home, turn):
    points = set()
    for lower, upper in ((30, 11), (32, 9)):
        hands, _, _, ends = layout(n, (1, 1), lower, upper)
        points.update(hands)
        points.update(ends)
    return L["embed"](points, GATE, contacts, home, turn)


# Level, detector count, gate, turn
ANCHORS = {
    2: (1, 268, 2), 3: (6, 26, 2), 4: (12, 9368, 2),
    5: (12, 36484, 0), 202: (12, 3752556, 0),
}


def releases():
    for lower, upper in ((30, 11), (32, 9), (30, 9)):
        for mode, delays in (("A", (1, 1)), ("B", (2, 0))):
            for present in ((1, 1), (0, 1), (1, 0)):
                yield f"{lower}/{upper}/{mode}/{present[0]}{present[1]}", (
                    delays, lower, upper, present
                )
