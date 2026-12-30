"""A passive six-exit source with three pairs of readers, in contact coordinates."""

from pathlib import Path
from runpy import run_path

base = run_path(str(Path(__file__).with_name("layout.py")))
HEX, around, shift = (base[k] for k in ("HEX", "around", "shift"))
# Leave worker 3 on the lower path and worker 2 on the upper path.
LOW = {
    5: [(-2, 0), (-4, 0), (-5, -1), (-7, -1), (-8, 0), (-10, 0)],
    9: [(-2, 0), (-4, 0), (-5, -1), (-4, -2), (-5, -3), (-7, -3),
        (-8, -2), (-7, -1), (-8, 0), (-10, 0)],
    11: [(-2, 0), (-4, 0), (-5, -1), (-7, -1), (-8, -2), (-10, -2),
         (-11, -3), (-13, -3), (-14, -2), (-13, -1), (-14, 0), (-16, 0)],
}
HIGH = {
    7: [(-1, 1), (-2, 2), (-4, 2), (-5, 1), (-7, 1), (-8, 2), (-10, 2), (-11, 1)],
    9: [(-1, 1), (-2, 2), (-4, 2), (-5, 3), (-7, 3), (-8, 4), (-10, 4),
        (-11, 3), (-10, 2), (-11, 1)],
    11: [(-1, 1), (-2, 2), (-4, 2), (-5, 3), (-7, 3), (-8, 2),
         (-10, 2), (-11, 1), (-13, 1), (-14, 2), (-16, 2), (-17, 1)],
}


def spin(p, k):
    x, y = p
    for _ in range(k):
        x, y = (-x - 3*y)//2, (x-y)//2
    return x, y


def blueprint():
    source = HEX[2:] + HEX[:2]
    hands, detectors, catches = {}, [[], []], []

    def pay(u, v):
        assert u not in hands and u not in source and v in around(u)
        hands[u] = v

    for k, width in enumerate((3, 2, 1)):
        offset = 0
        for j in range(2*width):
            low = 5 if k == j == 0 else 9
            high = 7 if j > 0 and j % 2 == 0 else 9
            if k and not j:
                low = high = 11
            for path in (LOW[low], HIGH[high]):
                points = [spin(p, k) for p in shift(path, offset)]
                assert all(q in around(p) for p, q in zip(points, points[1:]))
                for u, v in zip(points[1:-1], points[2:]):
                    pay(u, v)
            offset -= 18 if low == 11 else 12
            ring = [spin(p, k) for p in shift(HEX, offset)]
            for i, p in enumerate(ring):
                row = around(p)
                pay(p, row[(row.index(ring[i-1]) + (0, 1, 1, 2, 0, 0)[i]) % 3])
            detectors[j % 2].append(ring[3])
        catches.extend(spin(p, k) for p in shift([(-4, 0), (-2, 2)], offset))
    assert len(set(catches)) == 6 and set(catches).isdisjoint(hands)
    assert all(v in hands or v in catches for v in hands.values())
    # Each first relay has a spare, fixed second exit to a blank pocket.
    pockets = []
    for i, p in enumerate(source):
        row = around(p)
        u = row[(row.index(source[i-1]) + 2) % 3]
        out = around(u)
        pockets.append(out[(out.index(hands[u]) + 1) % 3])
    assert len(set(pockets)) == 6 and set(pockets).isdisjoint(set(hands) | set(catches) | set(source))
    return source, hands, detectors, catches, pockets

ANCHORS = {
    3: ((1362, 1),),
    4: ((1136, 2), (9046, 0), (2986, 0)),
    5: ((23378, 0), (28166, 1), (40810, 0)),
    202: ((3786652, 0), (3959212, 2), (3604798, 0)),
}
FIVE = ("000000", "002002", "000002", "002000", "001011")
EIGHT = ("001002", "001000", "002022", "002020", "002001", "000022", "000020", "000001")
MENU = ((0, -1), (1, -1), (2, 5), (3, 4), (5, 4))


def recurrent(h):
    for start in range(6):
        u = start
        for _ in range(6):
            if h[u] == "0":
                break
            u = (u + (1 if h[u] == "2" else -1)) % 6
        else:
            return False
    return True


def preparations():
    from itertools import product

    return [h for h in map("".join, product("012", repeat=6)) if recurrent(h)]


def mount(near, anchor, turn):
    source, hands, panels, catches, pockets = blueprint()
    points = set(source) | set(hands) | set(catches) | set(pockets)
    labels = base["embed"](points, source[1], near, anchor, turn)
    assert labels and len(labels) == 280

    def ids(row):
        return tuple(labels[x] for x in row)

    return (ids(source), {labels[u]: labels[v] for u, v in hands.items()},
            tuple(map(ids, panels)), ids(catches + pockets))


def trials(level):
    from itertools import product

    hs = preparations()
    if level == 3:
        for i in range(-1, 6):
            yield f"survey{i}", [((h, i),) for h in hs]
    else:
        for block, choices in enumerate((MENU[:3], MENU[3:] + ((4, -1),))):
            yield f"survey{block}", [
                tuple((h[k:] + h[:k], i) for k, i in choices) for h in hs
            ]
        yield "frames", [tuple((h, -1) for h in t) for t in product(FIVE, EIGHT, EIGHT)]
