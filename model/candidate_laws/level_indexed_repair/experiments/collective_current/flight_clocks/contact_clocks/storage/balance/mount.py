"""Prepare the return, one interchangeable reference or two fixed references."""

from itertools import product

LEVELS = (1, 2, 3, 4, 5, 202)
MARKED = {1: (0, 108), 2: (0, 4076), 3: (2, 95300), 202: (0, 97609)}
CONTROLS = ("full", "blank", "resident", "early", "vacant", "no-A", "no-B",
            "mute-A", "mute-B", "mute-S")


def mount(level, centre, near, sink, pair):
    """Cyclic turns relative to incoming doors. No paths selected by results."""
    def turn(h, previous, k):
        v = near[h][(near[h].index(previous) + k) % 3]
        if v == sink:
            raise ValueError("An intended contact drains.")
        return v

    x = {0: centre, 5: near[centre][1]}
    if x[5] == sink:
        raise ValueError("No second contact.")
    for at, left, previous, shift in (
        (7, 0, 5, 1), (12, 5, 0, 1), (14, 5, 0, -1),
        (25, 12, 5, 1), (27, 12, 5, -1), (42, 25, 12, -1),
        (46, 27, 12, -1), (10, 25, 12, 1), (44, 27, 12, 1),
        (18, 7, 0, -1), (16, 7, 0, 1), (9, 18, 7, -1),
        (35, 18, 7, 1), (29, 16, 7, 1), (33, 16, 7, -1),
    ):
        x[at] = turn(x[left], x[previous], shift)
    assert len(set(x.values())) == len(x)

    def wire(start, turns):
        path = [x[18], x[start]]
        for k in turns:
            path.append(turn(path[-1], path[-2], int(k)))
        return path

    if pair:
        a = wire(35, "12111101111121112" if level == 1 else "12201111121112112")
        b = wire(9, "112111111212112211211" if level == 1 else "112112121121121211211")
        assert a[-2:] == [x[33], x[16]] and b[-2:] == [x[29], x[16]]
        assert set(a[1:-1]).isdisjoint(b[1:-1])
        assert (set(x.values()) - {x[35], x[9]}).isdisjoint(a[2:-2] + b[2:-2])
        return x, (a, b), []

    line = wire(9, "212212122122122" if level == 1 else "112112112112112")
    assert line[-2:] == [x[33], x[16]]
    leaves = [turn(line[j], line[j + 1], -1) for j in range(3, 16, 3)]
    assert len(set(leaves)) == 5 and set(leaves).isdisjoint(set(line) | set(x.values()))
    assert set(line[2:-2]).isdisjoint(x.values()) and len(set(line)) == len(line)
    return x, (line,), leaves


def settings(family):
    if family == "single":
        for style, full, a, b, flags in product(
            ("full", "resident", "blank"), range(2), range(3), range(3), range(32)
        ):
            yield style, full, a, b, flags
    else:
        for style, a, b in product(
            CONTROLS if family == "marked" else ("full",), range(3), range(3)
        ):
            yield style, int(style != "vacant"), a, b, 0


def channels(x, paths):
    a, b = paths
    return {"S": [x[i] for i in (0, 5, 7, 12, 14, 25, 27)],
            "A": a[1:-1], "B": b[1:-1]}


def preparation(layout, setting):
    x, paths, leaves = layout
    pair = len(paths) == 2
    style, full, left, right, flags = setting
    stocks = dict.fromkeys(x.values(), 1)
    stocks[x[7]] = int(style == "resident")
    stocks[x[18]] = 4 if style in ("resident", "blank") else 5
    stocks[x[16]] = full
    for i in (35, 29):
        stocks[x[i]] = 0
    dest = {
        18: 7, 7: 0, 0: 5, 5: 12, 12: 25, 14: 5,
        25: (12, 42, 10)[left], 10: 25, 42: 25,
        27: (12, 46, 44)[right], 44: 27, 46: 27,
        16: (7 if style == "early" else 33) if pair else 29,
    }
    target = {x[u]: x[v] for u, v in dest.items()}
    for path in paths:
        stocks.update(dict.fromkeys(path[1:-1], 1))
        for u, v in reversed(list(zip(path[1:-1], path[2:]))):
            target[u] = v
    for i, leaf in enumerate(leaves):
        h = paths[0][3 * (i + 1)]
        stocks[leaf], target[leaf] = 1, h
        if flags & (1 << i):
            target[h] = leaf
    if style in ("no-A", "no-B"):
        stocks[x[35 if style == "no-A" else 9]] = 0
    muted = channels(x, paths)[style[-1]] if style.startswith("mute-") else ()
    return stocks, target, muted
