"""Rotate the preparations using the cyclic ordering of the three doors at C."""

from collections import Counter
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
prior = run_path(str(HERE.parent / "program.py"))
root = prior["C"]
chart = prior["r"]["chart"]
working = prior["r"]["working"]


def survey():
    frames = {root: (0, 0, 0)}
    layers = [{root}]
    for _ in range(6):
        new = set()
        for u in layers[-1]:
            x, y, h = frames[u]
            sign = 1 - 2 * (u % 2)
            for door, v in enumerate(chart(u)):
                direction = (door - h) % 3
                cell = (
                    x + sign * (direction == 1),
                    y + sign * (direction == 2),
                    (chart(v).index(u) - direction) % 3,
                )
                if v in frames:
                    assert frames[v] == cell
                else:
                    frames[v] = cell
                    new.add(v)
        layers.append(new)
    assert all(working(u) for u in frames)
    return layers, {
        u: (3 * x - u % 2 + 1, 3 * y - u % 2 + 1) for u, (x, y, _) in frames.items()
    }


layers, xy = survey()
at = {v: u for u, v in xy.items()}
assert len(at) == len(xy)
panel = set.union(*layers[:6])


def rotate(u, n):
    x, y = xy[u]
    for _ in range(n):
        x, y = -x - y, x
    return at[x, y]


def menus():
    c, w, t, left, right = (prior[k] for k in ("C", "W", "T", "L", "R"))
    cases = {
        "C": Counter([c]),
        "W": Counter([w]),
        "T": Counter([t]),
        "side": Counter([left, right]),
        "2T": Counter([t, t]),
    }
    cases.update({k: prior[k] for k in ("B", "U", "D")})
    result = {"blank": {}}
    for n in range(3):
        for key, grants in cases.items():
            result[f"{key}/{n}"] = {rotate(u, n): count for u, count in grants.items()}
        for u in panel:
            slots = tuple(chart(rotate(u, n)))
            neighbours = tuple(rotate(a, n) for a in chart(u))
            assert any(slots[k:] + slots[:k] == neighbours for k in range(3))
    return result
