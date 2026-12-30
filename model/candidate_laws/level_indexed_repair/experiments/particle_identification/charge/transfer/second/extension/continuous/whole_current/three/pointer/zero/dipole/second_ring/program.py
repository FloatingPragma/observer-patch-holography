"""Build equal-cost second-ring sources and their transported controls."""

from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
base = run_path(str(HERE.parent / "program.py"))
xy = base["xy"]
at = base["at"]
root = base["root"]
W = base["prior"]["W"]


def cubic(x, y):
    return (x - y) * (2 * x + y) * (x + 2 * y)


def mapped(u, kind):
    x, y = xy[u]
    if kind == "translated":
        x += 3
    elif kind == "turned":
        x, y = xy[W][0] - x, xy[W][1] - y
    else:
        assert kind == "original"
    return at[x, y]


ring = sorted(base["layers"][2])
positive = tuple(u for u in ring if cubic(*xy[u]) == 54)
negative = tuple(u for u in ring if cubic(*xy[u]) == -54)
assert len(positive) == len(negative) == 3


def menus():
    result = {"blank": {}}
    for kind in ("original", "translated", "turned"):
        for u in {root} | set(ring) | set(base["chart"](root)):
            expected = tuple(mapped(v, kind) for v in base["chart"](u))
            actual = tuple(base["chart"](mapped(u, kind)))
            assert any(actual[i:] + actual[:i] == expected for i in range(3))
        for sign, pts in (("positive", positive), ("negative", negative)):
            result[kind + "/" + sign] = dict.fromkeys((mapped(u, kind) for u in pts), 1)
        result[kind + "/centre"] = {mapped(root, kind): 3}
    for u in ring:
        result[str(u)] = {u: 1}
    return result
