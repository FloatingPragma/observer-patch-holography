"""An unmarked entrance, labelled arms and two late readers."""

from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
I = run_path(str(HERE / "inlet.py"))
NEAR = I["near"]


def stations(n):
    x = -22 - 12*(n-1)
    return {
        "W": (x+2, 2), "F": (x, 2), "D": (x-1, 1), "T": (x, 0), "V": (x-1, -1),
        "U": (x-3, -1), "Z": (x-4, -2),
        "P": (x-6, -2), "Q": (x-7, -1), "X": (x-9, -1),
        "R": (x-3, -3), "S": (x-4, -4), "Y": (x-6, -4),
    }


def mount(n, near, home, turn):
    extra = set(stations(n).values())
    points = extra.copy()
    for lo, hi in ((30, 11), (32, 9)):
        h, _, _, ends = I["layout"](n, (1, 1), lo, hi)
        assert extra.intersection(set(h).union(ends)) == set(ends)
        points.update(h)
        points.update(ends)
    return I["L"]["embed"](points, I["GATE"], near, home, turn)


def apparatus(n, mapping, delays, lo, hi, shield):
    h, donors, detectors, ends = I["layout"](n, delays, lo, hi)
    p = stations(n)
    assert ends == [p["T"], p["W"]]
    for path in ("WFDTVUZ", "ZRSY", "PQX"):
        for a, b in zip(path, path[1:]):
            assert p[b] in NEAR(p[a]) and p[a] not in h
            h[p[a]] = p[b]
    assert I["branches"](p["Z"], p["U"]) == (p["R"], p["P"])
    address = {key: mapping[v] for key, v in p.items()}
    tags = {I["LONG"][lo][1]: 1, I["SHORT"][hi][1]: 2, p[shield]: 4}
    return (address, {mapping[u]: mapping[v] for u, v in h.items()},
            {mapping[u]: flag for u, flag in tags.items()},
            [mapping[u] for u in donors], [mapping[u] for u in detectors])


def choices():
    for lo, hi in ((30, 11), (32, 9), (30, 9)):
        for mode, delays in (("A", (1, 1)), ("B", (2, 0))):
            for shield in "VU":
                yield f"{lo}/{hi}/{mode}/{shield}", (delays, lo, hi, shield)
