"""The paid paths, four-stripe opening and three local receiving instruments."""

from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
LAB = run_path(str(HERE.parent / "opening_chart.py"))
TABLE = (((1, 1), (2, 1), (1, 2), (2, 2)), ((0, 1), (2, 2), (1, 1), (2, 2)))
CENTRE = (0, 0)
PATHS = (((2, 1), (1, 0), CENTRE), ((-1, -2), (-1, -1), CENTRE))
TRAIN = (((1, -1), (0, -2), (0, -3)), ((-2, -1), (-3, -2), (-3, -3)))
LONG_TRAIN = (TRAIN[0], tuple((x - 3, y) for x, y in TRAIN[1]))
STATIONS = ((1, -3), (4, -3), (7, -3))
ARMS = {"blank": (), "left": (0,), "right": (1,), "both": (0, 1), "swapped": (1, 0)}


def layout(level, paths=PATHS):
    disc, xy, offsets = LAB["chart"](level, 0)
    homes = {point: h for h, point in xy.items()}
    points = {CENTRE, *STATIONS, *(p for path in paths for p in path)}

    def contacts(point):
        sign = 1 - 2 * (disc.distance[homes[point]] % 2)
        return [LAB["add"](point, step, sign) for step in LAB["STEPS"]]

    for p in (CENTRE, *STATIONS):
        points.update(contacts(p))
    ids = {p: disc.sparse(homes[p]) for p in sorted(points)}
    return ids, {p: offsets[homes[p]] for p in points}, contacts
