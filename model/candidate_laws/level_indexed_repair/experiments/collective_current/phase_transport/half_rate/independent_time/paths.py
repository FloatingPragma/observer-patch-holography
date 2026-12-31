"""Specify the four payment paths separately from the signal or its prices."""
from itertools import product
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
SITE = run_path(str(HERE.parent / "spatial/positions.py"))
NEAR = SITE["LAB"]["discs"]["near"]
SETTINGS = tuple(map("".join, product("-fob", repeat=3)))
PHASES = {"-": (), "f": (0,), "o": (4,), "b": (0, 4)}
COUNT = {202: 6, 5: 4}

# Anchor on payment k from 64130 to 64135. Each triple gives issuer,
# recipient, and ordinal relative to k. A backward step subtracts a delay.
START = (64130, 64135, 0)
RETURN = (START, (64135, 64130, 0), (64130, 64153, 0),
          (64153, 64130, 0), (64130, 64135, 1))
LEFT = (START, (64153, 64130, -1), (64140, 64153, -1), (65171, 64140, -1),
        (65174, 65171, -1), (65171, 65174, -1), (65174, 65169, -1),
        (65169, 65174, -1), (65174, 65173, 0), (65173, 65266, 0))
MIDDLE = (START, (65157, 64130, -1), (64130, 65157, 0), (65157, 65180, 0))
RIGHT = (START, (64153, 64130, -1), (64130, 64153, -1), (64135, 64130, -1),
         (64132, 64135, -1), (64135, 64132, -1), (64132, 62723, -1),
         (62723, 62726, -1), (62726, 62721, 0), (62721, 64128, 0))
PATHS = (RETURN, LEFT, MIDDLE, RIGHT)


def layout(level):
    disc, xy, _, orbits, motors, _ = SITE["layout"](level, 0)
    reference, points, *_ = SITE["layout"](202, 0)
    at = {z: h for h, z in xy.items()}
    codes = {reference.sparse(h): disc.sparse(at[z]) for h, z in points.items() if z in at}
    paths = [tuple((codes[p], codes[q], k) for p, q, k in path) for path in PATHS]
    names = {disc.sparse(h): h for h in xy}
    circuits = [tuple(map(disc.sparse, ring)) for ring in orbits]
    active = set().union(*circuits)
    outside = {p for path in paths for p, _, _ in path}
    assert len(active) == 21 and not outside & active
    readers = []
    for path, ring, motor in zip(paths[1:], circuits, motors, strict=True):
        u, partner = ring[:2]
        primary = disc.sparse(motor)
        assert path[-1] == (primary, u, 0)
        secondary, = {disc.sparse(v) for v in NEAR(names[u])} - {partner, primary}
        readers.append((u, partner, primary, secondary))
    # Include neighbours for bilateral verification of every clock passage.
    keep = outside | active
    keep = keep | {disc.sparse(v) for u in keep for v in NEAR(names[u])}
    chart = {}
    for u in sorted(keep):
        h = names[u]
        out = tuple(disc.sparse(v) for v in NEAR(h))
        priority = tuple(disc.sparse(v) for v in sorted(NEAR(h), reverse=True))
        chart[u] = (out, priority)
    return paths, readers, circuits, chart, {u: xy[names[u]] for u in chart}


def opening(circuits, setting):
    for line, mode in zip(circuits, setting, strict=True):
        for phase in PHASES[mode]:
            for i in (phase-2, phase-1):
                yield line[i], line[i+1]
