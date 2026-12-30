"""Two adjacent hexagons on the disjoint laboratory's measured guide."""

from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
M = run_path(str(HERE.parent / "read.py"))
G = M["G"]
P, Y, END = G["P"], G["Y"], G["END"]
PAIRS = ((P, Y), (33363974, END), (33363971, 33360900),
         (33363992, 33360925), (33363981, 33360914))
FAR = PAIRS[-1][0]
WORK = tuple(u for pair in PAIRS for u in pair)
# Reader, signal payer, interval payer
READERS = ((33360898, END, 32674309), (33363999, 33363992, 33363996))
FRAMES = 384
PROBES = tuple(w for _, _, w in READERS)
EDGES = {u: G["PEERS"](u) for u in (*WORK, *PROBES)}
SITES = set(EDGES).union(*EDGES.values())
SLOT = G["METER"]["SLOT"]


def inlet(u, v, width):
    if width == 5 and (u, v) == (FAR, 33363982):
        # The two other suppliers of this passive receiver fall outside collar 5.
        return 3
    return SLOT(u, v)


def menu(n):
    """Payment count at the stop, before the assay and its separate grants."""
    yield "stop", None, 0
    if n == 7:
        for u in (P, Y):
            for k in (-1, 1, 2, 3, 6, 30, 395, 396, 397):
                yield f"{u}/{k}", u, k
        for u in (*PAIRS[2], *PAIRS[-1]):
            yield f"{u}/1", u, 1
    if n in (8, 9):
        u = P if n == 8 else Y
        yield "remove", u, -1
        yield "replace", u, 0
