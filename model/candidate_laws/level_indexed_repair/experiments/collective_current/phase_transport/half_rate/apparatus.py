"""One bounded orbit and its four named local comparisons, in physical-side bearings."""

from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
PROBE = run_path(str(HERE.parent / "probe_run.py"))
LAB = PROBE["lab"]

# First door and number of departures on each even/odd stripe.
TABLE = (((0, 1), (0, 2), (1, 1), (0, 2)), ((2, 2), (1, 1), (0, 1), (0, 2)))
ORBIT = ((0, 0), (0, 1), (1, 2), (1, 3), (0, 3), (-1, 2), (-1, 1), (0, 1))
READERS = ((0, 0, 1), (2, 0, 2), (4, 1, 0), (6, 2, 1))
ARMS = {"blank": (), "first": (0,), "opposite": (4,), "both": (0, 4)}


def layout(level, rotation):
    disc, xy, offset = LAB["chart"](level, rotation)
    positions = {z: h for h, z in xy.items()}
    roster = {}
    for i, clock, _ in READERS:
        point = ORBIT[i]
        home = positions[point]
        neighbour = LAB["add"](point, LAB["STEPS"][clock])
        assert neighbour not in ORBIT
        for h in (home, positions[neighbour]):
            roster[disc.sparse(h)] = (h, offset[h])
    return [disc.sparse(positions[z]) for z in ORBIT], roster


def proof():
    routes = run_path(str(HERE.parent / "routes.py"))
    assert routes["deliver"](TABLE[0], 0) == tuple(k for _, k in TABLE[1])
    assert routes["deliver"](TABLE[1], 1) == tuple(3 - k for _, k in TABLE[0])
    for t in range(8):
        assert routes["walk"](TABLE, 1, t, ORBIT[t]) == ORBIT[(t + 1) % 8]
        assert ORBIT[t] != ORBIT[(t + 4) % 8]
    assert ORBIT[0] != ORBIT[4] and len(set(ORBIT)) == 7


def predicted_word(point, phases, visits=32):
    """Ordinary contact rule on the repeating interior, including the early shifts."""
    word = []
    for t in range(visits):
        parity = t % 2

        def issues(u):
            h, n = TABLE[parity][u[1] % 4]
            if t % 4 >= 2:
                h, n = (h + n) % 3, 3 - n
            before = sum(ORBIT[(t - 2 + p) % 8] == u for p in phases)
            now = sum(ORBIT[(t + p) % 8] == u for p in phases)
            count = n + now - before
            assert 0 <= count <= 3
            return [(h + before + j) % 3 for j in range(count)]

        # All four readers occupy the even lane. Alternate its departures with
        # actual purchases from the three incident working sites.
        if parity == 0:
            word.extend(issues(point))
        else:
            for side, step in enumerate(LAB["STEPS"]):
                if side in issues(LAB["add"](point, step)):
                    word.append(3 + side)
    return word
