"""A neutral upper crosses a donor junction. A parked upper arm supplies a local reference."""

from argparse import ArgumentParser
from hashlib import sha256
import json
from pathlib import Path

import numpy as np

from ... import dynamics
from ..row_26 import screening as src

OUT = Path(__file__).with_suffix(".json")
TICKS = (0, 1, 2, 5, 8)
UNIT = 10**12
BRANCHES = (917, 919, 925)
EDGES = ((917, 925), (917, 950), (919, 917))


def chart():
    source = Path(src.__file__).with_suffix(".json").read_bytes()
    data = json.loads(source)
    assert all(data[key] == val for key, val in src.placement().items())
    assert data["contacts"][0] == [src.BASE + x for x in EDGES[-1]]
    assert src.BASE + 664 in data["uppers"]
    ballots = (src.SUPPORT / "static/release/ballots.json").read_bytes()
    assert sha256(ballots).hexdigest() == (
        "d7ee64d8248c656527ed760f1bb9506a23ef6f01c78eb1571e806957e9e571d8"
    )
    b = {int(k): v for k, v in json.loads(ballots).items()}
    for u, v in (*EDGES, (950, 951)):
        assert u in b[v][1] and v in b[u][1]
    priorities = [sorted((b[u][0], b[v][0]), reverse=True) for u, v in EDGES]
    assert priorities[0] > priorities[1] > priorities[2]
    return dict(
        acquisition=data["acquisition"],
        source_sha256=sha256(source).hexdigest(),
        ballots_sha256=sha256(ballots).hexdigest(),
        base=src.BASE,
        edges=list(map(list, EDGES)),
        priorities=priorities,
        reference=951,
        upper_from=664,
    )


def arm(high, signal):
    # The absent upper in the reference branch is parked at 951 instead of 925.
    labels = {917: int(high), 919: 1 - int(high), 925: 4 * int(signal), 950: 0}
    g = dynamics.Sector(EDGES, labels, (0, 0, -int(high)))
    assert g.exterior == (0, 1, 0, 0)
    assert g.layers == ((0,), (1,), (2,))
    return g


def accepted(g, n, signal):
    # Keep every outcome with one upper and one vacancy on the final 950,951 pair.
    # The only remaining label is the colour, so its position fixes all fields.
    y = {}
    for word, flux, amp in zip(g.words, g.fluxes, g.evolve(n), strict=True):
        t = dict(zip(g.owners, word, strict=True))
        if t[950] == 4 * int(signal):
            pos = g.owners[word.index(1)]
            assert pos in BRANCHES and pos not in y
            y[pos] = (flux, amp)
    return y


def compare(x, y):
    for k in BRANCHES:
        assert x[k][0] == y[k][0]
    a = np.array([x[k][1] for k in BRANCHES])
    b = np.array([y[k][1] for k in BRANCHES])
    raw = [abs(a) ** 2, abs(b) ** 2]
    raw.extend(abs(a + z * b) ** 2 / 4 for z in (1, -1, 1j, -1j))
    return np.rint(np.array(raw).T * UNIT).astype(int).tolist()


def readings(high):
    u, v = arm(high, True), arm(high, False)
    return [compare(accepted(u, n, True), accepted(v, n, False)) for n in TICKS]


def run():
    return dict(
        **chart(),
        unit=UNIT,
        ticks=list(TICKS),
        position=list(BRANCHES),
        columns=["emitted", "parked", "plus", "minus", "plus_i", "minus_i"],
        low=readings(False),
        high=readings(True),
    )


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    if parser.parse_args().write:
        OUT.write_text(json.dumps(run(), indent=2) + "\n")
    else:
        assert run() == json.loads(OUT.read_bytes())
        print("Verified both placements and all joint phase reports at five stops.")
