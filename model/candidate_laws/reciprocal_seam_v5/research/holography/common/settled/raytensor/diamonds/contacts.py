"""Check the first-response apparatus at the Level 202 registration."""

from functools import lru_cache
import json
from pathlib import Path
import subprocess

import numpy as np

from ..coincidence import reader, reference
from ..returnpair import experiment as returns

path = returns.c.path
HERE = Path(__file__).parent
POINTS = np.vstack((reader.APERTURES, [0.0, 0.5, 0.0]))
FIELDS = (0, 0, 0, 0, 1, 0, -1)


def programs():
    # +Z, -Z, +X, +Y and an oblique word. The first index is read, the second is averaged.
    exchange = path.move(0, 2)
    words = [(), exchange * 2, exchange + path.phase(2), exchange,
             exchange + path.move(0, 3) + path.phase(2)]
    flip = path.move(0, 1) * 2 + path.move(2, 3) * 2
    sign = path.phase(1) * 2 + path.phase(3) * 2
    middle = [turn + returns.c.MIDDLE for turn in ((), flip, sign, flip + sign)]
    edges = [(path.HOMES.index(i), path.HOMES.index(j)) for i, j in path.EDGES]
    return dict(words=words, middle=middle, edges=edges)


def mixtures():
    # Each half draws independently. O is the fair mixture of opposite poles.
    w = np.eye(5)
    origin = (w[0] + w[1]) / 2
    return np.array([origin, 0.8*w[2] + 0.2*origin, 0.8*w[3] + 0.2*origin,
                     0.8*w[0] + 0.2*origin, (7*w[4] + origin)/8, (w[3] + origin)/2])


@lru_cache(maxsize=1)
def registered():
    reference.registration()
    reader.uniform.hardware()
    data, _ = returns.c.setup()
    assert data["manifest"] == reference.SHA
    assert data["extract"] == "1cd50eb7958cbed07ce2a23c147255b22dd42020e21bd3d6f2a5b288e03c1110"
    assert tuple(data["fields"]) == FIELDS
    p = programs()
    start = path.prepare(0)
    raw = returns.c.phase.raw
    at = [raw(w) @ start for w in p["words"]]
    end = [raw(w[::-1])[0] for w in p["words"]]
    mid = [raw(w) for w in p["middle"]]
    rates = np.array([[[abs(v @ m @ u)**2 for m in mid] for v in end] for u in at])
    w = mixtures()
    np.testing.assert_allclose(w @ rates.mean(axis=2) @ w.T, (1 - POINTS @ POINTS.T)/8,
                               rtol=0, atol=1e-12)
    return rates


def run(root, request):
    p = subprocess.run(["node", str(HERE / "return.mjs"), str(root)], input=json.dumps(request),
                       text=True, capture_output=True)
    if p.returncode:
        raise RuntimeError(p.stderr[-1000:])
    return json.loads(p.stdout)


def collider(root):
    tables = np.array(run(root, programs()))
    for rates in tables[:2]:
        np.testing.assert_allclose(rates, registered(), rtol=0, atol=1e-12)
    w = mixtures()
    return w @ tables.mean(axis=3) @ w.T
