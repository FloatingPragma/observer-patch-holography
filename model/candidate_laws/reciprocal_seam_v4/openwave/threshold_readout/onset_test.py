"""Read every two-mark distance gradient from sharp launches at one count."""

from hashlib import sha256
import json
from pathlib import Path

import numpy as np
from scipy.linalg import expm

from . import pair_vertex as p

# Colour, lower. For the last four starts both marks can hop.
STARTS = [(x, y) for y in (2, 6, 10) for x in (1, 0)] + [
    (3, 6),
    (2, 7),
    (3, 10),
    (2, 11),
]


def trial(s, ids, distance, extra):
    layer = s.layers[0]
    h = s._generator(layer) + np.diag(extra * (distance > 8))
    u = expm(-1j * h)
    rows = []
    for a, b in STARTS:
        i = ids[a, b]
        v = u[:, i]
        active = [s.swaps[k] for k in layer if s.swaps[k, i] != i]
        odd = [np.linalg.norm(v - v[swap]) ** 2 / 4 for swap in active]
        change = abs(distance - (b - a))
        assert np.linalg.norm(v[change > len(active)]) < 1e-13
        move = [np.linalg.norm(v[change == j]) ** 2 for j in range(1, len(active) + 1)]
        rows.append(p.record(move + odd))
    # Same three opposite transfers on the independent zero-pitch launch.
    ix = ids[::2, 1::2].ravel()
    stay = u[:, ix].sum(axis=1)[ix].reshape(6, 6) / 6
    bins = np.sum(p.modes(6).conj() * stay, axis=(1, 2))
    return dict(local=rows, transfer=p.record(abs(bins) ** 2))


def system(rows):
    matrix, rhs = [], []
    for (a, b), row in zip(STARTS, rows, strict=True):
        moves, odds = np.split(np.array(row) / p.UNIT, 2)
        d = b - a
        sign = -1 if d in (5, 9) and len(moves) == 2 else 1
        eq = np.zeros(10)
        for j in range(len(moves)):
            k = d + j if sign > 0 else d - j - 1
            eq[k - 1] += sign * sum(moves[j:])
        matrix.append(eq)
        rhs.append(len(odds) - 2 * sum(odds))
    return np.array(matrix), np.array(rhs)


def forecast(slopes, g):
    """Build one forecast from the measured price differences and swaps."""
    s, ids, distance, _ = p.setup()
    h = np.diag(g * np.r_[0, np.cumsum(slopes)][distance - 1])
    for k in s.layers[0]:
        h += g * (np.eye(len(h)) - np.eye(len(h))[s.swaps[k]])
    ix = ids[::2, 1::2].ravel()
    # Equivalent to a separate direct Fourier transform on each position.
    w = expm(-1j * h)[np.ix_(ix, ix)].sum(axis=1).reshape(6, 6) / 6
    return abs(np.fft.fft2(w)[np.arange(1, 4), -np.arange(1, 4)] / 6) ** 2


def read(mounted=False):
    s, ids, distance, meta = p.setup(mounted)
    raw = Path(p.__file__).with_suffix(".json").read_bytes()
    return dict(
        manifest_sha256=meta["manifest_sha256"],
        pair_sha256=sha256(raw).hexdigest(),
        swap=json.loads(raw)["registered"]["local"][0],
        holders=meta["holders"],
        starts=[list(row) for row in STARTS],
        unit=p.UNIT,
        registered=trial(s, ids, distance, 0),
        step=trial(s, ids, distance, 1 / 144),
    )


verify = p.replay("registered", "step")

if __name__ == "__main__":
    p.cli(read, __file__, verify=verify)
