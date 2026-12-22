"""Independent longitudinal fit via tagged endpoints and explicit spectral projection."""

from functools import lru_cache
from itertools import combinations

import numpy as np

from ...chime import sphere


@lru_cache(maxsize=2)
def _modes(faces):
    """Native seam indices are sorted pairs of corners. Put plus at the lower home."""
    incident = {}
    for home, face in enumerate(faces):
        for side in combinations(sorted(face), 2):
            incident.setdefault(side, []).append(home)
    if not incident or any(len(homes) != 2 for homes in incident.values()):
        raise ValueError("expected two homes on every seam")
    low, high = np.array([incident[k] for k in sorted(incident)]).T
    laplacian = np.diag(np.bincount(np.r_[low, high])).astype(float)
    laplacian[low, high] = laplacian[high, low] = -1
    values, vectors = np.linalg.eigh(laplacian)
    if abs(values[0]) > 1e-10 or values[1] <= 1e-10:
        raise ValueError("expected a connected screen")
    home_modes = vectors[:, 1:] / np.sqrt(values[1:])
    return home_modes, home_modes[low] - home_modes[high]


def _columns(info, rows):
    """Telescope each live path. Freeze the displacement before its cancelling contact."""
    initial = np.asarray(info["initial_loads"], dtype=int)
    words = sphere._codes(info).reshape(len(initial), info["passes"], 3).astype(int)
    final = words[:, :-1, -1] // 3 % 3
    if not np.array_equal(final, words[:, 1:, 0] // 27):
        raise ValueError("inconsistent successive loads")
    count = final.shape[1]
    tagged = np.zeros((3, count, len(initial)), dtype=int)
    times = np.arange(count)
    seen = set()
    for row in rows:
        origin, q, t = row["origin"], row["q"], row["t"]
        cancel, _, site, _ = row["cancel"]
        if (
            origin in seen
            or q not in (-1, 1)
            or initial[origin] != 1 + q
            or cancel != t
            or not 1 <= t <= count + 1
            or len(row["closes"]) != t + 1
            or row["closes"][0] != origin
        ):
            raise ValueError("inconsistent release track")
        seen.add(origin)
        # A read can follow further neutral swaps on the cancelling write.
        # Neither its final home nor those swaps enter the live displacement.
        position = np.full(count, site, dtype=int)
        position[: t - 1] = row["closes"][1:t]
        column = tagged[int(q > 0)]
        column[:, origin] -= q
        column[times, position] += q
    tagged[2] = final.T - initial - tagged[0] - tagged[1]
    if np.any(tagged.sum(axis=-1)):
        raise ValueError("unbalanced home column")
    return tagged


def stats(info, tape, rows):
    """Return raw X'X, X'y, y'y in vacancy, double, remainder order for one start."""
    home, edge = _modes(tuple(map(tuple, info["faces"])))
    sources = _columns(info, rows)
    meters = (tape["lo"][1:] + tape["hi"][1:]) / 2
    if meters.shape != (sources.shape[1], len(edge)) or not len(meters):
        raise ValueError("wrong next-opening window")
    # The time projection commutes with the spatial projection. Subtract the
    # start's own mean on every coordinate before flattening the observations.
    x = (sources - sources.mean(axis=1, keepdims=True)) @ home
    y = (meters - meters.mean(axis=0)) @ edge
    x = x.reshape(3, -1).T
    y = y.ravel()
    return x.T @ x, x.T @ y, float(y @ y)
