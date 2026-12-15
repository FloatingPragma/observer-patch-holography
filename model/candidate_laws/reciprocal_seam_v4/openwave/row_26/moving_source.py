"""Compare a moving ordered score with the positions in the whole Level 4 survey."""

import json
from functools import lru_cache
from pathlib import Path
import numpy as np

from . import bend_action as act, exterior_balance as e, slab

OUT = Path(__file__).with_suffix(".json")
SCALE = 10**7
# Survey support at the six addresses. Each triangle is checked against every
# comparison in the enrolled population in survey_kernel.py.
BOTTOM = [(4763, 2724, 1563), (4763, 2168, 2724)]
TOP = (2885, 727, 385)


@lru_cache(maxsize=1)
def survey():
    arm, names, _, _, _, _, grid, error = slab.recover(4)
    saved = json.loads(slab.OUT.read_bytes())[3]
    assert saved["archive_sha256"] == arm["archive_sha256"]
    assert saved["manifest_sha256"] == act.MANIFEST
    assert saved["seed"] == 2026120113
    ids = np.searchsorted(names, act.HOLDERS)
    assert np.array_equal(names[ids], act.HOLDERS)
    assert max(error) <= 10**6 and abs(grid).max() < 100 * slab.S
    return names, ids, grid, error


def rounded():
    # The lower integer brackets cost <1e-12 on each multiplier.
    # Orthogonal axes x,z use one signed coordinate each; y uses two.
    _, _, grid, _ = survey()
    a, b = 850650808352, 525731112119
    for j, v in enumerate((a, b)):

        def check(k):
            s = 2 * k * k - 10**24
            assert (-1) ** j * s > 0
            return (-1) ** j * (5 * s * s - 10**48)

        assert check(v) < 0 < check(v + 1)
    x, z, r, s = grid.astype(object).T
    return (
        np.stack((a * x, b * r + a * s, b * z), axis=1) * SCALE // (2 * slab.S * 10**12)
    ).astype(np.int64)


def offsets():
    # Exact lower bound from all candidate translations, with no nearest
    # neighbour or triangulation heuristic. On axis x the list is sorted.
    names, ids, _, _ = survey()
    pos = rounded()
    order = np.argsort(pos[:, 0])
    points = pos[order]
    gap = 31 * SCALE // 1000 + 8
    origin = pos[ids[2]]
    active = np.arange(len(names))
    counts = []
    for holder in (1, 3, 4):
        targets = pos[active] + pos[ids[holder]] - origin
        low = np.searchsorted(points[:, 0], targets[:, 0] - gap)
        high = np.searchsorted(points[:, 0], targets[:, 0] + gap, side="right")
        keep = [
            np.any(np.all(np.abs(points[left:right] - x) <= gap, axis=1))
            for left, right, x in zip(low, high, targets, strict=True)
        ]
        active = active[keep]
        counts.append(len(active))
    assert names[active].tolist() == [290]
    return counts


def delta():
    # Push two kets on the one-marker sector, without measuring intermediate letters.
    a, b = act.launch(1), act.launch(-1)
    for t in range(6):
        yield np.outer(a, a.conj()) - np.outer(b, b.conj())
        for j in range(t % 2, 5, 2):
            a, b = act.turn(a, j), act.turn(b, j)


def local(d, sites):
    # All markers outside the triple contribute to the all-same word.
    ids = np.array([9, 3, 1])
    m = np.zeros((27, 27), dtype=complex)
    m[np.ix_(ids, ids)] = d[np.ix_(sites, sites)]
    m[0, 0] = np.trace(d) - np.trace(m)
    return m


def changes():
    out = []
    for t, d in enumerate(delta()):
        u = e.labels("BA"[t % 2])
        out.append(
            [
                (u.conj().T @ local(d, sites) @ u).diagonal().real
                for sites in ((1, 2, 3), (4, 3, 2))
            ]
        )
    return np.array(out)


def report():
    # Fixed rational grid for the signed differences of the 27 outcome rates.
    scale = 10**10
    return dict(
        level=4,
        manifest_sha256=act.MANIFEST,
        holders=act.HOLDERS,
        seed=2026120113,
        scale=scale,
        ordered_labels=np.rint(changes() * scale).astype(np.int64).tolist(),
        origin_at_release="B",
        check_sites=[291, 481, 483],
        max_error_in_chart_units=".031",
        surviving_offsets=offsets(),
    )


if __name__ == "__main__":
    OUT.write_text(json.dumps(report(), indent=2) + "\n")
