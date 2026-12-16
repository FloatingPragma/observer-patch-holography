"""Two estimates of the 52 interference on the raw priority-ordered release."""

import json
from pathlib import Path

import numpy as np

from ..row_26 import wide_push as w


OUT = Path(__file__).with_suffix(".json")
STOPS = (0, 39, 40, 41, 42)
SEPARATION = 22


def facing(layers, n):
    """Read each holder's first direction in the sweep."""
    face = np.zeros(n)
    for step in layers:
        for j in step:
            if not face[j]:
                face[j] = 0.5
            if not face[j + 1]:
                face[j + 1] = -0.5
    assert np.all(face)
    return face


def oriented(z):
    """Sum of the oriented swaps with 1, after summing unsampled labels."""
    v = z.reshape(len(z), -1)
    return np.triu((v.conj() @ v.T).imag, 1).sum()


def positions(pair, b):
    v, raw = pair
    p = (abs(raw) ** 2).sum(axis=1).reshape(len(v), len(v))
    return p, np.array([p.sum(1) - b * abs(v) ** 2, p.sum(0)]) / (1 + b)


def readings(pair, b, pos, face):
    v, y = pair
    z = y.reshape(len(v), len(v), -1)
    lower = (oriented(z) - b * oriented(v)) / (1 + b)
    colour = oriented(z.swapaxes(0, 1)) / (1 + b)
    # Deliberately use the even/odd faces of another schedule as a control.
    wrong = pos @ ((-1.0) ** np.arange(len(v))) / 2
    return pos @ face + [lower, colour], wrong + [lower, colour]


def report():
    n = w.step.N
    layers = w.calendar()[0]
    face = facing(layers, n)
    pair = w.aligned(w.prepare(SEPARATION), back=True)
    b = float(np.linalg.norm(w.incoming()) ** 2)
    occ = b / (1 + b)
    wall = np.zeros(2)
    rows = []
    for sweep in range(STOPS[-1] + 1):
        if sweep:
            for bonds in layers:
                pair = w.apply(pair, bonds)
        p, pos = positions(pair, b)
        if sweep:
            wall += pos[:, 0] - pos[:, -1]
        if sweep not in STOPS:
            continue
        scores, alt = readings(pair, b, pos, face)
        if sweep == 0:
            initial = scores
            other = alt
        gains = scores - initial - wall
        # The following terminal questions are held apart from both gains.
        z = pair[1].reshape(n, n, -1)
        c = np.triu((z.conj() * z.swapaxes(0, 1)).imag.sum(axis=2), 1).sum() / (1 + b)
        passed = np.triu(p, 1).sum() / (1 + b)
        g = gains[1]
        floor = 2 * g * g / (occ + np.sqrt(occ**2 - 4 * g * g))
        rows.append(
            dict(
                sweep=sweep,
                diagonal=(pos @ face).tolist(),
                scores=scores.tolist(),
                endpoints=wall.tolist(),
                gains=gains.tolist(),
                wrong_calendar=(alt - other - wall).tolist(),
                order_current=float(c),
                crossed=float(passed),
                minimum=float(floor),
                raw_displacement=float(pos[0] @ np.arange(n)),
            )
        )
    return dict(
        release=w.step.s.RELEASE,
        manifest=w.step.PIN,
        archive=w.step.DIGEST,
        seed=w.step.s.SEED,
        cells=SEPARATION,
        lower=w.step.SITES[w.LOWER : w.LOWER + 2],
        columns=["5 live minus blank", "2"],
        occupied=occ,
        rows=rows,
    )


if __name__ == "__main__":
    OUT.write_text(json.dumps(report(), indent=2, allow_nan=False) + "\n")
