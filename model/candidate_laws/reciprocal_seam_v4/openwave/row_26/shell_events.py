"""Two local pulse crossings on the compact-current guides and an annular event control."""

import json
from math import pi, sqrt
from pathlib import Path

import numpy as np

from ...dynamics import Sector
from ..row_28 import guide_current as g

OUT = Path(__file__).with_suffix(".json")
SIZE, START = g.geometry(4)
ARMS = {"E": g.E, "D": g.D, "D_aligned": np.abs(g.D)}
DISTANCES = (1, 2, 3, 4, 5)


def probes():
    """Retain all words with zero or one of each of colours 2 and 3."""
    edges = [(i, i + 1) for a in range(2) for i in range(a, SIZE - 1, 2)]
    parts = []
    for tags in ((), (2,), (3,), (2, 3)):
        labels = dict.fromkeys(range(SIZE), 1)
        labels.update(enumerate(tags))
        parts.append(Sector(edges, labels, [0] * (SIZE - 1)))
    assert all(not s.electric.any() for s in parts)
    words = np.array([w for s in parts for w in s.words])
    off = np.cumsum([0] + [len(s.words) for s in parts[:-1]])
    swaps = np.hstack([s.swaps + d for s, d in zip(parts, off, strict=True)])
    return words, swaps, parts[0].layers


def trial(panel, profile, distance, *, insert=True):
    """Record presence of 2 at its front, preserving each answer until the 3 check."""
    words, swaps, layers = panel
    sender = START + int(np.flatnonzero(profile)[-1])
    end = sender + distance
    slot = 1 + distance
    psi = np.zeros((len(words), 1), complex)
    psi[0] = 1
    for w in np.flatnonzero((words == 2).any(1) & ~(words == 3).any(1)):
        k = np.argmax(words[w] == 2) - START
        if 0 <= k < 4:
            psi[w] = profile[k]
    psi /= sqrt(2)
    hit = words[:, end] == 2
    late = words[:, end] == 3
    for visit in range(1, slot + 3):
        for edge in layers[(visit - 1) % 2]:
            psi = ((1 - 1j) * psi + (1 + 1j) * psi[swaps[edge]]) / 2
        if visit < slot:
            assert not psi[hit].any()
        if visit < slot + 2:
            assert not psi[late].any()
        if visit == slot:
            psi = np.column_stack((psi[:, 0] * ~hit, psi[:, 0] * hit))
        if visit == 3 and insert:
            # No 3 yet. At this holder interchange 1 and 3, leaving 2 alone.
            ids = np.flatnonzero((words[:, sender] == 1) & ~(words == 3).any(1))
            lookup = {tuple(w): i for i, w in enumerate(words)}
            targets = words[ids].copy()
            targets[:, sender] = 3
            dest = [lookup[tuple(w)] for w in targets]
            psi[dest] = psi[ids]
            psi[ids] = 0
    p = abs(psi) ** 2
    assert abs(p.sum() - 1) < 1e-12
    return dict(
        receiver=end,
        records=[slot, slot + 2],
        first=float(p[:, 1].sum()),
        second=float(p[late].sum()),
        joint=float(p[late, 1].sum()),
    )


def survey(u, v, mass=0.0, tilt=0.0, width=0.005):
    """Synthetic pulse gates, same areal annulus and constant event density one."""
    x, w = np.polynomial.legendre.leggauss(32)
    r = (u + v) / 2 + (v - u) * x / 2
    f = 1 - r * r - 2 * mass / r
    clock = np.exp(tilt * r) * np.sqrt(f)
    volume = 4 * pi * (v - u) / 2 * w * r * r / np.sqrt(f)
    events = volume * clock * width
    gate = np.exp(tilt * u) * sqrt(1 - u * u - 2 * mass / u)
    return dict(
        volume=float(volume.sum()),
        fixed_coordinate=float(events.sum()),
        fixed_emitter=float(events.sum() / gate),
        local_weight=float((events / (clock * width)).sum()),
    )


def report():
    panel = probes()
    src = json.loads(OUT.with_name("shell_readout.json").read_bytes())
    u, v = 0.25, 0.5

    def slope(pulse):
        energy = pulse["energy_from_stress"]
        return dict(
            width=pulse["width"],
            eta_dlog_emitter_count=energy / (4 * u * (1 - u * u)),
            eta_dvolume=pi * energy * (1 / sqrt(1 - v * v) - 1 / sqrt(1 - u * u)),
        )

    return dict(
        holders=SIZE,
        taps=list(range(START, START + 4)),
        protocols={k: [trial(panel, y, d) for d in DISTANCES] for k, y in ARMS.items()},
        control={
            key: survey(u, v, m, t)
            for key, m, t in [
                ("blank", 0, 0),
                ("mass", 0.001, 0),
                ("lapse_only", 0, 0.01),
            ]
        },
        conditional=[slope(pulse) for pulse in src["predictions"]],
    )


if __name__ == "__main__":
    print(json.dumps(report(), indent=2))
