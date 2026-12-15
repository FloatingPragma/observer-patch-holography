"""Measure sensitivity to one local mark phase between the two return events."""

from math import sin
from pathlib import Path
import json
import numpy as np

from ...dynamics import Sector
from . import two_tails as t

OUT = Path(__file__).with_suffix(".json")
ANGLE = 0.01


def paths():
    size, start = t.guide.geometry(t.HORIZON)
    edges = [(i, i + 1) for j in (0, 1) for i in range(j, size - 1, 2)]
    sector = Sector(
        edges, {i: 1 + int(i == start) for i in range(size)}, [0] * len(edges)
    )
    slots = np.array([w.index(2) for w in sector.words])
    pilots = np.zeros((size, 2))
    pilots[start : start + 4] = t.guide.PILOTS
    return sector, slots, pilots[slots], np.argsort(slots)[start : start + 4]


def run(guide, n, scale):
    sector, slots, pilots, taps = guide
    # n writes to the midpoint and n writes after it, both start with layer A.
    if n % 2:
        raise ValueError("an even number of sweeps is required")
    half = sector.evolve(n, pilots[:, 0])
    final_d = sector.evolve(2 * n, pilots[:, 1])[taps]

    def read(phase):
        wave = np.column_stack([sector.evolve(n, half * phase[slots])[taps], final_d])
        # Vacuum plus the pilot. Local signs are read on fresh preparations.
        return (1 + np.stack([wave.real, wave.imag], axis=-1)) / 2

    def pair(mask):
        return np.stack([read(np.exp(1j * sign * ANGLE * mask)) for sign in (1, -1)])

    def record(tapes):
        h = 2 * t.guide.ordered(tapes).imag
        return dict(
            h=h, response=scale * h, slope=scale * (h[0] - h[1]) / (2 * sin(ANGLE))
        )

    unit = np.eye(len(slots))
    plain = t.guide.ordered(read(unit.sum(axis=0)))
    signals = pair(unit[50])
    pulse = record(signals)
    return dict(
        sweeps=n,
        phase_after_write=n,
        read_after_write=2 * n,
        unperturbed_z=2 * scale * plain.imag,
        unperturbed_real=plain.real,
        E_plus_XY=signals[:, :, 0, :],
        D_plus_XY=signals[0, :, 1, :],
        at_50=pulse,
        at_51=record(pair(unit[51])),
        at_33=record(pair(unit[33])),
        opposite_pair=record(pair(unit[50] - unit[51])),
        ratio=pulse["slope"] / (2 * scale * plain.real),
    )


def report():
    key, homes = t.pair.r.v.find(t.pair.r.md.GROUP)
    digest = t.pair.sha256(t.pair.MANIFEST.read_bytes()).hexdigest()
    if digest != t.pair.r.v.o.ci.g.PIN:
        raise ValueError("manifest mismatch")
    data = t.pair.taps(key, 0, horizon=5)
    clicks = [t.contact(data, m) for m in (t.EARLY, t.LATE)]
    k = t.pair.calibrate(data["24"][5])
    base = k[0] ** 2 - k[1:] @ k[1:]
    guide = paths()
    return dict(
        group=t.pair.r.md.GROUP,
        receiver_24=homes[[2, 4]],
        manifest_sha256=digest,
        field=0,
        clicks=clicks,
        gain_squared=base,
        holders=len(guide[1]),
        phase_angles=[ANGLE, -ANGLE],
        comparisons=[
            run(guide, int(N * (t.LATE - t.EARLY)), 2 * N**2 * np.prod(clicks) / base)
            for N in t.CLOCKS
        ],
        metric_perturbation=None,
    )


if __name__ == "__main__":
    print(json.dumps(report(), indent=2, allow_nan=False, default=lambda x: x.tolist()))
