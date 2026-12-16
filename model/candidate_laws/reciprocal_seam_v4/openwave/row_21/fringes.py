"""Reciprocal contraction of two held interference patterns on the registered field step."""

from functools import lru_cache
import json
from math import sqrt
from pathlib import Path

import numpy as np

from ....reciprocal_seam.openwave.row_21.signal_order import phase_frame as field

OUT = Path(__file__).with_suffix(".json")
CLOCKS = (((2, 0), (-2, 0)), ((4, 0), (-1, 0)))
MARKS = (((3, 2), (-1, 2)), ((15, 8), (5, 8)))
SIZES = (128, 256, 512, 1024)


# L origin, two longitudinal steps, one write, held longitudinal and delayed observation.
def stops(n):
    return ((0, 0), (2, 0), (0, 1), (n // 16, n // 4))


@lru_cache
def samples(n, mode):
    """Signed magnetic pairs at successive stops. Filter the resolved Fourier component."""
    u, v = mode
    # Projection across actual translates. A shift of x uses the location (x,−x/2).
    stride = int(np.gcd.reduce([n, u, v]))
    indices = np.arange(0, n, stride)
    w = np.exp(-2j * np.pi * indices / n) / len(indices)
    need = {j for _, t in stops(n) for j in (t, t + 1)} | {2}
    z = {
        i: a + 1j * b
        for i, (a, b) in enumerate(field.face_records(n, mode, max(need)))
        if i in need
    }
    axis = np.arange(n)
    observed = tuple(field.read_winding(z[1][axis * k % n]) for k in mode)
    assert observed == mode

    def phasor(x, t):
        return w @ z[t][(indices + u * x - v * (x // 2)) % n]

    c = phasor(0, 2) / (2 * phasor(0, 1))
    assert abs(c.imag) < 1e-10 and 0 < c.real < 1
    r = c.real + 1j * sqrt(1 - c.real**2)
    return np.array(
        [(phasor(x, t + 1) - r * phasor(x, t)) / phasor(0, 1) for x, t in stops(n)]
    )


def slopes(signals):
    """Infer phase change per write and per face from three local readings."""
    a, x, t, _ = signals
    return np.array([np.angle(t / a), np.angle(x / a) / 2])


def read(panel, n):
    def clock(pair):
        a, b = (slopes(panel[v]) for v in pair)
        return np.array([-(a + b) / 2, (a - b) / 2])

    lab, moving = map(clock, CLOCKS)
    transform = moving @ np.linalg.inv(lab)
    # Speed relative to the optical standard, read from motion of the zero beat.
    speed = -transform[1, 0] / transform[1, 1]
    predicted = sqrt(1 - speed * speed)
    rate = transform[0, 0] + speed * transform[0, 1]
    common = transform.copy()
    common[0] = [rate, 0]
    records = []
    for j, (u, v) in enumerate(MARKS):
        fringe = panel[u] / panel[v]
        grad = slopes(fringe)
        local = grad @ np.linalg.inv(lab)
        other = grad @ np.linalg.inv(moving)
        synced = local @ np.linalg.inv(common)
        contraction = abs(local[1] / other[1]) if j == 0 else abs(other[1] / local[1])
        control = abs(local[1] / synced[1]) if j == 0 else abs(synced[1] / local[1])
        # Forecast a separately recorded relative phase from the measured speed
        # and spacing in the pattern's own frame. Predict zero drift in its rest limit.
        x, t = stops(n)[-1]
        time, place = (lab if j else moving) @ [t, x]
        rest = other if j else local
        direction = -1 if j else 1
        prediction = np.exp(
            1j * rest[1] * (place + direction * speed * time) / predicted
        )
        no_contraction = np.exp(1j * rest[1] * (place + direction * speed * time))
        held = fringe[-1] / fringe[0]
        records.append(
            dict(
                contraction=float(contraction),
                common_time=float(control),
                drift_L=float(-local[0] / local[1]),
                drift_R=float(-other[0] / other[1]),
                no_contraction_error=float(abs(held - no_contraction)),
                held_phase=[float(held.real), float(held.imag)],
                held_error=float(abs(held - prediction)),
            )
        )
    return dict(
        period=n,
        speed=float(speed),
        tick_ratio=float(rate),
        predicted=float(predicted),
        calibration=transform.tolist(),
        patterns=records,
    )


def report():
    sha, rim, *_ = field.calibration()
    results = []
    for n in SIZES:
        records = {
            mode: samples(n, mode) for pair in (*CLOCKS, *MARKS) for mode in pair
        }
        results.append(read(records, n))
    return dict(
        manifest_sha256=sha,
        camera_rim=rim,
        clock_pairs=CLOCKS,
        patterns=MARKS,
        panels=results,
    )


if __name__ == "__main__":
    OUT.write_text(json.dumps(report(), indent=2) + "\n")
