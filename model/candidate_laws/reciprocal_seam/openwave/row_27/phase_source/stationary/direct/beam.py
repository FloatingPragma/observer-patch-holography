"""Free packet and the matched-source scattering derivative on a regular chart."""

import argparse
import json
from pathlib import Path
import numpy as np
from model.candidate_laws.reciprocal_seam.openwave.row_27.phase_source.stationary.medium.dynamic import (
    compare as c,
)

HERE = Path(__file__).resolve().parent
U, B, H = c.g.U, c.g.B, c.old.H
WAVE = 1.2


def history(initial, n, points):
    """C2 scalar recurrence read only at requested places, no periodic boundary."""
    start = (len(initial) - 1) // 2
    reach = n + int(np.max(np.abs(points)))
    span = start + n + 3
    xy = tuple(np.moveaxis(points + span, -1, 0))
    prev = np.zeros((2 * span + 1, 2 * span + 1), initial.dtype)
    cur = np.zeros_like(prev)
    cur[span - start : span + start + 1, span - start : span + start + 1] = initial
    result = np.zeros((n + 1, *points.shape[:-1]), initial.dtype)
    for t in range(1, n + 1):
        result[t] = cur[xy]
        # Each update includes a one-face expansion from the initial support.
        # Retain the part in the backwards cones to the requested places.
        r = min(start + t, reach - t + 1)
        i = slice(span - r, span + r + 1)
        j = slice(span - r - 1, span + r)
        k = slice(span - r + 1, span + r + 2)
        prev[i, i] = (
            4 / 3 * cur[i, i]
            - prev[i, i]
            + (cur[i, j] + cur[i, k] + cur[j, i] + cur[k, i] + cur[j, k] + cur[k, j])
            / 9
        )
        cur, prev = prev, cur
    return result


def incoming(radius):
    # One signed electric circulation pattern and its quadrature on the sender.
    i = np.arange(-radius // 2, radius // 2 + 1)
    p = np.stack(np.meshgrid(i, i, indexing="ij"), axis=-1) @ B
    return (abs(i[:, None] + i) <= radius // 2) * np.exp(
        -(p * p).sum(axis=-1) / (2 * radius) + 1j * WAVE * p[..., 1]
    )


def detector(blank, change, radius):
    time = np.arange(len(blank))
    window = (time >= 4 * radius) & (time <= 6 * radius)
    a = blank[window, 1]
    x = change[window, 1]
    grad = (change[window, 2] - change[window, 0]) / 2
    n = np.vdot(a, a).real
    t = np.vdot(a, time[window] * a).real / n
    delay = 2 * np.vdot(a * (time[window] - t), x).real / n
    tilt = np.vdot(a, grad).imag / (n * WAVE)
    return dict(
        centroid=t,
        norm=np.sqrt(n),
        relative=np.linalg.norm(change[window]) / np.linalg.norm(blank[window]),
        delay=delay,
        tilt=tilt,
    )


def evaluate(radius, source):
    midpoint = np.array([-radius // 2, radius])
    D = 2 * midpoint + np.arange(-1, 2)[:, None] * U[0]
    impact = np.array([radius, 2, -2, 0])
    # Both charged bonds, all six rotations, each with its two incident faces.
    A = (
        midpoint
        - impact[:, None, None, None, None] * U[0]
        + c.OFFSETS[None, :, :, None, :]
        + np.stack((0 * U, U), axis=1)[None, None, :, :, :]
    )
    detector_sites = D[:, None, :] + np.vstack([0 * U[0], U])
    n = 6 * radius
    together = np.vstack([A.reshape(-1, 2), detector_sites.reshape(-1, 2)])
    values = history(incoming(radius), n, together)
    f = values[:, -21:].reshape(n + 1, 3, 7)
    blank = 6 * f[:, :, 0] - f[:, :, 1:].sum(axis=-1)
    np.testing.assert_allclose(blank[:, 0], blank[:, 2], atol=2e-13)
    field = values[:, :-21].reshape((n + 1,) + A.shape[:-1])
    pilot = field[..., 0] - field[..., 1]
    distances = D[:, None, None, None, None, :] - A[None]
    kernel = history(np.ones((1, 1)), n, distances)
    response = kernel[..., 0] - kernel[..., 1]
    weights = H * c.P**2 * np.array(source["bonds"]) / (6 * c.old.KAPPA)
    rows = []
    for a, offset in enumerate(impact):
        change = np.zeros_like(blank)
        for i in range(3):
            for j in range(2):
                for e in range(6):
                    change[:, i] += (
                        weights[j]
                        * np.convolve(pilot[:, a, j, e], response[:, i, a, j, e])[
                            : n + 1
                        ]
                    )
        rows.append(
            dict(
                offset=int(offset),
                max_pilot=float(np.max(abs(pilot[:, a]))),
                **detector(blank, change, radius),
            )
        )
    return dict(radius=radius, records=rows)


def run():
    source, *_ = c.source()
    return dict(
        source=source,
        wave=WAVE,
        rows=[evaluate(r, source) for r in (12, 20, 28, 36, 44, 52, 68, 84)],
    )


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Assertions required")
    p = argparse.ArgumentParser()
    p.add_argument("--verify", action="store_true")
    data = run()
    if p.parse_args().verify:
        c.g.verify(data, json.loads((HERE / "readings.json").read_text()))
        print(
            "Verified the signed source, bypass packet, both bearings and all controls."
        )
    else:
        print(json.dumps(data, indent=2, allow_nan=False))
