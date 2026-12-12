"""Reciprocal weighting of the existing finite c2 pulse records."""

import argparse
import json
import numpy as np
from scipy.signal import fftconvolve

from . import response as mix

R = 40
T = mix.a.LAGS
WIDTH = 48
STARTS = (0, 16)
parent = mix.a.passive
H = mix.H
K = mix.K


def plane():
    """Same uniform row launch by spatial Fourier factors on the 1024 chart."""
    q = np.arange(parent.t.f.PERIOD)
    lam = 8 * np.sin(q * np.pi / len(q)) ** 2
    theta = 2 * np.arcsin(np.sqrt(lam) / 6)
    wave = (
        -H
        * lam
        * np.sin(theta * np.arange(T + 1)[:, None])
        / np.where(q == 0, 1.0, np.sin(theta))
    )
    return np.fft.ifft(wave, axis=1).real


def first(stream):
    """First magnetic record from any electric stream on the regular chart."""
    result = -6 * H * stream
    for d in parent.t.m.U:
        result += H * np.roll(stream, d, axis=(0, 1))
    return result


def behind(row, points, weights, read):
    """Propagate from each terminal aperture, then transpose the time convolution."""
    q = R // 2 + 1
    stream = np.zeros((2 * q + 1, 2 * q + 1))
    stream[1:-1, q] = weights
    kernel = parent.t.f.lens.history(first(stream), T, points - [0, R])
    rows = []
    for block in np.array_split(kernel, min(16, len(points)), axis=1):
        values = fftconvolve(read[::-1, None], block, axes=0)[: T + 1][::-1]
        rows.append(values)
    return row[:, points[:, 1] + R] * np.column_stack(rows)


def weight(points):
    row = plane()
    times = np.arange(T + 1)
    filt = (1 - (2 * np.arange(WIDTH + 1) / WIDTH - 1) ** 2) ** 6
    direct = np.convolve(row[:, 2 * R], filt)[: T + 1]
    dt = np.gradient(direct)
    mean = times @ direct**2 / (direct @ direct)
    proj = 2 * (times - mean) * direct / (direct @ direct)
    angle = -parent.C * dt / (dt @ dt)

    def pull(v):
        return np.convolve(v[::-1], filt)[: T + 1][::-1]

    aperture = np.arange(-R // 2, R // 2 + 1)
    w = np.maximum(1 - (3 * aperture / R) ** 2, 0) ** 6
    w /= w.sum()
    slope = w * aperture / (w @ aperture**2)
    return behind(row, points, w, pull(proj)), behind(row, points, slope, pull(angle))


def survey(points):
    data = json.loads((parent.HERE / "clocks.json").read_text())
    y0 = data["blank"][1] - 0.5
    y = {(i, j): prob - 0.5 for i, j, _, prob in data["clocks"]}
    return -2 * K**2 / 16 * np.log([y[tuple(x)] / y0 for x in points])


def replay():
    i, j = np.mgrid[-2 * R : 2 * R + 1, -R : R + 1]
    mask = abs(2 * i + j - R) < 2 * R
    points = np.stack([i[mask], j[mask]], axis=1)
    v = survey(points)
    slots = (T + 1) * len(points)
    wt, wa = weight(points)
    fixed = json.loads((parent.HERE.parent / "beam/readings.json").read_text())["4"][
        "runs"
    ][0]
    ref = next(row for row in fixed["rows"] if row["width"] == WIDTH)
    assert slots == fixed["slots"] and fixed["r"] == R
    control = -parent.t.contrast(v, 4)
    prior = [float((control * wt).sum()), float((control * wa).sum())]
    np.testing.assert_allclose(prior, [ref["delay"], ref["angle"]], rtol=1e-9, atol=0.0)
    end = T + max(STARTS)
    assert (
        end + max(abs(points[:, 0] + points[:, 1]).max(), abs(points).max())
        <= parent.t.c.CROP
    )
    stream = np.zeros((3, 3))
    stream[1, 1] = 1.0
    G = parent.t.f.lens.history(first(stream), end, points)
    runs = {}
    for label, z in (("blank", 0 * v), ("standing", v)):
        entries = {}
        for name, tickets in mix.PROGRAMS.items():
            pilot = mix.change(G, z, tickets)[1]
            entries[name] = []
            for start in STARTS:
                # A must hit the hand, all three B choices transmit the pilot.
                factor = pilot[start : start + T + 1] / (mix.CHOICES * slots)
                entries[name].append(
                    dict(
                        launch=start,
                        delay=float((wt * factor).sum()),
                        angle=float((wa * factor).sum()),
                    )
                )
        runs[label] = entries
    return dict(R=R, slots=slots, width=WIDTH, prior=prior, runs=runs)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--verify", action="store_true")
    args = parser.parse_args()
    if not __debug__:
        raise RuntimeError("Assertions required")
    result = replay()
    if args.verify:
        ref = json.loads((mix.HERE / "beam.json").read_text())
        mix.verify(result, ref)
        print("Verified active signed beam predictions on both launches.")
    else:
        print(json.dumps(result, indent=2, allow_nan=False))
