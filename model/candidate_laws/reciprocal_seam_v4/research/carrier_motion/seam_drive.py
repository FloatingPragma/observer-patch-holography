"""Can timed strict comparisons excite the translated scalar?

Three separate calculations: finite Fourier pilots on a regular continuation,
the observed Wick means in the planar limit, and the independent bulk integral.
No Level 202 history is populated with the additional preparations.
"""

import json
from itertools import product
from math import pi, sqrt

import numpy as np

from . import sky_signal as sky
from . import sky_signal_train as train

SIDE = 11
CELL = 4 * pi / sqrt(3)
EDGES = np.array([[1.0, 0.0], [0.5, sqrt(3) / 2]])
DELAY = 0.5
GAIN = sqrt(sky.C0 * sky.V0 / 18)
IMPULSE = GAIN / sky.C0**2
C1 = sqrt(2) / 12
C2 = pi / sqrt(3)
# Order the slots ahead of the trial. The signs multiply BOTH Wick readings.
# A patch with U,V weights (x,y) sees the real wave xU + yV.
BLOCKS = (
    (1, 0, 16 * C1),
    (2, 0, -C1),
    (0, 1, -16 * C1),
    (0, 2, C1),
    (2, 1, C2),
    (2, -1, -C2),
    (1, 2, -C2),
    (1, -2, C2),
)


def programme():
    """Axial vectors at grid sites for two time settings. No zero mode."""
    g = np.array(list(product(range(SIDE), repeat=2)))
    h = np.array(list(product(range(-4, 5), repeat=2)))
    h = h[(h[:, 0] > 0) | ((h[:, 0] == 0) & (h[:, 1] > 0))]
    square = h[:, 0] ** 2 - h[:, 0] * h[:, 1] + h[:, 1] ** 2
    r, h = np.sqrt(square[square <= 16]), h[square <= 16]
    # h and -h describe a single real mode. Synthesize the three real profiles.
    p = (2 * pi / CELL) * h @ np.linalg.inv(EDGES).T
    shape = np.exp(-r) / r
    f = np.array([shape, shape / np.tan(DELAY * r), -shape / np.sin(DELAY * r)])
    j = -1j * f[:, :, None] * (p @ np.linalg.inv(EDGES)) / IMPULSE
    phi = 2 * pi / SIDE * (g @ h.T)
    rows = 2 * np.einsum("gi,tij->tgj", np.exp(1j * phi), j).real / SIDE**2
    return g, h, r, rows


def row_mean(w, count):
    """Two equal rows of count attempts, with opposite midpoint offsets.

    In each direction use starts 64,70,... and -65,-71,... .
    The return is the pair's directed difference, including the two ends.
    """
    # Sum exp(-iw*(64.5+6*j)) and its conjugate.
    centre = 64.5 + 3 * (count - 1)
    even = (
        2
        * count
        * np.cos(w * centre)
        * np.sinc(3 * w * count / pi)
        / np.sinc(3 * w / pi)
    )
    return 2j * np.sin(w / 2) * even


def pilots(m, mu=1.5, variance=2.25):
    """Finite exact trigonometric sums. The observation unit is the area integral."""
    g, h, r, rows = programme()
    cells = SIDE * m * m
    a = CELL / cells
    w = (2 * pi / cells) * h
    lam = (
        4 * (np.sin(w / 2) ** 2).sum(axis=1) + 4 * np.sin((w[:, 0] - w[:, 1]) / 2) ** 2
    )
    theta = 2 * np.arcsin(np.sqrt(lam) / 6)
    tick = a * sky.C0 / 3
    pref = GAIN * a**1.5 / lam
    n = np.rint(rows / (2 * mu * sqrt(a))).astype(int)
    # All rows on one ray stay out of the other ray's strip. Allow a
    # second parallel copy of each part for the double-strength controls.
    assert 2 * (66 + 6 * np.max(abs(n))) + 8 < m * m
    shifted = np.zeros((3, len(r)), complex)
    noise = np.zeros(shifted.shape)
    for j, idx in enumerate(n):
        for k in range(2):
            counts = idx[:, k]
            delta = w[:, k, None]
            origin = g * (m * m)
            origin[:, 1 - k] += 7 * j
            phases = np.exp(-1j * (w @ origin.T))
            pair = row_mean(delta, np.abs(counts))
            shifted[j] += pref * mu * (phases * pair @ np.sign(counts))
            noise[j] += (
                (pref * 2 * np.sin(delta[:, 0] / 2)) ** 2
                * variance
                * 2
                * np.sum(abs(counts))
            )

    # A jump changes E and leaves the initial magnetic mean alone. The first
    # post-jump scalar ratio is 1-lambda/9, not cos(theta).
    def rotation(n):
        return np.cos(n * theta) - np.tan(theta / 2) * np.sin(n * theta)

    d = round(DELAY / tick)

    def observe(stop):
        f0, f1 = rotation(stop), rotation(stop + d)
        obs = np.array([f0 * shifted[0], f0 * shifted[1] + f1 * shifted[2]])
        var = np.array([f0**2 * noise[0], f0**2 * noise[1] + f1**2 * noise[2]])
        return obs, var

    # Each team reconstructs the two real temporal coefficients of each
    # complex Fourier centre. They never use the d or the starting profiles.
    target = np.exp(-r) / r
    ideal = target[:, None, None] * np.eye(2)[None, :, :]
    held = round(1.75 / tick)
    reserve, spread = observe(held)
    teams = {}
    for group, first in (("L", 0.25), ("R", 0.5)):
        a0, b0 = round(first / tick), round((first + 0.75) / tick)
        det = np.sin((b0 - a0) * theta)
        left, right = observe(a0), observe(b0)

        def inverse(x, y, a0=a0, b0=b0, det=det):
            u = (np.sin(b0 * theta) * x - np.sin(a0 * theta) * y) / det
            v = (np.cos(a0 * theta) * y - np.cos(b0 * theta) * x) / det
            return np.stack([u.T, v.T], axis=2)

        fit = inverse(left[0], right[0])
        predictive = fit[:, :, 0] * np.cos(held * theta[:, None]) + fit[
            :, :, 1
        ] * np.sin(held * theta[:, None])
        teams[group] = {
            "marks": [a0, b0],
            "smallest_abs_sine": float(np.min(abs(det))),
            "max_complex_error_against_continuum": float(np.max(abs(fit - ideal))),
            "held_max_error": float(np.max(abs(predictive - reserve.T))),
            "held_max_complex_write_sd": float(np.sqrt(spread.max())),
            "held_error_without_early_launch": float(
                np.max(abs(reserve[1] - rotation(held) * shifted[1]))
            ),
            "first_mode_recovered": np.stack(
                (fit[0].real, fit[0].imag), axis=-1
            ).tolist(),
        }
    return {
        "m": m,
        "cells_per_side": cells,
        "spacing": a,
        "attempts_U_Vlate_Vearly": [int(2 * np.sum(abs(t))) for t in n],
        "delay_writes": d,
        "held_mark": held,
        "independent_wave_vectors": len(h),
        "teams": teams,
    }


def patch_mean(u, v, m=None, flip=None):
    """Direct sum of the vacuum-subtracted readings for all eight treatments."""
    out = np.zeros(2)
    counts = []
    for j, (x, y, z) in enumerate(BLOCKS):
        if m is not None:
            counts.append(abs(round(m * z)))
            z = round(m * z) / m
        if j == flip:
            z = -z
        w = x * u + y * v
        out += z * np.array([sqrt(2) * w * w, 4 * pi / sqrt(3) * w**4])
    if m is not None:
        assert 2 * sum(counts) < m**2  # even if all assigned to just one sign
    return out


def radial(t):
    """Integrate the two real surface spectra at the origin."""
    r, w = np.polynomial.legendre.leggauss(96)
    r = (r + 1) * 20
    val = (20 / (2 * pi)) * sum(w * np.exp(-(1 + 1j * t) * r))
    return val.real, -val.imag


def forecast(t, z, sign):
    """Normalised mean, from the continued spatial kernel."""
    s = (1 + 1j * t) ** 2 + z * z
    return (1 / s + 2j * sign * z / s**2).real


def volume(t, z, sign):
    """Independent polar integration over tangential and normal momenta."""
    r, w = np.polynomial.legendre.leggauss(100)
    c, v = np.polynomial.legendre.leggauss(48)
    r = 20 * (r + 1)
    k = r[:, None] * c
    phase = np.exp(-r[:, None] * (1 + 1j * t) + 1j * z * k)
    return float(10 * (r * w) @ ((phase * (1 + sign * k)).real @ v))


def trials():
    # Central square fixes the strength. A later fourth reading identifies
    # which orientation was used. A simultaneous square alone cannot.
    records = []
    u0, v0 = radial(0)
    u, v = radial(0.5)
    for label, polarity in (("alpha", -1), ("beta", 1)):
        a0, b0 = patch_mean(u0, polarity * v0)
        a, b = patch_mean(u, polarity * v)
        sign = int(np.sign(b / a0))
        held = []
        for t, z in product((0.5, 1.0, 1.5), (-1.0, -0.5, 0.5, 1.0)):
            prediction = forecast(t, z, sign)
            direct = volume(t, z, polarity)
            held.append([t, z, prediction, direct, abs(prediction - direct)])
        levels = []
        for m in (64, 512, 4096):
            approx = patch_mean(u, polarity * v, m)
            levels.append(
                {
                    "m": m,
                    "absolute_error_per_central_unit": (
                        abs(approx - np.array([a, b])) / a0
                    ).tolist(),
                }
            )
        records.append(
            {
                "trial": label,
                "origin": [a0, b0],
                "half_mark_per_central_unit": [a / a0, b / a0],
                "inferred_sign": sign,
                "energy_centre_speed_signed": sign / 2,
                "rounding": levels,
                "held_t_z_prediction_integral_error": held,
                "worst_held_error": max(item[-1] for item in held),
                "worst_control_with_square_only": max(
                    abs(forecast(t, z, 0) - obs) for t, z, _, obs, _ in held
                ),
            }
        )
    return records


def make():
    reg = json.loads(train.RAW.read_bytes())
    assert sky.digest(sky.cf.MANIFEST) == reg["manifest_sha256"]
    assert sky.digest(sky.cf.SOURCE) == reg["source_sha256"]
    registered = json.loads(sky.cf.SOURCE.read_bytes())["cases"][1]
    assert registered["launch"] == [1358954742, 1358954748]
    law = {k: train.moment(row) for k, row in reg["flux_change_thirds"].items()}
    assert law["negative"] == (-1.5, 2.25) and law["positive"] == (1.5, 2.25)
    return {
        "registration": {
            key: reg[key]
            for key in (
                "release",
                "run",
                "seed",
                "shot",
                "manifest_sha256",
                "source_sha256",
            )
        },
        "input_sha256": sky.digest(train.RAW),
        "scope": "Prepared continuation. Finite signed electric pilots, limiting Wick sums and independent polar integration are separate tests.",
        "pilots": [pilots(m, *law["positive"]) for m in (64, 512, 4096, 32768)],
        "volume": trials(),
    }


if __name__ == "__main__":
    print(json.dumps(make(), indent=1, allow_nan=False))
