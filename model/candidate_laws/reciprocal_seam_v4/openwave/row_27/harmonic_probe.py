"""One signed field probe predicts a later two-dipole measurement."""

from fractions import Fraction
from hashlib import sha256
import json
from math import ceil, floor
from pathlib import Path

import numpy as np

from ..row_26 import flux_pair as f

OUT = Path(__file__).with_suffix(".json")
# The five-face cap followed by two exterior readers. Freeze the same probe
# and the same scoring weights in both propagations.
FACES = [40, 7, 39, 41, 47, 33, 49]
OWNERS = [84, 87, 104, 344, 116, 114, 121]
PROFILE = [607, 83, 150, 140, 153]
EPS = 0.1
LINKS = [104, 435, 472, 176]


def clock(g, weight, h, sources):
    """Launch only at 40. At 33 or 49 add the measured flux to potential
    coherently (canonical mirror). Compare with the disabled setting.
    """
    c, area = g["curl"], g["area"]
    middle = FACES[1:5]
    assert np.all(c[LINKS, middle] != 0)
    signs = np.tile([1, -1], sources.shape[1] // 2)
    echoes = []
    for site in [None, 33, 49]:
        p = sources.copy()
        e = EPS * np.outer(c[:, 40], signs)
        rows = []
        for n in range(1, 5):
            p -= c.T @ (weight[:, None] * e) / 3
            e += c @ (p / area[:, None]) / 3
            signal = (p[:, ::2] - p[:, 1::2]) / (2 * EPS)
            np.testing.assert_allclose(
                signal, np.broadcast_to(signal[:, :1], signal.shape), rtol=0, atol=1e-12
            )
            rows.append(signal[40, 0])
            if site is None and n == 1:
                flux = signal[middle, 0]
                field = c[LINKS, middle] * (e[LINKS, 0] - e[LINKS, 1]) / (2 * EPS)
                mass = flux / field
            if site is not None:
                e += np.outer(c[:, site], p[site])
        echoes.append(rows)
    return dict(
        flux=flux.round(12).tolist(),
        signed_difference=field.round(12).tolist(),
        kinetic_weights=mass.round(12).tolist(),
        first_moment=round(float(mass @ h[middle]), 12),
        two_echoes=(np.array(echoes[1:]) - echoes[0]).round(12).tolist(),
    )


def gain_bounds(capacity, moment, duration):
    """Necessary optical conversions at the most favourable error corner."""
    display = Fraction(1, 10**12)
    high_k = Fraction(str(capacity)) + Fraction(1, 10**6) + display
    low_i = Fraction(str(moment)) - Fraction(7, 10**4) - display
    # Monotone cross section gives I_opt / K_opt <= duration² / 2.
    required_k = 2 * low_i / Fraction(duration) ** 2
    unit = 10**8
    return dict(
        kinetic_to_capacity_gain_max=ceil(unit * high_k / required_k) / unit,
        extra_capacity_over_measured_min=floor(unit * (required_k / high_k - 1)) / unit,
        extra_capacity_min=floor(unit * (required_k - high_k)) / unit,
    )


def panel(g, changed):
    c, area = g["curl"], g["area"]
    weight = np.ones(len(c))
    if changed:
        weight[[104, 166, 177]] = [11 / 8, 11 / 8, 1 / 4]
    h = np.zeros(len(area))
    h[FACES[:5]] = np.array(PROFILE) / 607
    # Both signs of the probe on each source. The common sign of each
    # nonzero dipole pair is hidden. Source draw is independent of probe.
    x = np.array([0, 1, -1, 1, -1])
    y = np.array([0, 1, -1, -1, 1])
    p = np.repeat(c[f.SEAMS].T @ np.array([x, y]), 2, axis=1)
    radar = clock(g, weight, h, p)
    e = EPS * np.outer(c @ h, np.tile([1, -1], len(x)))
    contrast = None
    squares = []
    for n in range(3):
        r = p.reshape(len(area), len(x), 2)
        if n == 1:
            signals = (r[:, :, 0] - r[:, :, 1]) / (2 * EPS)
            contrast = signals[:, 0]
            np.testing.assert_allclose(
                signals,
                np.broadcast_to(contrast[:, None], signals.shape),
                rtol=0,
                atol=1e-12,
            )
        # Common quantum variance cancels against the same signed probe.
        trial = ((h @ p) ** 2).reshape(len(x), 2).mean(axis=1)
        squares.append([trial[1:3].mean() - trial[0], trial[3:].mean() - trial[0]])
        if n < 2:
            p -= c.T @ (weight[:, None] * e) / 3
            e += c @ (p / area[:, None]) / 3
    a = 1 - h[41] + (contrast[40] - contrast[41]) / 3
    b = (contrast[33] - contrast[49]) / 3
    np.testing.assert_allclose(
        squares[2], [(a + b) ** 2, (a - b) ** 2], atol=1e-12, rtol=0
    )
    np.testing.assert_allclose(contrast[FACES[1:5]], 0, atol=1e-12, rtol=0)
    k = round(float(-contrast[40]), 12)
    lower_squared = 2 * radar["first_moment"] / k
    # Each mirror alone must give a resolved return on the inner clock.
    arrivals = [
        next(i for i, a in enumerate(echo, 1) if abs(a) > 1e-5)
        for echo in radar["two_echoes"]
    ]
    duration = min(arrivals) / 2
    return dict(
        radar=radar,
        capacity=k,
        conditional_min_radial_duration_squared=round(float(lower_squared), 10),
        max_duration_if_optical_echo=duration,
        conditional_calibration=gain_bounds(k, radar["first_moment"], duration),
        probe_response=np.round(contrast[FACES], 12).tolist(),
        predicted_coefficients=np.round([a, b], 12).tolist(),
        same_then_opposite_excess=np.round(squares, 12).tolist(),
        same_minus_opposite_at_two=round(float(4 * a * b), 12),
    )


def run():
    raw = f.OUT.read_bytes()
    ref = json.loads(raw)
    src, g, *_ = f.cm.chart_data()
    assert src["manifest_sha256"] == ref["manifest_sha256"]
    assert sorted(FACES[:5]) == ref["caps"][0]["faces"]
    c = g["curl"]
    for face, owner in zip(FACES, OWNERS, strict=True):
        assert owner in g["seams"][c[:, face] != 0]
    f.pulses(g)
    for i, sites in ((33, [104, 166]), (49, [177])):
        assert np.flatnonzero(c[:, 7] * c[:, i]).tolist() == sites
    return dict(
        source=src,
        flux_pair_sha256=sha256(raw).hexdigest(),
        faces=FACES,
        owners=OWNERS,
        probe_numerators=PROFILE,
        denominator=607,
        registered=panel(g, False),
        changed=panel(g, True),
        proper_length=None,
        lapse_ratio=None,
    )


if __name__ == "__main__":
    print(json.dumps(run(), indent=2, allow_nan=False))
