"""Read both pulse columns from one incoming electric waveform at each station."""

from functools import cache
from math import tau

import numpy as np

from .receiver import H, GAIN, calibration, ledgers, trace


@cache
def incoming(n, p, q):
    """Native c2 electric field from signed integer circulations, starting B=0."""
    _, _, offsets, _ = calibration()
    shift = offsets @ np.array([p, q])
    f = max(abs(p), abs(q))
    assert set(shift).issubset({0, f, -f})
    grid = np.arange(n)
    circle = np.exp(1j * tau * grid / n)
    prepared = np.round(GAIN * circle.real) + 1j * np.round(GAIN * circle.imag)
    neighbors = (grid[None, :] + shift[1:, None]) % n
    # The three faces round a station are (0,0), (-1,1) and (0,1).
    sites = np.concatenate([s * ledgers(n, k) for s in (1, -1) for k in range(3)])
    base = sites @ np.array([p, q])
    index = (base[:, None] + np.array([0, q - p, q])) % n
    e = 3 * prepared
    b = np.zeros_like(e)
    reports = []
    for _ in range(n // 24 + 3):
        local = e[index]
        reports.append(local - np.roll(local, -1, axis=1))
        b = b + H * (e[neighbors].sum(axis=0) - 6 * e)
        e = e + H * b
    out = np.asarray(reports)
    unit = 3 * abs(prepared[f] - prepared[0])
    assert np.max(abs(out.sum(axis=2))) / unit < 1e-10
    return out, unit


def identify(signs, rays, n):
    """A single electric mode is forced by a nonzero three-edge launch."""
    if not np.any(signs):
        return None
    options = []
    for k, r in enumerate(rays):
        field, _ = incoming(n, *r)
        mark = field[0, 0].imag
        mark = mark / np.max(abs(mark))
        if np.array_equal(mark, signs):
            options.append(k)
    assert len(options) == 1
    return options[0]


def broadcast(source, rays, n, reverse_second):
    """Launch a single sum of the two columns on the common clock."""
    opening, other = source
    first = identify(opening, rays, n)
    second = identify(other, rays, n)
    assert first == 0
    signal = incoming(n, *rays[first])[0]
    if second is not None:
        field = incoming(n, *rays[second])[0]
        # Change the quadrature, preserving the entire signed sine launch.
        if reverse_second:
            field = -np.conj(field)
        signal = signal + field
    return signal


def receive(moving, rays, signal):
    """Use only the common electric reports and independent pilots."""
    n = moving.size
    frequencies = np.array([trace(n, *r)[0] for r in rays])
    units = np.array([incoming(n, *r)[1] for r in rays])
    # The first carrier always has zero radial electric reading. Use the
    # radial component at the first two records to resolve the second.
    radial = signal[:, :, 0]
    if radial[0, 0] == 0:
        assert not radial.any()
        second = None
        scalar = signal[:, :, 2]
        separation = None
    else:
        c = radial[1, 0] / radial[0, 0]
        errors = abs(2 * np.cos(frequencies[1:]) - 1 - c)
        second = int(np.argmin(errors)) + 1
        separation = float(min(errors) / max(errors))
        assert separation < 0.01
        # On the silent arm of the second wave the first arrives alone.
        scalar = signal[:, :, second] * (-1 if second == 1 else 1)
    decoded = []

    def column(k, field):
        # All three incoming electric readings are retained. This local
        # analyzer removes the opposite temporal branch of the measured E.
        theta = frequencies[k]
        z = (field[1:] - np.exp(1j * theta) * field[:-1]) / (np.exp(-1j * theta) - 1)
        rate, plain = [], []
        for j in range(3):
            if j == k:
                assert not z[:, :, j].any()
                rate.append(0.0)
                plain.append(0.0)
                continue
            delta = moving.phase(z[:, :, j])[-1]
            amp = np.interp(
                moving.times[-1], np.arange(len(z)), abs(z[:, moving.sl.stop - 1, j])
            )
            height = np.sign(field[0, 0, j].imag) * amp / units[k]
            assert abs(abs(height) - 1) < 0.0001
            plain.append(height)
            rate.append(height * delta / (theta * moving.hand[-1]))
        assert abs(sum(rate)) < 1e-9
        return np.array([rate, plain])

    first = scalar[:, :, None] * np.array([0, -1, 1])
    decoded.append(column(0, first))
    if second is None:
        assert np.max(abs(signal - first)) < 1e-4
        decoded.append(np.zeros_like(decoded[0]))
    else:
        decoded.append(column(second, signal - first))
    return np.array(decoded), second, separation


def read_polarization(moving, source, rays, reverse_second=False):
    """Compare all three raw determinants on all three masks."""
    results, resolved, errors = [], [], []
    for pair in source:
        signal = broadcast(pair, rays, moving.size, reverse_second)
        columns, second, separation = receive(moving, rays, signal)
        assert np.max(abs(columns[:, 1] - pair)) < 0.0001
        if second is not None:
            errors.append(separation)
        resolved.append(second)
        # All three minors give the same absolute reading on this launch.
        determinants = abs(np.cross(columns[0], columns[1]))
        assert np.max(np.ptp(determinants, axis=1)) < 1e-9
        results.append(determinants.mean(axis=1))
    assert resolved == [None, 2, 1]
    assert not np.any(results[0])
    return np.array(results), max(errors)
