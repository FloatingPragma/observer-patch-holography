"""Use an envelope crossing to trigger clocks and independent signed frequency readings."""

from functools import cache
from math import acos, sqrt, tau

import numpy as np

from ....row_21.signal_order.phase_frame import calibration, H

PITCH = 256
GAIN = 2**38
BEARINGS = np.array([[1.0, 0.0], [0.0, 1.0], [sqrt(3) / 2, -0.5]])


def wave_vector(p, q):
    # Neutral two-hop covariance fixes this metric. Coordinates
    # are X=m+n and Y=(n-m)/sqrt(3), dual to the two components below.
    return np.array([(p + q) / 2, sqrt(3) * (q - p) / 2])


def ledgers(size, direction):
    offset = np.arange(3) * (size // (2 * PITCH))
    if direction == 0:
        return np.array([[a, a] for a in offset])
    if direction == 1:
        return np.array([[-a, a] for a in offset])
    return np.array([[a, 0] for a in offset])


@cache
def trace(size, p, q, amplitude=1):
    """Recover a traveling phasor at each witness, with no assumed wave speed."""
    _, _, offsets, stencil = calibration()
    shift = offsets @ np.array([p, q])
    assert list(stencil) == [-6, 1, 1, 1, 1, 1, 1]
    # Two signed closed-circuit preparations retain integer turn counts.
    grid = np.arange(size)
    phase = np.exp(1j * tau * grid / size)
    raw = (GAIN * phase.real).round() + 1j * (GAIN * phase.imag).round()
    address = (grid[None, :] + shift[1:, None]) % size

    def impulse(w):
        return w[address].sum(axis=0) - 6 * w

    unit = impulse(raw)
    first = impulse(amplitude * raw)
    second = 2 * first + H**2 * impulse(first)
    # Stationary pilots measure the time quadrature from a spatial Fourier
    # component. All later field readouts are local two-sample comparisons.
    stride = int(np.gcd.reduce([p, q, size]))

    def coefficient(w):
        return np.mean(w[::stride] * phase[::stride].conj())

    base = coefficient(unit)
    harmonic = coefficient(second) / coefficient(first)
    assert abs(harmonic.imag) < 1e-9 and -2 < harmonic.real < 2
    theta = acos(harmonic.real / 2)
    # Verify the signed windings with the two axial station scans.
    for label in (p, q):
        spectrum = np.abs(np.fft.fft(first[grid * label % size]))
        assert np.argmax(spectrum) == label % size
        assert np.max(spectrum) > 4 * np.partition(spectrum, -2)[-2]
    points = np.concatenate([s * ledgers(size, k) for s in (1, -1) for k in (0, 1, 2)])
    ids = (points @ np.array([p, q])) % size
    records = [np.zeros_like(first[ids]), first[ids], second[ids]]
    current, prior = second, first
    for _ in range(size // 24):
        x = 2 * current - prior + H**2 * impulse(current)
        records.append(x[ids])
        prior, current = current, x
    readings = np.array(records)
    raw = readings[1:] - np.exp(1j * theta) * readings[:-1]
    # Preserve a signed amplitude in the normalization.
    local = raw / base
    t = np.arange(len(local))
    expected = amplitude * phase[ids][None, :] * np.exp(-1j * theta * t[:, None])
    assert np.max(abs(local - expected)) < 1e-4
    return theta, local


class Crossing:
    """The moving hand has fixed transverse winding. Its rest copy has zero drift."""

    def __init__(self, size, axis, polarity, S, T):
        self.size = size
        self.axis = axis
        self.polarity = polarity

        def wave(delta, rest=False):
            x, y = S, T
            if axis == 0:
                x = 0 if rest else polarity * (S + delta)
            elif axis == 1:
                y = 0 if rest else polarity * (T + delta)
            else:
                x = 0 if rest else polarity * (S + delta)
                return trace(size, 2 * x, x + y)
            return trace(size, x - y, x + y)

        start = 3 * axis + (9 if polarity < 0 else 0)
        self.sl = slice(start, start + 3)
        lo = wave(-1)[1][:, self.sl]
        hi = wave(1)[1][:, self.sl]
        # Both polarities travel toward their own pair of fixed clock
        # stations. The opposite experiments use the reflected station sites.
        beat = np.angle(hi * lo.conj())
        self.times = [0.0]
        for j in (1, 2):
            wave_phase = beat[:, j]
            hits = np.flatnonzero((wave_phase[:-1] > 0) & (wave_phase[1:] <= 0))
            assert len(hits) == 1
            i = int(hits[0])
            self.times.append(i + wave_phase[i] / (wave_phase[i] - wave_phase[i + 1]))
        self.times = np.asarray(self.times)
        assert abs(self.times[1] / self.times[2] - 0.5) < 1e-4
        x, y = ledgers(size, axis)[-1]
        displacement = np.array([x + y, (y - x) / sqrt(3)])
        extent = np.linalg.norm(displacement)
        assert np.linalg.norm(displacement / extent - BEARINGS[axis]) < 1e-12
        # A separate near-zero-frequency wave measures the speed unit.
        self.speed_unit = trace(size, 1, 1)[0] * size / tau
        self.beta = polarity * extent / (self.speed_unit * self.times[-1])
        self.rest = wave(0, True)[0]
        _, carrier = wave(0)
        clock = self.phase(carrier)
        self.hand = clock / self.rest
        self.lapse = self.hand[-1] / self.times[-1]
        assert abs(self.hand[1] / self.hand[2] - 0.5) < 1e-4

    def phase(self, readings):
        z = readings[:, self.sl]
        t = np.arange(len(z))
        reference = z[0, 0]
        # Interpolate measured phase only between the two adjacent
        # records bracketing the same beat maximum on each station.
        return np.array(
            [
                np.interp(
                    self.times[i], t, np.unwrap(np.angle(reference * z[:, i].conj()))
                )
                for i in range(3)
            ]
        )

    def press(self, labels, amplitudes):
        rates = []
        plain = []
        for (p, q), a in zip(labels, amplitudes, strict=True):
            if a == 0:
                rates.append(0.0)
                plain.append(0.0)
                continue
            freq, z = trace(self.size, p, q, int(a))
            delta = self.phase(z)
            # The two quadratures measured where the envelope starts
            # distinguish opposite signed transmissions.
            launch = float(z[0, 0].real)
            assert abs(launch - a) < 1e-4
            arrival = np.interp(
                self.times[-1], np.arange(len(z)), abs(z[:, self.sl.stop - 1])
            )
            amplitude = float(np.sign(launch) * arrival)
            plain.append(amplitude)
            rates.append(amplitude * delta[-1] / (freq * self.hand[-1]))
        return np.asarray(rates), np.asarray(plain)
