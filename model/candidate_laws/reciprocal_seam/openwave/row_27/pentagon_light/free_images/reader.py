"""Recover arrivals from one magnetic portrait and two ordinary comparisons."""

from math import atan2, degrees
import numpy as np

from ...charged_wave_ranging import clock_reader as hands

UNIT = 10**10
STOP = 720
CUT = 0.00003
ANGLE = np.exp(1j * np.pi / 3 * np.arange(2, 8))
KERNEL = np.exp(-0.5 * (np.arange(-14, 15) / 3.5) ** 2)
KERNEL /= KERNEL.sum()


def smooth(counts):
    return np.column_stack([np.convolve(x / UNIT, KERNEL, "same") for x in counts.T])


def detect(x):
    y = x[:, 0]
    peak = np.where((y[1:-1] > y[:-2]) & (y[1:-1] >= y[2:]) & (y[1:-1] > CUT))[0] + 1
    if not len(peak):
        return None
    i = int(peak[0])
    if i < 22 or i >= len(y) - 19:
        raise ValueError("Incomplete time aperture")
    ix = np.arange(i - 6, i + 4)
    dz = (y[ix + 1] - y[ix - 1]) / 2
    ports = x[ix, 1:] - y[ix, None]
    vec = (dz @ ports) @ ANGLE
    return dict(
        at=i + 1,
        angle=degrees(atan2(vec.imag, vec.real)),
        peak=y[i],
        modulus=abs(vec),
        earlier_max=max(
            [0.0]
            + [float(y[k]) for k in range(1, i) if y[k] > y[k - 1] and y[k] >= y[k + 1]]
        ),
        separation=min(y[i] - y[i - 1], y[i] - y[i + 1]),
    )


def read(pulse, regular):
    # Sectors are in their own local order. Never shift a control in time.
    y = smooth(pulse)
    first = detect(y)
    pilots = [detect(smooth(r)) for r in regular]
    arm = int(np.argmin([abs(p["at"] - first["at"]) for p in pilots]))
    rest = smooth(pulse - regular[arm])
    second = detect(rest)
    if second is None:
        return dict(first=first, ordinary=pilots, arm=arm, second=None)
    diff = (second["angle"] - first["angle"] + 180) % 360 - 180
    return dict(
        first=first,
        ordinary=pilots,
        arm=arm,
        second=second,
        turn=diff,
        gap=second["at"] - first["at"],
    )


def clock(report, rng):
    # Match the two recorded features once, then bracket the interval on
    # fresh copies of a single material hand beside the receiving station.
    banks = hands.hand_counts(
        report["first"]["at"], report["second"]["at"], 1.0, rng.uniform(-3, 3), 33, rng
    )["moved_and_quarter_turned"]
    values, r = hands.read_hand(banks, 132)
    span = values[-1] - values[0]
    return dict(moved_and_quarter_turned=banks, radians=[span - 2 * r, span + 2 * r])
