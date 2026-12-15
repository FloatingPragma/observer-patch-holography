"""One equal-charge guide, two distinct colours and one compact detector."""

import json
from pathlib import Path

import numpy as np

from . import guide_current as gc

OUT = Path(__file__).with_suffix(".json")
MAXIMUM = 32


def packet(size, start, reflected=False, parity=-1):
    """Row i, column j is the amplitude for 2 at i and 3 at j."""
    first = np.zeros(size)
    other = np.zeros(size)
    first[start : start + 2] = 1 / np.sqrt(2)
    if reflected:
        other[start - 2 : start] = 0.5
        other[start + 2 : start + 4] = -0.5
    else:
        other[start + 2 : start + 4] = 1 / np.sqrt(2)
    raw = np.outer(first, other)
    return (raw + parity * raw.T) / np.sqrt(2)


def layer(z, offset):
    """Apply actual colour turns, including coincident occupied bonds."""
    a = (1 + np.exp(-2j * gc.RATE)) / 2
    b = 1 - a
    size = len(z)
    left = np.arange(offset, size - 1, 2)
    right = left + 1
    # Separately occupied bonds evolve independently.
    active = slice(offset, size - offset)
    rows = z[active].reshape(-1, 2, size)
    tmp = z.copy()
    tmp[active] = (a * rows + b * rows[:, ::-1]).reshape(-1, size)
    cols = tmp[:, active].reshape(size, -1, 2)
    out = tmp.copy()
    out[:, active] = (a * cols + b * cols[:, :, ::-1]).reshape(size, -1)
    # A shared bond swaps the two colours once. No site can hold both.
    for i, j in ((left, right), (right, left)):
        out[i, j] = a * z[i, j] + b * z[j, i]
    np.fill_diagonal(out, 0)
    return out


def read(maximum, reflected=False, parity=-1):
    size, start = gc.geometry(maximum + 1)
    taps = [packet(size, start + 2 * d, reflected, parity) for d in (0, 2, 3)]
    z = taps[0].astype(complex)
    out = []
    for n in range(maximum + 1):
        out.append([np.sum(t * z) for t in taps])
        if n < maximum:
            z = layer(layer(z, 0), 1)
    assert abs(np.linalg.norm(z) - 1) < 1e-11
    assert np.max(np.abs(z[[0, -1]])) < 1e-12
    return np.asarray(out)


def forecast(maximum, reflected=False):
    """Independent prediction from the two-guide law and the collision phase."""
    if maximum < 2:
        raise ValueError("use at least two sweeps")
    w = gc.theory(maximum)
    n = np.arange(2, maximum + 1)
    k = n // 2
    if reflected:
        result = 4 * w.real + 0j
        result[:3] = 1, -0.5j, 0
        result[2:] += 6j * w[2:].real / np.where(n % 2, 2 * k - 1, 2 * k + 2)
    else:
        result = 2 * w.real + 0j
        result[:2] = 1, -5j / 8
        result[2:] += 1j * w[2:].real / np.where(n % 2, 2 * k + 2, 2 * k - 1)
    return result


def panel(reflected):
    out = read(MAXIMUM, reflected)
    assert np.max(abs(out[:, 0] - forecast(MAXIMUM, reflected))) < 1e-12
    signed = out[:, 0]
    n = np.array([0, 1, 2, 3, 4, 5, 8, 16, 32])
    # Ternary local contrast with a fair split on zero.
    return dict(
        local_sites=6 if reflected else 4,
        sweeps=n.tolist(),
        return_real_imag=gc.real_array(signed[n]),
        plus_rates=((1 + np.stack([signed.real, signed.imag], axis=1)[n]) / 2)
        .round(13)
        .tolist(),
    )


def report():
    _, start = gc.geometry(MAXIMUM + 1)
    out = read(MAXIMUM)
    return dict(
        preparation="one prepared alternating equal-charge path, compensated exterior",
        sites=gc.geometry(MAXIMUM + 1)[0],
        first_site=start,
        maximum_sweeps=MAXIMUM,
        writes_per_sweep=2,
        adjacent=panel(False),
        reflected=panel(True),
        remote_2=gc.real_array(out[:5, 1]),
        remote_3=gc.real_array(out[:5, 2]),
        symmetric_control=gc.real_array(read(4, parity=1)[:, 0]),
    )


if __name__ == "__main__":
    OUT.write_text(json.dumps(report(), indent=2) + "\n")
