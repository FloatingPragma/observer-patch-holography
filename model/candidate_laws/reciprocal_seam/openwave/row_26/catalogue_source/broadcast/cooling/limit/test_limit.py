"""Two-round histories with coherent states, no number cutoff or time truncation."""

import json

import numpy as np
import pytest

from model.candidate_laws.reciprocal_seam.openwave.row_26.catalogue_source.broadcast.cooling.limit import (
    bounds,
)


def pair(z, a, b, rotation):
    # Expand both spin projectors for each D. Keep both terminal spin readings.
    X = np.array([[0, 1], [1, 0]], complex)
    Y = np.array([[0, -1j], [1j, 0]])
    branches = [(0, [(z, 1)])]
    for phase in [1, rotation]:
        paths = []
        for clicks, terms in branches:
            out = [[], []]
            for i in (-1, 1):
                for j in (-1, 1):
                    ix, jy = i * a * phase, j * b * phase
                    column = ((np.eye(2) + j * Y) @ (np.eye(2) + i * X))[:, 0] / 4
                    for y, h in terms:
                        u = h * np.exp(
                            1j * (ix * y.conjugate() + jy * (y + ix).conjugate()).imag
                        )
                        for bit in range(2):
                            out[bit].append((y + ix + jy, u * column[bit]))
            paths.extend([(clicks, out[0]), (clicks + 1, out[1])])
        branches = paths
    mass = mean = count = 0.0
    for clicks, terms in branches:
        z, f = map(np.array, zip(*terms, strict=True))
        n = np.outer(z.conj(), z)
        d = abs(z) ** 2 / 2
        rho = np.outer(f.conj(), f) * np.exp(n - d - d[:, None])
        p = rho.sum().real
        mass += p
        mean += (rho * n).sum().real
        count += clicks * p
    assert abs(mass - 1) < 1e-13
    return mean, count


def test_two_angles_and_frozen_frame():
    z = 0.7
    a = 0.001
    loss = 8 * a * a * z * z
    rotated, clicks = pair(z, a, 1j * a, -1j)
    fixed, _ = pair(z, a, 1j * a, 1)
    assert abs((z * z - rotated) / loss - 1) < 1e-4
    assert abs(clicks / loss - 1) < 1e-4
    assert abs((z * z - fixed) / loss) < 1e-4
    ground, dark = pair(0.0, a, 1j * a, -1j)
    assert 0 < ground < 100 * a**4
    assert abs(dark) < 100 * a**4
    _, hot = pair(0.0, a, -1j * a, -1j)
    assert abs(hot / (8 * a * a) - 1) < 1e-4


def test_schedule_and_count_bounds():
    assert bounds.run() == json.loads((bounds.HERE / "readings.json").read_bytes())
    for lam, (n, k, m) in bounds.SCHEDULE.items():
        with pytest.raises(AssertionError):
            bounds.certify(lam, n, k + 1, m)
        with pytest.raises(AssertionError):
            bounds.certify(lam, n, k, m + 1)
