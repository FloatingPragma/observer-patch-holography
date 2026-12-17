"""Check the folded sums by building each of the individual channel vectors."""

import json
from pathlib import Path

import numpy as np
import pytest

from .colour_sky import weights
from .one_seam import derivative_power
from .sky import channels
from .square_triangle import experiment, matrices, readings


@pytest.mark.parametrize("axis", [0, 2])
def test_individual_spectral_vectors(axis):
    spacing, delay, order, bins = 1 / 64, 2.5, 2, 256
    r, families, cutoff = 1.5, 3, 14
    step = 2 * np.pi / (bins * delay)
    k = step * (np.arange(int(cutoff / step)) + 0.5)
    w = step * derivative_power(k, spacing) * np.exp(-k)
    u = np.repeat(channels(order)[1][:, 3], 2)
    coeff = weights(order, axis)
    shifts = delay * np.arange(len(u) * families).reshape(families, -1)

    def spectrum(x):
        return np.stack(
            [
                sum(
                    c * np.exp(1j * (x * z - t) * k)
                    for c, z, t in zip(coeff, u, row, strict=True)
                )
                for row in shifts
            ]
        )

    a, b = spectrum(0), spectrum(r)
    exact = (
        (a.conj() * w) @ b.T,
        (b.conj() * w) @ b.T,
        (a.conj() * w * np.exp(-k)) @ b.T,
    )
    full = matrices(spacing, delay, order, bins, axis, r, families, cutoff)
    np.testing.assert_allclose(full, exact, atol=5e-14, rtol=1e-10)
    # Reversing just one contraction is invisible to pairs. The third must change.
    direct = readings(*full)
    changed = readings(-full[0], *full[1:])
    np.testing.assert_allclose(direct[:3], changed[:3])
    assert abs(direct[3]) > 1e-6
    np.testing.assert_allclose(direct[3:], -changed[3:])


def test_signed_triples_and_duplicated_channel():
    data = json.loads(Path(__file__).with_name("square_triangle.json").read_text())[
        "runs"
    ]
    for row in data:
        args = {k: row[k] for k in ("spacing", "window", "order", "bins", "axis")}
        actual = experiment(**args)
        for key, value in row.items():
            assert actual[key] == pytest.approx(value, abs=3e-10, rel=1e-9)
        s = 1 if row["axis"] == 2 else -1
        assert actual["reused_normalized"] == pytest.approx(s * np.sqrt(8))
        assert actual["normalized"] == pytest.approx(s, abs=1e-6)
    for row in data[-2:]:
        sign = 1 if row["axis"] == 2 else -1

        def kernel(h, s=sign):
            return (h * h + s * 2.25) / (h * h + 2.25) ** 3

        a, b = kernel(1), kernel(2)
        assert row["third"] == pytest.approx(8 * a * b, rel=0.0011)
        assert row["pairs_12_23_13"] == pytest.approx(
            [4 * a * a, 4, 4 * b * b], rel=0.002
        )
        assert row["largest_imaginary"] < 6e-7


def test_window_resolution():
    with pytest.raises(ValueError):
        matrices(1 / 32, 1, 4, 256, 2)
