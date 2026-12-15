"""Check the measured cycles against direct population differences and a clock alias."""

import json

import numpy as np

from . import price_cycle as p


def test_gain_and_held_readings():
    saved = json.loads(p.OUT.read_text())
    result = p.read()
    assert (
        saved["manifest_sha256"]
        == result["manifest_sha256"]
        == p.edge.p.c.waves.step.PIN
    )
    assert saved["calibration_lines"] == result["calibration_lines"] == 454
    assert saved["intersected_levels"] == result["intersected_levels"] == 66
    assert result["smallest_resolved_singular"] > 0.79
    assert result["largest_null_singular"] < 1e-9
    _, f, _, _, _ = p.edge.apparatus()
    w, _ = p.edge.spectrum(f)
    z = np.exp(1j * p.edge.DELAY * w)
    for old, group in zip(saved["triangles"], result["triangles"], strict=True):
        assert group["residual"] < 1e-9 and group["changed_residual"] > 0.27
        for row, repeat in zip(old["lines"], group["lines"], strict=True):
            i, j = row["indices"]
            contrast = z[i] - z[j]
            np.testing.assert_allclose(
                p.estimate(row["raw"]),
                [contrast.real, contrast.imag],
                atol=1e-9,
                rtol=0,
            )
            np.testing.assert_allclose(
                row["signal"], repeat["signal"], atol=1e-9, rtol=0
            )
            assert abs(p.edge.decode(row["raw"]["returns"])[0]) > 5.82e-5
    # Population shifts cannot absorb a change of one real gain.
    for group in result["triangles"]:
        directions = [v["signal"] for v in group["lines"][:2]]
        assert abs(np.linalg.det(directions)) > 1.7


def test_both_signs_vs_unwrapped_energies():
    _, f, _, x, _ = p.edge.apparatus()
    w, u = p.edge.spectrum(f)
    gap, power, allowed = p.selection(w, u, x)
    i, j = np.where(allowed & (power[0] > 7e-5))
    assert len(i) == 747
    # Count possible paths of up to six edges. Verify isolation independently
    # on the circle, including lines with vanishing oscillator strength.
    adjacency = np.eye(len(w), dtype=int)
    adjacency[i, j] = 1
    assert np.linalg.matrix_power(adjacency, 6).min() > 0
    assert np.linalg.matrix_power(adjacency, 5).min() == 0
    for a, b in zip(i, j, strict=True):
        errors = abs(gap - gap[a, b])
        errors[a, b] = np.inf
        assert (
            min(np.minimum(errors, 2 * np.pi - errors)[np.isfinite(errors)]) > 0.000115
        )
    # With supplied unwrapped phases on [0,2π), descending weights pass
    # the spectral sign test. Sampling changes the signs of wrapped gaps.
    prob = np.exp(-w)
    prob /= sum(prob)
    weights = (prob[i] - prob[j]) * power[0, i, j]
    assert np.all(weights * (w[j] - w[i]) > 0)
    assert np.all((gap[i, j] > 0) & (gap[i, j] < np.pi))
    margin = np.ptp(prob) * 7e-5 / 6
    assert min(weights) < -margin and max(weights) > margin
    # The same sine response at every integer stop, up to roundoff.
    for n in [1, 2, 5, 11]:
        np.testing.assert_allclose(
            np.sin(n * gap[i, j]), np.sin(n * (w[j] - w[i])), atol=2e-14, rtol=0
        )
