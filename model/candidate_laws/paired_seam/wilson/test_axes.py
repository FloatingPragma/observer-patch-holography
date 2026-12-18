"""Tests of parity readout without privileged access to a reference axis."""

import numpy as np
import pytest

from ...reciprocal_seam_v6.geometry import build_wilson_dirac, load_sphere
from .axes import observe, reconstruct
from .reader import infer
from .source import Counts, band_check, launch, tally


@pytest.mark.parametrize("level,step,origin,control", [
    (1, 0.04, 0, 0), (1, 0.04, 0, 0.22966), (2, 0.02, 17, -0.330704),
])
def test_shared_tilt_gives_a_false_positive_on_one_axis(level, step, origin, control):
    g = load_sphere(level)
    assert band_check(g, 4, step)
    records = observe(g, control, tilt=(0.4, -0.6, 0.1), step=step, origin=origin)
    assert infer(records[2], 1e-8).coupling.low > 4
    kinetic = build_wilson_dirac(g)[2*origin:2*origin+2]
    rms = np.sqrt(np.sum(abs(kinetic.data)**2) / 2)
    assert rms > abs(control)
    rng = np.random.default_rng(108)
    for noise in (0, 1e-8):
        def perturb(rate):
            return tuple(np.clip(rate + rng.uniform(-noise, noise, len(rate)), 0, 1))

        observed = [Counts(perturb(r.clock), perturb(r.parity)) for r in records]
        result = reconstruct(observed, 1e-8)
        assert result.normal.low == 0
        assert result.largest.low < rms < result.largest.high
        assert result.middle.low <= abs(control) <= result.middle.high
        assert result.middle.high - result.middle.low < 0.011


def test_aligned_axis_matches_the_mean_of_two_independent_launches():
    g = load_sphere(1)
    records = observe(g, 2, step=0.03, turns=12)
    launches = [launch(g, 2, spin=spin, step=0.03) for spin in (0, 1)]
    reference = tally((launches[0] + launches[1]) / 2)
    for kind in ("clock", "parity"):
        np.testing.assert_allclose(getattr(records[2], kind), getattr(reference, kind),
                                   rtol=0, atol=1e-12)
    with pytest.raises(ValueError, match="null direction"):
        reconstruct([records[2]] * 6)
    with pytest.raises(ValueError, match="six matched"):
        reconstruct(records[:5])
    records[0] = tally(launch(g, 2, step=0.04))
    with pytest.raises(ValueError, match="clock advances"):
        reconstruct(records)
